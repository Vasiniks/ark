//! GPU simulation state and step loop (motion + reactions).
//!
//! Per step, one compute pass runs (spec sections in engine.wgsl):
//!   k_move → k_scan_blocks → k_scan_top → k_scan_add → k_scatter → k_sort
//!   → k_forces → [k_reduce_partials] → k_react (one dispatch per colour class)
//!   → [k_x_mark → k_x_prep → k_xreact per colour class: §6.7 excitation channel, ADR-0022;
//!      with the ADR-0024 light law the Flip is accepted at T_L and booked to the light slot]
//!   → k_finish_step
//! Positions, forces and energies are ping-ponged between two buffers; the two
//! bind groups swap the "cur" and "new" roles, so many steps are recorded into
//! one command buffer without host involvement. The step counter lives on the
//! GPU (ctrl[0..2]) and is advanced by k_finish_step.

use crate::gpu::Gpu;
use crate::philox::{
    derive_key, PURPOSE_ACCEPT, PURPOSE_KIND, PURPOSE_MOVE, PURPOSE_ORDER, PURPOSE_PICK1, PURPOSE_PICK2,
    PURPOSE_PROPOSE, PURPOSE_XACCEPT, PURPOSE_XKIND, PURPOSE_XORDER, PURPOSE_XPICK, PURPOSE_XPROPOSE,
};
use crate::state::{Excitation, KineticLock, Light, State};
use anyhow::{bail, Result};
use bytemuck::{Pod, Zeroable};
use std::sync::Arc;
use wgpu::util::DeviceExt;

pub const NQ: usize = 8;
pub const MAX_CLASSES: usize = 4;
pub const Q_R: usize = 4;
pub const Q_S: usize = 5;
pub const Q_U: usize = 6;
pub const Q_BAD: usize = 7;
const MAXK: usize = 8;
/// Vents that fit in the fixed part of the tables; more go after TABLE_LEN and are found through a grid (§7.1).
const FIXED_VENTS: usize = 16;
const MAX_VENTS: usize = 4096;
const TABLE_LEN: usize = 800;
const OFF_LAM: usize = 208;
const OFF_VAL: usize = 720;
/// §3.6 E*_t per type (f32), ADR-0022; zeros with the law off.
const OFF_ESTAR: usize = 728;
/// §3.7 lock table ΔG[8][8] (f32), ADR-0023; zeros with the law off.
const OFF_DG: usize = 736;
const TEST_IO_WORDS: usize = 1 << 16;
/// rxn buffer: words before the event counters (see engine.wgsl RX_*).
const RX_EV: usize = 16;
pub const N_TOTALS: usize = 8;
pub const TOTAL_NAMES: [&str; N_TOTALS] =
    ["attempts", "form", "break", "swap", "pair_proposals", "swap_proposals", "invalid", "rejected"];

const SHADER: &str = include_str!("shaders/engine.wgsl");
const REDUCE_WG: &str = include_str!("shaders/reduce_workgroup.wgsl");
const REDUCE_SG: &str = include_str!("shaders/reduce_subgroup.wgsl");
const N_BINDINGS: u32 = 29;
/// §6.7 excitation event totals (engine.wgsl X_*; oracle excitation.py xtotals order).
pub const N_XTOTALS: usize = 9;
pub const XTOTAL_NAMES: [&str; N_XTOTALS] =
    ["attempts", "flip_proposals", "coupled_proposals", "invalid", "rejected", "flip_up", "flip_down", "xform", "xbreak"];
/// Proposal record size (words, engine.wgsl RS) and the per-cell proposer list capacity limit.
const RS: usize = 20;
const RCAP_MAX: u32 = 1024;

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct Params {
    pub n: u32,
    pub nc: u32,
    pub ncell: u32,
    pub nvents: u32,
    pub key0: u32,
    pub key1: u32,
    pub integrator: u32,
    pub nblocks: u32,
    pub box_l: f32,
    pub half_l: f32,
    pub cell_size: f32,
    pub dt: f32,
    pub mu: f32,
    pub t0: f32,
    pub a_rep: f32,
    pub rc: f32,
    pub sigma: f32,
    pub ks: f32,
    pub r0: f32,
    pub hot_thr: f32,
    pub k: u32,
    pub nwg_atoms: u32,
    pub fin_off: u32,
    pub fin_n: u32,
    pub nclass: u32,
    /// exp-010b reaction-event histogram (observation only): first rxn word, distance bins
    /// (0 = off), vents (≥ 1). These were padding words (0) before; off ⇒ identical bytes.
    pub h_base: u32,
    pub h_nd: u32,
    pub h_nv: u32,
    pub nc_r: u32,
    pub ncol: u32,
    pub nbins: u32,
    pub ev_form: u32,
    pub ev_break: u32,
    pub ev_swap: u32,
    pub prop_hi: u32,
    pub prop_lo: u32,
    pub side_r: f32,
    pub r_react: f32,
    pub r_cat: f32,
    pub g0: f32,
    pub g0s: f32,
    /// Histogram bin width (σ) in distance to the nearest vent centre; 0 when off.
    pub h_w: f32,
    pub rl_base: u32,
    pub rl_list: u32,
    pub rl_glist: u32,
    pub rl_rec: u32,
    pub rcap: u32,
    pub gcap: u32,
    /// §6.7 light (ADR-0024, spec v0.6): T_L of the Flip, 0 = off (Flip at T(x_b)). These two were
    /// padding words (0) before; light off leaves them 0, so the uniform bytes are unchanged.
    pub t_light: f32,
    /// Ledger slot of the light line (= number of bath classes; 0 with light off, never read then).
    pub light_slot: u32,
    pub keys: [u32; 12],
    // ---- §6.7 excitation channel (ADR-0022, spec v0.3-draft). All 0 with the law off.
    /// Law on: k_forces adds Σ e·E* to U (§4.4 U_total).
    pub x_on: u32,
    /// p_x as a 53-bit integer threshold (as prop_hi / prop_lo).
    pub xprop_hi: u32,
    pub xprop_lo: u32,
    pub gx: f32,
    /// rxn words: proposer count + per-cell counts, per-cell lists, global list (as rl_*).
    pub xl_base: u32,
    pub xl_list: u32,
    pub xl_glist: u32,
    /// First rxn word of the 64-bit excitation event counters (XEvents layout).
    pub xev: u32,
    /// First rxn word of the excitation histogram (with the exp-010b histogram on; else 0).
    pub xh_base: u32,
    // ---- §6.3 kinetic lock (ADR-0023, spec v0.4-draft). These were padding words (0) before;
    // the law off (and on with arm A) leaves them 0, so the uniform bytes are unchanged.
    /// Law on (informational: the kernels read ΔG from tables, zeros with the law off).
    pub lock_on: u32,
    /// Arm F: each Λ term is capped at κ0 (Λ_eff = min(Λ, κ0)); 0 = arm A or law off.
    pub lock_armf: u32,
    /// §3.4 κ0, the arm-F cap (0 unless arm F).
    pub kappa0: f32,
    /// Philox keys for XORDER, XPROPOSE, XKIND, XPICK, XACCEPT (§10.1, purposes 11..15).
    pub xkeys: [u32; 10],
    // ---- §7.1 vents: offsets in `tables`, and the lookup grid (vg_n = 0: loop over all vents)
    pub v_base: u32,
    pub vc_base: u32,
    pub vg_n: u32,
    pub vg_cap: u32,
    pub vg_base: u32,
    pub vg_pad: u32,
}

/// Snapshot of the ledger (§8, fixed point, quantum 2^-32). The GPU keeps int64
/// accumulators that the host re-bases into these i128 totals before they can
/// approach 2^62 (spec §10.6), so the sums are exact for any run length.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ledger {
    pub step: u64,
    pub q: [i128; NQ],
}

pub fn unfix128(q: i128) -> f64 {
    q as f64 * (1.0 / 4294967296.0)
}

impl Ledger {
    pub fn q_class(&self, c: usize) -> f64 {
        unfix128(self.q[c])
    }
    pub fn q_total_fix(&self) -> i128 {
        self.q[..MAX_CLASSES].iter().sum()
    }
    pub fn r(&self) -> f64 {
        unfix128(self.q[Q_R])
    }
    pub fn s(&self) -> f64 {
        unfix128(self.q[Q_S])
    }
    pub fn u(&self) -> f64 {
        unfix128(self.q[Q_U])
    }
    pub fn bad(&self) -> i128 {
        self.q[Q_BAD]
    }
    /// §8.3 booked U = U(0) + Q_total + R, in fixed point.
    pub fn u_booked_fix(&self, u0: i128) -> i128 {
        u0 + self.q_total_fix() + self.q[Q_R]
    }
}

/// Cumulative §11.2 reaction event counters (oracle layout, reactions.py).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Events {
    pub k: usize,
    pub nbins: usize,
    /// attempts, form, break, swap, pair_prop, swap_prop, invalid, reject
    pub totals: [u64; N_TOTALS],
    /// form[ta][tb][bin], ta ≤ tb, flattened
    pub form: Vec<u64>,
    pub brk: Vec<u64>,
    /// swap[ta][tb][tc][bin(r_ab)][bin(r_bc)], flattened
    pub swap: Vec<u64>,
}

impl Events {
    pub fn form_events(&self) -> u64 {
        self.form.iter().sum()
    }
    pub fn break_events(&self) -> u64 {
        self.brk.iter().sum()
    }
    pub fn swap_events(&self) -> u64 {
        self.swap.iter().sum()
    }
}

/// A §6.3 barrier evaluation for `GpuSim::gpu_barriers` (test kernel k_test_barrier):
/// Form/Break of a pair of types (ti, tj) with catalysis sum Λ, or Swap a–b + c -> a + b–c with
/// Λ(a, b) and Λ(b, c).
#[derive(Clone, Copy, Debug)]
pub enum BarrierQuery {
    Pair { lam: f32, ti: u32, tj: u32 },
    Swap { lab: f32, lbc: f32, ta: u32, tb: u32, tc: u32 },
}

/// Cumulative §6.7 excitation event counters (oracle excitation.py layout; ADR-0022).
/// The first type index is always the atom b whose state changed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct XEvents {
    pub k: usize,
    pub nbins: usize,
    /// attempts, flip_prop, coupled_prop, invalid, reject, flip_up, flip_down, xform, xbreak
    pub totals: [u64; N_XTOTALS],
    /// xflip[t][0 up, 1 down], flattened
    pub flip: Vec<u64>,
    /// xform[t_b][t_j][bin(r)]: coupled Forms, b = the carrier that was excited
    pub form: Vec<u64>,
    /// xbreak[t_b][t_j][bin(r)]: coupled Breaks, b = the atom that became excited
    pub brk: Vec<u64>,
}

impl XEvents {
    pub fn flip_up(&self) -> u64 {
        self.flip.iter().step_by(2).sum()
    }
    pub fn flip_down(&self) -> u64 {
        self.flip.iter().skip(1).step_by(2).sum()
    }
    pub fn xform(&self) -> u64 {
        self.form.iter().sum()
    }
    pub fn xbreak(&self) -> u64 {
        self.brk.iter().sum()
    }
}

/// Excitation histogram (observation only; with the exp-010b histogram and the law on).
/// Binned like `RxnHist` (same width, bins and vents): flips at x_b, coupled moves at the
/// b–j midpoint (where §6.7 evaluates T). kind 0 flip up, 1 flip down, 2 coupled Form,
/// 3 coupled Break. 64-bit counters:
///   cnt[kind][vent][bin]
///   es [kind][vent][bin]   Σ Δ(Σ e·E*) of those events, signed fixed point (2^-32 kT)
///   du [kind][vent][bin]   Σ ΔU_total booked (heat absorbed from the bath), signed fixed point
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct XHist {
    pub cnt: Vec<u64>,
    pub es: Vec<i64>,
    pub du: Vec<i64>,
    /// xpair[kind][K*K][bin]: coupled Form (0) / Break (1) counts by the bonded pair's types
    /// (pair index lo*K + hi), binned like `cnt` but summed over vents (exp-012b).
    pub pair: Vec<u64>,
}

/// 64-bit counters of the excitation histogram: cnt, es, du [4][nv][nd] + xpair [2][K*K][nd].
pub fn n_xhist_counters(nv: usize, nd: usize, k: usize) -> usize {
    12 * nv * nd + 2 * k * k * nd
}

/// Reaction grid (§10.3): cells per axis and colours per axis.
/// Side ≥ 2·r_react + 0.01 (the margin covers f32 rounding of the cell assignment).
/// Default: the largest even count (4 colour classes). `colours = 3` asks for 3 colours
/// per axis (9 classes) with a count that is not ≡ 1 mod 3, as the spec allows for odd
/// counts. Fewer than 2 cells: one cell, one colour (fully sequential, = §10.2).
pub fn reaction_grid(l: f64, r_react: f64, colours: u32) -> (u32, u32) {
    let f = (l / (2.0 * r_react + 0.01)).floor() as u32;
    if colours == 3 {
        let mut nc = f;
        while nc >= 3 && nc % 3 == 1 {
            nc -= 1;
        }
        if nc >= 3 {
            return (nc, 3);
        }
    }
    if f >= 2 {
        (f - f % 2, 2)
    } else {
        (1, 1)
    }
}

/// exp-010b reaction-event histogram (observation only, law 6; spec §10.5: integer atomics,
/// order-independent). Accepted Form / Break / Swap events are binned by the torus distance
/// of the reaction point (pair midpoint; Swap centroid of a, b, c — the points whose T the
/// §6.4 acceptance uses) to the nearest vent centre. No kernel reads these words, so the
/// trajectory is bit-identical with the histogram on or off (test `rxn_hist_observation_only`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HistSpec {
    /// Bin width in σ.
    pub width: f64,
    /// Number of distance bins; the last bin also takes every r beyond it.
    pub nbins: u32,
}

/// Resolved histogram layout in the rxn buffer (64-bit counters, two u32 words each):
///   cnt[kind][vent][bin]        kind 0 Form, 1 Break, 2 Swap (accepted events)
///   du [kind][vent][bin]        Σ ΔU of those events, signed int64 fixed point (2^-32 kT);
///                               ΔU > 0 = energy taken from the bath (heat absorbed by chemistry)
///   pair[pk][K*K][bin]          pk 0 Form, 1 Break, 2 Swap bond lost (a–b), 3 Swap bond gained (b–c);
///                               type pair index lo*K + hi (lo ≤ hi)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HistLayout {
    pub base_word: u32,
    pub nd: u32,
    pub nv: u32,
    pub k: u32,
    pub width: f64,
}

impl HistLayout {
    pub fn n_cnt(&self) -> usize {
        (3 * self.nv * self.nd) as usize
    }
    pub fn n_counters(&self) -> usize {
        2 * self.n_cnt() + (4 * self.k * self.k * self.nd) as usize
    }
    pub fn words(&self) -> usize {
        2 * self.n_counters()
    }
}

/// Cumulative histogram read back from the GPU (layout as `HistLayout`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RxnHist {
    pub cnt: Vec<u64>,
    pub du: Vec<i64>,
    pub pair: Vec<u64>,
}

/// Options fixed at construction.
#[derive(Clone, Debug)]
pub struct SimOptions {
    pub wg: Option<u32>,
    pub subgroups: Option<bool>,
    /// Reaction sweeps on (default: p_att > 0).
    pub reactions: Option<bool>,
    /// Colours per axis of the reaction grid (2 default, or 3).
    pub colours: u32,
    /// §6.2 attempt rate k_att (default: the export's physics, 100/τ).
    pub k_att: Option<f64>,
    /// Explicit p_att override, tests only; must be ≤ 0.2 like any p_att (see `Meta::attempt`).
    pub p_att_override: Option<f64>,
    /// exp-010b reaction-event histogram (None = off, the default).
    pub hist: Option<HistSpec>,
    /// Switch the ADR-0022 excitation law on although the export does not (CLI
    /// --law-excitation; the export must carry E*_t). An export with law_excitation is always on.
    pub law_excitation: bool,
    /// Switch the ADR-0023 kinetic-lock law on although the export does not (CLI
    /// --law-kinetic-lock). An export with law_kinetic_lock is always on.
    pub law_kinetic_lock: bool,
    /// ADR-0023 §6.3 arm "A" or "F" (CLI --kinetic-lock-arm); None = the export's, else "A".
    pub kinetic_lock_arm: Option<String>,
    /// Switch the ADR-0024 light law on although the export does not (CLI --law-light; needs the
    /// excitation law). An export with law_light is always on.
    pub law_light: bool,
    /// Find the vents near a point through a grid (true) or loop over all of them (false). None: grid above 16
    /// vents. Same bits either way; tests compare the two.
    pub vent_grid: Option<bool>,
}

impl Default for SimOptions {
    fn default() -> Self {
        SimOptions {
            wg: None,
            subgroups: None,
            reactions: None,
            colours: 2,
            k_att: None,
            p_att_override: None,
            hist: None,
            law_excitation: false,
            law_kinetic_lock: false,
            kinetic_lock_arm: None,
            law_light: false,
            vent_grid: None,
        }
    }
}

/// §7.1 lookup grid: for every cell (side ≥ 4 σ) the vents whose disc of radius 1.2 R (where s(q) > 0) can reach a
/// point in it, ascending. Returns (cells per axis, entries per cell, entries; -1 = none). The 0.05 σ margin covers
/// f32 rounding of the cell index and of the distance.
fn vent_grid(vents: &[[f64; 4]], l: f64) -> (u32, u32, Vec<f32>) {
    let n = ((l / 4.0).floor() as usize).clamp(1, 512);
    let side = l / n as f64;
    let mut cells: Vec<Vec<usize>> = vec![Vec::new(); n * n];
    for (v, c) in vents.iter().enumerate() {
        for gy in 0..n {
            // distance along one axis from the vent centre to the nearest point of a cell, minimum image
            let gap = |g: usize, x: f64| {
                let d = (g as f64 + 0.5) * side - x;
                ((d - l * (d / l).round()).abs() - 0.5 * side).max(0.0)
            };
            let dy = gap(gy, c[1]);
            let reach = 1.2 * c[2] + 0.05;
            if dy > reach {
                continue;
            }
            for gx in 0..n {
                let dx = gap(gx, c[0]);
                if dx * dx + dy * dy <= reach * reach {
                    cells[gy * n + gx].push(v);
                }
            }
        }
    }
    let cap = cells.iter().map(|c| c.len()).max().unwrap_or(0).max(1);
    let mut flat = vec![-1f32; n * n * cap];
    for (i, c) in cells.iter().enumerate() {
        for (k, &v) in c.iter().enumerate() {
            flat[i * cap + k] = v as f32;
        }
    }
    (n as u32, cap as u32, flat)
}

struct Pipes {
    mv: wgpu::ComputePipeline,
    bin: wgpu::ComputePipeline,
    scan_blocks: wgpu::ComputePipeline,
    scan_top: wgpu::ComputePipeline,
    scan_add: wgpu::ComputePipeline,
    scatter: wgpu::ComputePipeline,
    sort: wgpu::ComputePipeline,
    forces: wgpu::ComputePipeline,
    forces_init: wgpu::ComputePipeline,
    finish_step: wgpu::ComputePipeline,
    finish_init: wgpu::ComputePipeline,
    reduce: wgpu::ComputePipeline,
    reorder_gather: wgpu::ComputePipeline,
    reorder_bonds: wgpu::ComputePipeline,
    react: Vec<wgpu::ComputePipeline>,
    xreact: Vec<wgpu::ComputePipeline>,
    x_mark: wgpu::ComputePipeline,
    x_prep: wgpu::ComputePipeline,
    rxn_mark: wgpu::ComputePipeline,
    rxn_prep: wgpu::ComputePipeline,
    finish_frozen: wgpu::ComputePipeline,
    test_philox: wgpu::ComputePipeline,
    test_fix: wgpu::ComputePipeline,
    test_barrier: wgpu::ComputePipeline,
}

pub struct GpuSim {
    pub gpu: Arc<Gpu>,
    pub wg: u32,
    /// Steps recorded per command buffer (from Tuning; may be overridden).
    pub steps_per_submit: u32,
    /// Permute storage slots into cell order every this many steps (0 = never).
    pub reorder_every: u32,
    /// Whether the ledger reduction uses subgroup operations.
    pub subgroups: bool,
    /// Max workgroups per dispatch dimension; larger dispatches are split 2-D
    /// (adapter limit, ≤ 65535; lowered only by tests to exercise the 2-D path).
    pub max_wg_dim: u32,
    steps_since_reorder: u64,
    /// Reaction sweep after every motion step (§6).
    pub reactions: bool,
    /// exp-010b event histogram layout (None = off).
    pub hist: Option<HistLayout>,
    /// Resolved §6.2 attempt probability (p_att = k_att·Δt, or a test override).
    pub attempt: crate::state::Attempt,
    /// Resolved ADR-0022 excitation law (spec v0.3-draft); `xlaw.on` false = v0.2.3.
    pub xlaw: Excitation,
    /// The §6.7 channel runs every step (law on and p_x > 0; p_x = 0 nests v0.2.3, §6.8).
    pub x_run: bool,
    /// Resolved ADR-0023 kinetic-lock law (spec v0.4-draft); `lock.on` false = v0.3.
    pub lock: KineticLock,
    /// Resolved ADR-0024 light law (spec v0.6); `light.on` false = v0.4.
    pub light: Light,
    /// Workgroups per colour dispatch of k_react.
    react_nwg: Vec<u32>,
    /// Re-base the GPU ledger into the host totals at least every this many steps.
    pub rebase_every: u64,
    steps_since_rebase: u64,
    ledger_base: [i128; NQ],
    pub params: Params,
    pub nwg_atoms: u32,
    pub nblocks: u32,
    pos: [wgpu::Buffer; 2],
    f: [wgpu::Buffer; 2],
    e: [wgpu::Buffer; 2],
    params_buf: wgpu::Buffer,
    ledger_buf: wgpu::Buffer,
    ctrl_buf: wgpu::Buffer,
    test_io: wgpu::Buffer,
    types_buf: wgpu::Buffer,
    bonds_buf: wgpu::Buffer,
    id_buf: wgpu::Buffer,
    tmp_bonds: wgpu::Buffer,
    /// Reorder scratch: [0, n) types, [n, 2n) atom ids (one buffer: Metal's 29-buffer limit).
    tmp_types: wgpu::Buffer,
    staging: wgpu::Buffer,
    rxn_buf: wgpu::Buffer,
    rxn_words: usize,
    bslot_buf: wgpu::Buffer,
    /// §2.5 excited state e, one u32 per atom id (not per slot: no reorder needed).
    xs_buf: wgpu::Buffer,
    bg: [wgpu::BindGroup; 2],
    pipes: Pipes,
    /// Bind group used by the next step; the current state is in pos[parity].
    parity: usize,
    /// Host mirror of the GPU step counter.
    pub step: u64,
    /// U at initialisation, fixed point (§8.3 reference).
    pub u0_fix: i128,
}

fn storage(dev: &wgpu::Device, label: &str, size: usize) -> wgpu::Buffer {
    dev.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: size.max(16).next_multiple_of(16) as u64,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    })
}

fn storage_init(dev: &wgpu::Device, label: &str, data: &[u8]) -> wgpu::Buffer {
    let mut v = data.to_vec();
    v.resize(data.len().max(16).next_multiple_of(16), 0);
    dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents: &v,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
    })
}

/// §10.6 / ADR-0024 R7: the first int64 ledger slot (light line included) whose magnitude reached 2^62
/// before re-basing, if any. `read_ledger` refuses such a ledger.
pub fn ledger_overflow(raw: &[i64; NQ]) -> Option<usize> {
    raw.iter().position(|v| v.unsigned_abs() >= 1u64 << 62)
}

/// Number of 64-bit §6.7 event counters: totals, xflip[K][2], xform[K][K][nb], xbreak[K][K][nb].
pub fn n_xcounters(k: usize, nbins: usize) -> usize {
    N_XTOTALS + 2 * k + 2 * k * k * nbins
}

fn lam_ok_for(m: &crate::state::Meta) -> bool {
    let k = m.k;
    m.lam.len() == k && m.lam.iter().all(|r| r.len() == k && r.iter().all(|c| c.len() == k))
}

/// Cells per axis: floor(L / cut) with cut = max(r_c, r_react, r_cat), < 3 → 1 (oracle world.py).
pub fn n_cells_for(l: f64, cut: f64) -> u32 {
    let nc = (l / cut).floor() as u32;
    if nc >= 3 {
        nc
    } else {
        1
    }
}

impl GpuSim {
    pub fn new(gpu: Arc<Gpu>, st: &State, wg: Option<u32>) -> Result<GpuSim> {
        Self::new_opts(gpu, st, SimOptions { wg, ..Default::default() })
    }

    /// As `new`, choosing the reduction path (subgroups only if the device has them).
    pub fn new_with(gpu: Arc<Gpu>, st: &State, wg: Option<u32>, subgroups: bool) -> Result<GpuSim> {
        Self::new_opts(gpu, st, SimOptions { wg, subgroups: Some(subgroups), ..Default::default() })
    }

    pub fn new_opts(gpu: Arc<Gpu>, st: &State, opts: SimOptions) -> Result<GpuSim> {
        let wg = opts.wg.unwrap_or(gpu.tuning.wg);
        let subgroups = opts.subgroups.unwrap_or(gpu.tuning.subgroups);
        if !matches!(wg, 32 | 64 | 128 | 256) {
            bail!("workgroup size {wg} not supported (32, 64, 128, 256)");
        }
        let m = &st.meta;
        let ph = &m.physics;
        let n = m.n as u32;
        let l = m.l;
        if (l as f32) as f64 != l {
            bail!("box L = {l} is not an f32 value; re-export with engine/tools/export_oracle_state.py");
        }
        let cut = ph.r_c.max(ph.r_react).max(ph.r_cat);
        if l < 2.0 * cut {
            bail!("box L={l} too small for minimum image with cut-off {cut}");
        }
        let nc = n_cells_for(l, cut);
        let ncell = nc * nc;
        if m.class_t.len() > MAX_CLASSES {
            bail!("{} bath classes > {MAX_CLASSES} supported", m.class_t.len());
        }
        if m.vents.len() > MAX_VENTS {
            bail!("more than {MAX_VENTS} vents");
        }
        let many_vents = m.vents.len() > FIXED_VENTS;
        if many_vents && opts.hist.is_some() {
            bail!("the event histogram keeps one table per vent and supports at most {FIXED_VENTS} vents");
        }
        let integrator = match m.integrator.as_str() {
            "lm" => 1,
            "euler" => 0,
            s => bail!("unknown integrator {s}"),
        };
        let key = derive_key(m.run_seed, PURPOSE_MOVE);
        if key != m.move_key {
            bail!("MOVE key mismatch: engine {key:?} vs export {:?}", m.move_key);
        }
        // ---- reactions (§6, §10.3)
        let att = m.attempt(opts.k_att, opts.p_att_override)?;
        let reactions = opts.reactions.unwrap_or(att.p_att > 0.0);
        let xlaw = m.excitation(opts.law_excitation, opts.k_att)?;
        let x_run = xlaw.on && xlaw.p_x > 0.0;
        if xlaw.on && !lam_ok_for(m) {
            bail!("the excitation law needs the catalysis table lam[K][K][K] (Λ̂, §6.7); re-export");
        }
        let lock = m.kinetic_lock(opts.law_kinetic_lock, opts.kinetic_lock_arm.as_deref())?;
        let light = m.light(opts.law_light, xlaw.on)?;
        // ADR-0024: the light line is the ledger slot after the bath classes (oracle Simulation.light_slot)
        if light.on && m.class_t.len() >= MAX_CLASSES {
            bail!("light needs a free ledger slot: {} bath classes + light > {MAX_CLASSES}", m.class_t.len());
        }
        let k = m.k;
        let lam_ok = m.lam.len() == k && m.lam.iter().all(|r| r.len() == k && r.iter().all(|c| c.len() == k));
        if reactions && !lam_ok {
            bail!("export has no catalysis table lam[K][K][K]; re-export (engine/tools) or add it with tools/add_lam.py");
        }
        if m.valence.iter().any(|&v| v > 4) {
            bail!("valence > 4 not supported (bond rows have 4 slots)");
        }
        let (nc_r, ncol) = reaction_grid(l, ph.r_react, opts.colours);
        let side_r = (l / nc_r as f64) as f32;
        if nc_r > 1 && (side_r as f64) < 2.0 * ph.r_react {
            bail!("reaction cell side {side_r} < 2 r_react");
        }
        let nbins = ((ph.r_react / 0.1) - 1e-9).ceil() as u32;
        let ku = k as u32;
        let ev_form = N_TOTALS as u32;
        let ev_break = ev_form + ku * ku * nbins;
        let ev_swap = ev_break + ku * ku * nbins;
        let n_counters = ev_swap as usize + (ku * ku * ku * nbins * nbins) as usize;
        let rxn_words = RX_EV + 2 * n_counters;
        // proposer lists: global list (gcap) and per reaction cell (rcap each); with the
        // excitation channel the same capacities serve both channels (p = max(p_att, p_x))
        let pcap = if x_run { att.p_att.max(xlaw.p_x) } else { att.p_att };
        let npf = n as f64 * pcap;
        let gcap = ((npf + 10.0 * npf.sqrt() + 256.0).ceil() as u32).min(n).max(1);
        let ncell_r = nc_r * nc_r;
        let per_cell = pcap * (side_r as f64).powi(2) * 2.5;
        let rcap = ((per_cell + 16.0).ceil() as u32).min(RCAP_MAX).min(n.max(1));
        let rl_base = rxn_words as u32;
        let rl_list = rl_base + 1 + ncell_r;
        let rl_glist = rl_list + ncell_r * rcap;
        let mut rxn_total = (rl_glist + gcap) as usize;
        // histogram words go after everything else, so the layout is unchanged when it is off
        let hist = match opts.hist {
            Some(h) => {
                if !(h.width > 0.0) || h.nbins == 0 {
                    bail!("histogram needs width > 0 and nbins > 0");
                }
                let lay = HistLayout {
                    base_word: rxn_total as u32,
                    nd: h.nbins,
                    nv: (m.vents.len() as u32).max(1),
                    k: k as u32,
                    width: h.width,
                };
                rxn_total += lay.words();
                Some(lay)
            }
            None => None,
        };
        // ADR-0022 words go after everything else, so nothing moves with the law off
        let (mut xl_base, mut xl_list, mut xl_glist, mut xev, mut xh_base) = (0u32, 0u32, 0u32, 0u32, 0u32);
        if xlaw.on {
            xl_base = rxn_total as u32;
            xl_list = xl_base + 1 + ncell_r;
            xl_glist = xl_list + ncell_r * rcap;
            xev = xl_glist + gcap;
            rxn_total = xev as usize + 2 * n_xcounters(k, nbins as usize);
            if let Some(h) = hist {
                xh_base = rxn_total as u32;
                rxn_total += 2 * n_xhist_counters(h.nv as usize, h.nd as usize, k);
            }
        }
        let xthr = (xlaw.p_x * 9007199254740992.0).ceil() as u64;
        let mut xkeys = [0u32; 10];
        for (q, p) in [PURPOSE_XORDER, PURPOSE_XPROPOSE, PURPOSE_XKIND, PURPOSE_XPICK, PURPOSE_XACCEPT].iter().enumerate()
        {
            let kk = derive_key(m.run_seed, *p);
            xkeys[2 * q] = kk[0];
            xkeys[2 * q + 1] = kk[1];
        }
        if !xlaw.on {
            xkeys = [0; 10];
        }
        let pthr = (att.p_att * 9007199254740992.0).ceil() as u64;
        let mut keys = [0u32; 12];
        for (q, p) in [PURPOSE_ORDER, PURPOSE_PROPOSE, PURPOSE_KIND, PURPOSE_PICK1, PURPOSE_PICK2, PURPOSE_ACCEPT]
            .iter()
            .enumerate()
        {
            let kk = derive_key(m.run_seed, *p);
            keys[2 * q] = kk[0];
            keys[2 * q + 1] = kk[1];
        }
        let g0 = ph.other.get("G0").and_then(|v| v.as_f64()).unwrap_or(4.0);
        let g0s = ph.other.get("G0s").and_then(|v| v.as_f64()).unwrap_or(3.0);

        let nwg_atoms = n.div_ceil(wg);
        let nblocks = ncell.div_ceil(wg);
        // two-level ledger reduction when there are more partials than one workgroup
        let (fin_off, fin_n) = if nwg_atoms > wg { (nwg_atoms * NQ as u32, nwg_atoms.div_ceil(wg)) } else { (0, nwg_atoms) };
        // vents: in the fixed part of the tables, or after it; the grid comes last
        let nv = m.vents.len();
        let (v_base, vc_base, vg_base) =
            if many_vents { (TABLE_LEN, TABLE_LEN + 4 * nv, TABLE_LEN + 5 * nv) } else { (128, 192, TABLE_LEN) };
        let (v_base, vc_base, vg_base) = (v_base as u32, vc_base as u32, vg_base as u32);
        let grid = (nv > 0 && opts.vent_grid.unwrap_or(many_vents)).then(|| vent_grid(&m.vents, l));
        let params = Params {
            n,
            nc,
            ncell,
            nvents: m.vents.len() as u32,
            key0: key[0],
            key1: key[1],
            integrator,
            nblocks,
            box_l: l as f32,
            half_l: (0.5 * l) as f32,
            cell_size: (l / nc as f64) as f32,
            dt: ph.dt as f32,
            mu: ph.mu as f32,
            t0: ph.t0 as f32,
            a_rep: ph.a as f32,
            rc: ph.r_c as f32,
            sigma: ph.sigma as f32,
            ks: ph.k_s as f32,
            r0: ph.r0 as f32,
            hot_thr: ph.hot_threshold as f32,
            k: m.k as u32,
            nwg_atoms,
            fin_off,
            fin_n,
            nclass: m.class_t.len() as u32,
            h_base: hist.map(|h| h.base_word).unwrap_or(0),
            h_nd: hist.map(|h| h.nd).unwrap_or(0),
            h_nv: hist.map(|h| h.nv).unwrap_or(0),
            nc_r,
            ncol,
            nbins,
            ev_form,
            ev_break,
            ev_swap,
            prop_hi: (pthr >> 26) as u32,
            prop_lo: (pthr & ((1 << 26) - 1)) as u32,
            side_r,
            r_react: ph.r_react as f32,
            r_cat: ph.r_cat as f32,
            g0: g0 as f32,
            g0s: g0s as f32,
            h_w: hist.map(|h| h.width as f32).unwrap_or(0.0),
            rl_base,
            rl_list,
            rl_glist,
            rl_rec: 0,
            rcap,
            gcap,
            t_light: if light.on { light.t_l as f32 } else { 0.0 },
            light_slot: if light.on { m.class_t.len() as u32 } else { 0 },
            keys,
            x_on: xlaw.on as u32,
            xprop_hi: (xthr >> 26) as u32,
            xprop_lo: (xthr & ((1 << 26) - 1)) as u32,
            gx: if xlaw.on { xlaw.g_x as f32 } else { 0.0 },
            xl_base,
            xl_list,
            xl_glist,
            xev,
            xh_base,
            lock_on: lock.on as u32,
            lock_armf: lock.arm_f() as u32,
            kappa0: if lock.arm_f() { lock.kappa0 as f32 } else { 0.0 },
            xkeys,
            v_base,
            vc_base,
            vg_n: grid.as_ref().map_or(0, |g| g.0),
            vg_cap: grid.as_ref().map_or(0, |g| g.1),
            vg_base,
            vg_pad: 0,
        };
        let mut tables = vec![0f32; vg_base as usize];
        for a in 0..m.k {
            for b in 0..m.k {
                tables[a * MAXK + b] = m.eps[a][b] as f32;
                tables[64 + a * MAXK + b] = m.b[a][b] as f32;
            }
        }
        for (v, row) in m.vents.iter().enumerate() {
            for c in 0..4 {
                tables[v_base as usize + 4 * v + c] = row[c] as f32;
            }
            tables[vc_base as usize + v] = m.vent_class[v] as f32;
        }
        if let Some(g) = &grid {
            tables.extend_from_slice(&g.2);
        }
        if lam_ok {
            for c in 0..k {
                for a in 0..k {
                    for b in 0..k {
                        tables[OFF_LAM + (c * MAXK + a) * MAXK + b] = m.lam[c][a][b] as f32;
                    }
                }
            }
        }
        for (t, v) in m.valence.iter().enumerate() {
            tables[OFF_VAL + t] = *v as f32;
        }
        for (t, e) in xlaw.estar.iter().enumerate() {
            tables[OFF_ESTAR + t] = *e as f32;
        }
        if lock.on {
            for a in 0..k {
                for b in 0..k {
                    tables[OFF_DG + a * MAXK + b] = lock.dg[a][b] as f32;
                }
            }
        }

        let dev = &gpu.device;
        let nu = n as usize;
        let pos32: Vec<f32> = st.pos.iter().flat_map(|p| [p[0] as f32, p[1] as f32]).collect();
        for (k, p) in pos32.iter().enumerate() {
            if !(*p >= 0.0 && *p < l as f32) || (*p as f64) != st.pos[k / 2][k % 2] {
                bail!("position {k} is not an f32 value in [0, L)");
            }
        }
        let bonds_flat: Vec<i32> = st.bonds.iter().flat_map(|r| *r).collect();
        let pos = [storage(dev, "pos_a", nu * 8), storage_init(dev, "pos_b", bytemuck::cast_slice(&pos32))];
        let f = [storage(dev, "f_a", nu * 8), storage(dev, "f_b", nu * 8)];
        let e = [storage(dev, "e_a", nu * 4), storage(dev, "e_b", nu * 4)];
        let types = storage_init(dev, "types", bytemuck::cast_slice(&st.types));
        let bonds = storage_init(dev, "bonds", bytemuck::cast_slice(&bonds_flat));
        let tables_buf = storage_init(dev, "tables", bytemuck::cast_slice(&tables));
        let cell_of = storage(dev, "cell_of", nu * 4);
        let cell_cnt = storage(dev, "cell_cnt", ncell as usize * 4);
        let cell_start = storage(dev, "cell_start", (ncell as usize + 1) * 4);
        let block_sum = storage(dev, "block_sum", nblocks as usize * 4);
        let cell_atoms = storage(dev, "cell_atoms", nu * 4);
        let sorted = storage(dev, "sorted", nu * 16);
        let aux = storage(dev, "aux", nu * 8);
        let partials = storage(dev, "partials", (fin_off as usize + fin_n as usize * NQ) * 8 + nwg_atoms as usize * NQ * 8);
        let ledger_buf = storage(dev, "ledger", NQ * 8);
        let ctrl = [(m.step & 0xffff_ffff) as u32, (m.step >> 32) as u32, 0, 0];
        let ctrl_buf = storage_init(dev, "ctrl", bytemuck::cast_slice(&ctrl));
        let test_io = storage(dev, "test_io", TEST_IO_WORDS * 4);
        // storage slot s holds atom id[s]; initially the identity
        let ids: Vec<u32> = (0..n).collect();
        let id_buf = storage_init(dev, "id", bytemuck::cast_slice(&ids));
        let bslot = storage_init(dev, "bslot", bytemuck::cast_slice(&bonds_flat));
        let tmp_bonds = storage(dev, "tmp_bonds", nu * 16);
        let tmp_types = storage(dev, "tmp_types_ids", nu * 8);
        let slot_of = storage_init(dev, "slot_of", bytemuck::cast_slice(&ids));
        let rxn_buf = storage(dev, "rxn", rxn_total * 4);
        let rrec = storage(dev, "rrec", gcap as usize * RS * 4);
        // §2.5 e per atom id (u32 0/1); a 16-byte placeholder with the law off (never read)
        let xs_buf = if xlaw.on {
            if st.exc.len() != nu {
                bail!("excited-state array has {} entries, N = {nu}", st.exc.len());
            }
            let xs: Vec<u32> = st.exc.iter().map(|&x| x as u32).collect();
            storage_init(dev, "xs", bytemuck::cast_slice(&xs))
        } else {
            if st.exc.iter().any(|&x| x != 0) {
                bail!("the state carries excited atoms but the excitation law is off");
            }
            storage(dev, "xs", 16)
        };
        let params_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("params"),
            contents: bytemuck::bytes_of(&params),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let staging = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("staging"),
            size: (nu * 16)
                .max(TEST_IO_WORDS * 4)
                .max(rxn_words * 4)
                .max(hist.map(|h| h.words() * 4).unwrap_or(0))
                .max(if xlaw.on { n_xcounters(k, nbins as usize) * 8 } else { 0 })
                .max(match (xlaw.on, hist) {
                    (true, Some(h)) => n_xhist_counters(h.nv as usize, h.nd as usize, k) * 8,
                    _ => 0,
                })
                .next_multiple_of(16) as u64,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        // ---- layout: binding 0 uniform, 1..N_BINDINGS-1 read_write storage
        let mut entries = vec![wgpu::BindGroupLayoutEntry {
            binding: 0,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer {
                ty: wgpu::BufferBindingType::Uniform,
                has_dynamic_offset: false,
                min_binding_size: None,
            },
            count: None,
        }];
        for b in 1..N_BINDINGS {
            entries.push(wgpu::BindGroupLayoutEntry {
                binding: b,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Storage { read_only: false },
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            });
        }
        let bgl = dev.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("ark"), entries: &entries });
        let mk_bg = |p: usize| {
            let q = 1 - p;
            let list: [&wgpu::Buffer; N_BINDINGS as usize] = [
                &params_buf, &pos[p], &pos[q], &f[p], &f[q], &e[p], &e[q], &types, &bonds, &tables_buf, &cell_of,
                &cell_cnt, &cell_start, &block_sum, &cell_atoms, &sorted, &aux, &partials, &ledger_buf, &ctrl_buf,
                &test_io, &id_buf, &bslot, &tmp_bonds, &tmp_types, &xs_buf, &slot_of, &rxn_buf, &rrec,
            ];
            let ents: Vec<wgpu::BindGroupEntry> = list
                .iter()
                .enumerate()
                .map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32, resource: b.as_entire_binding() })
                .collect();
            dev.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("ark"), layout: &bgl, entries: &ents })
        };
        let bg = [mk_bg(0), mk_bg(1)];

        let subgroups = subgroups && gpu.tuning.subgroups;
        let src = SHADER.replace("{{WG}}", &wg.to_string());
        let src = if subgroups {
            src.replace("{{SG_ENABLE}}", "// subgroup ops gated by Features::SUBGROUP (naga 30 rejects `enable subgroups;`)")
                .replace("{{SG_PARAM}}", ", @builtin(subgroup_invocation_id) sg_inv: u32")
                .replace("{{SG_ARG}}", "sg_inv")
                .replace("{{REDUCE_AND_STORE}}", REDUCE_SG)
        } else {
            src.replace("{{SG_ENABLE}}", "")
                .replace("{{SG_PARAM}}", "")
                .replace("{{SG_ARG}}", "0u")
                .replace("{{REDUCE_AND_STORE}}", REDUCE_WG)
        };
        let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("engine.wgsl"),
            source: wgpu::ShaderSource::Wgsl(src.into()),
        });
        let pl = dev.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("ark"),
            bind_group_layouts: &[Some(&bgl)],
            immediate_size: 0,
        });
        let mk_c = |ep: &str, consts: &[(&str, f64)]| {
            dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(ep),
                layout: Some(&pl),
                module: &module,
                entry_point: Some(ep),
                compilation_options: wgpu::PipelineCompilationOptions {
                    constants: consts,
                    // workgroup memory is initialised explicitly where it matters (engine.wgsl)
                    zero_initialize_workgroup_memory: false,
                },
                cache: None,
            })
        };
        let mk = |ep: &str| mk_c(ep, &[]);
        let ncolours = ncol * ncol;
        let react: Vec<wgpu::ComputePipeline> =
            (0..ncolours).map(|c| mk_c("k_react", &[("COLOUR", c as f64)])).collect();
        let xreact: Vec<wgpu::ComputePipeline> = if x_run {
            (0..ncolours).map(|c| mk_c("k_xreact", &[("COLOUR", c as f64)])).collect()
        } else {
            vec![]
        };
        let react_nwg: Vec<u32> = (0..ncolours)
            .map(|c| {
                let (ox, oy) = (c % ncol, c / ncol);
                let nx = (nc_r - ox).div_ceil(ncol);
                let ny = (nc_r - oy).div_ceil(ncol);
                (nx * ny).div_ceil(wg)
            })
            .collect();
        let pipes = Pipes {
            mv: mk("k_move"),
            bin: mk("k_bin"),
            scan_blocks: mk("k_scan_blocks"),
            scan_top: mk("k_scan_top"),
            scan_add: mk("k_scan_add"),
            scatter: mk("k_scatter"),
            sort: mk("k_sort"),
            forces: mk("k_forces"),
            forces_init: mk("k_forces_init"),
            finish_step: mk("k_finish_step"),
            finish_init: mk("k_finish_init"),
            reduce: mk("k_reduce_partials"),
            reorder_gather: mk("k_reorder_gather"),
            reorder_bonds: mk("k_reorder_bonds"),
            react,
            xreact,
            x_mark: mk("k_x_mark"),
            x_prep: mk("k_x_prep"),
            rxn_mark: mk("k_rxn_mark"),
            rxn_prep: mk("k_rxn_prep"),
            finish_frozen: mk("k_finish_frozen"),
            test_philox: mk("k_test_philox"),
            test_fix: mk("k_test_fix"),
            test_barrier: mk("k_test_barrier"),
        };

        let mut sim = GpuSim {
            gpu: gpu.clone(),
            wg,
            steps_per_submit: gpu.tuning.steps_per_submit,
            reorder_every: gpu.tuning.reorder_every,
            subgroups,
            max_wg_dim: gpu.limits.max_compute_workgroups_per_dimension.min(65535),
            steps_since_reorder: 0,
            reactions,
            hist,
            attempt: att,
            xlaw,
            lock,
            light,
            x_run,
            react_nwg,
            rebase_every: 10_000,
            steps_since_rebase: 0,
            ledger_base: [0; NQ],
            params,
            nwg_atoms,
            nblocks,
            pos,
            f,
            e,
            params_buf,
            ledger_buf,
            ctrl_buf,
            test_io,
            types_buf: types,
            bonds_buf: bonds,
            id_buf,
            tmp_bonds,
            tmp_types,
            staging,
            rxn_buf,
            rxn_words,
            bslot_buf: bslot,
            xs_buf,
            bg,
            pipes,
            parity: 0,
            step: m.step,
            u0_fix: 0,
        };
        sim.initialise();
        if sim.reorder_every > 0 {
            sim.reorder();
        }
        let led = sim.read_ledger()?;
        if led.bad() != 0 {
            bail!("non-finite initial forces/energies ({} values)", led.bad());
        }
        sim.u0_fix = led.q[Q_U];
        Ok(sim)
    }

    fn dims(&self, nwg: u32) -> (u32, u32) {
        let max = self.max_wg_dim.max(1);
        if nwg <= max {
            (nwg.max(1), 1)
        } else {
            (max, nwg.div_ceil(max))
        }
    }

    fn dispatch(&self, pass: &mut wgpu::ComputePass, pipe: &wgpu::ComputePipeline, nwg: u32) {
        let (x, y) = self.dims(nwg);
        pass.set_pipeline(pipe);
        pass.dispatch_workgroups(x, y, 1);
    }

    fn encode_cells(&self, pass: &mut wgpu::ComputePass) {
        let p = &self.pipes;
        self.dispatch(pass, &p.scan_blocks, self.nblocks);
        self.dispatch(pass, &p.scan_top, 1);
        self.dispatch(pass, &p.scan_add, self.nblocks);
        self.dispatch(pass, &p.scatter, self.nwg_atoms);
        self.dispatch(pass, &p.sort, self.nblocks);
    }

    fn encode_finish(&self, pass: &mut wgpu::ComputePass, init: bool) {
        if self.params.fin_off > 0 {
            self.dispatch(pass, &self.pipes.reduce, self.params.fin_n);
        }
        if !init && self.reactions {
            self.encode_react(pass);
        }
        if !init && self.x_run {
            self.encode_x(pass);
        }
        self.dispatch(pass, if init { &self.pipes.finish_init } else { &self.pipes.finish_step }, 1);
    }

    /// §6 sweep: the colour classes in their fixed sequence (§10.3).
    fn encode_react(&self, pass: &mut wgpu::ComputePass) {
        self.dispatch(pass, &self.pipes.rxn_mark, self.nwg_atoms);
        self.dispatch(pass, &self.pipes.rxn_prep, self.params.gcap.div_ceil(self.wg));
        for (pipe, &nwg) in self.pipes.react.iter().zip(&self.react_nwg) {
            if nwg > 0 {
                self.dispatch(pass, pipe, nwg);
            }
        }
    }

    /// §6.7 excitation channel after the §6.2 sweep (ADR-0022): mark, prepare, then the
    /// colour classes in the same fixed sequence as the sweep (§10.3).
    fn encode_x(&self, pass: &mut wgpu::ComputePass) {
        self.dispatch(pass, &self.pipes.x_mark, self.nwg_atoms);
        self.dispatch(pass, &self.pipes.x_prep, self.params.gcap.div_ceil(self.wg));
        for (pipe, &nwg) in self.pipes.xreact.iter().zip(&self.react_nwg) {
            if nwg > 0 {
                self.dispatch(pass, pipe, nwg);
            }
        }
    }

    /// Reaction grid (cells per axis, colours per axis).
    pub fn reaction_grid(&self) -> (u32, u32) {
        (self.params.nc_r, self.params.ncol)
    }

    /// Cell list + forces + U for the uploaded positions (state starts in pos[1]).
    fn initialise(&mut self) {
        let dev = &self.gpu.device;
        let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("init") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("init"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[0], &[]);
            self.dispatch(&mut pass, &self.pipes.bin, self.nwg_atoms);
            self.encode_cells(&mut pass);
            self.dispatch(&mut pass, &self.pipes.forces_init, self.nwg_atoms);
            self.encode_finish(&mut pass, true);
        }
        self.gpu.queue.submit([enc.finish()]);
        self.parity = 1;
    }

    /// Advance `nsteps` steps; records up to `steps_per_submit` steps per command
    /// buffer. Does not wait for completion.
    pub fn advance(&mut self, nsteps: u64) {
        let chunk = self.steps_per_submit.max(1) as u64;
        let mut left = nsteps;
        while left > 0 {
            let mut k = left.min(chunk);
            if self.reorder_every > 0 {
                k = k.min((self.reorder_every as u64).saturating_sub(self.steps_since_reorder).max(1));
            }
            let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("steps") });
            {
                let mut pass =
                    enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("steps"), timestamp_writes: None });
                for _ in 0..k {
                    pass.set_bind_group(0, &self.bg[self.parity], &[]);
                    self.dispatch(&mut pass, &self.pipes.mv, self.nwg_atoms);
                    self.encode_cells(&mut pass);
                    self.dispatch(&mut pass, &self.pipes.forces, self.nwg_atoms);
                    self.encode_finish(&mut pass, false);
                    self.parity ^= 1;
                }
            }
            self.gpu.queue.submit([enc.finish()]);
            let _ = self.gpu.device.poll(wgpu::PollType::Poll);
            left -= k;
            self.step += k;
            self.steps_since_reorder += k;
            self.steps_since_rebase += k;
            if self.reorder_every > 0 && self.steps_since_reorder >= self.reorder_every as u64 {
                self.reorder();
            }
            if self.steps_since_rebase >= self.rebase_every {
                self.rebase();
            }
        }
    }

    /// Bind group whose "new" buffers hold the current state (frozen sweeps).
    fn bg_state(&self) -> &wgpu::BindGroup {
        &self.bg[self.parity ^ 1]
    }

    /// Cell list of the current positions (for frozen-position sweeps).
    fn rebuild_cells(&self, pass: &mut wgpu::ComputePass) {
        pass.set_bind_group(0, self.bg_state(), &[]);
        self.dispatch(pass, &self.pipes.bin, self.nwg_atoms);
        self.encode_cells(pass);
    }

    fn encode_frozen_sweep(&self, pass: &mut wgpu::ComputePass) {
        pass.set_bind_group(0, self.bg_state(), &[]);
        self.encode_react(pass);
        if self.x_run {
            self.encode_x(pass);
        }
        self.dispatch(pass, &self.pipes.finish_frozen, 1);
    }

    /// Reaction sweeps with frozen positions (the oracle's `advance(n, do_move=False)`;
    /// §6.4 detailed-balance tests). Each sweep uses step counter s and increments it.
    pub fn advance_frozen(&mut self, nsweeps: u64) {
        let chunk = self.steps_per_submit.max(1) as u64;
        let mut left = nsweeps;
        let mut first = true;
        while left > 0 {
            let k = left.min(chunk);
            let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("frozen") });
            {
                let mut pass =
                    enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("frozen"), timestamp_writes: None });
                if first {
                    self.rebuild_cells(&mut pass);
                    first = false;
                }
                for _ in 0..k {
                    self.encode_frozen_sweep(&mut pass);
                }
            }
            self.gpu.queue.submit([enc.finish()]);
            let _ = self.gpu.device.poll(wgpu::PollType::Poll);
            left -= k;
            self.step += k;
        }
    }

    /// Frozen sweeps, recording the bond table (indexed by atom id) every `stride` sweeps
    /// (`nsamples` samples, `nsamples·stride` sweeps); `sink` receives `batch` snapshots at
    /// a time. At p_att = 0.2 (the §6.2 maximum), stride 5 matches the oracle's detailed-
    /// balance test (one sample every 5 sweeps).
    pub fn frozen_bond_samples(
        &mut self,
        nsamples: u64,
        stride: u64,
        batch: u64,
        mut sink: impl FnMut(&[[i32; 4]]),
    ) {
        let stride = stride.max(1);
        let n = self.params.n as u64;
        let ids = self.read_ids();
        let snap_bytes = n * 16;
        let batch = batch.max(1);
        let buf = self.gpu.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("snapshots"),
            size: (snap_bytes * batch).next_multiple_of(16),
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut done = 0u64;
        let mut first = true;
        let mut by_id = vec![[-1i32; 4]; n as usize];
        while done < nsamples {
            let k = batch.min(nsamples - done);
            let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("frozen") });
            for t in 0..k {
                {
                    let mut pass = enc
                        .begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("frozen"), timestamp_writes: None });
                    if first {
                        self.rebuild_cells(&mut pass);
                        first = false;
                    }
                    for _ in 0..stride {
                        self.encode_frozen_sweep(&mut pass);
                    }
                }
                enc.copy_buffer_to_buffer(&self.bonds_buf, 0, &buf, t * snap_bytes, snap_bytes);
            }
            self.gpu.queue.submit([enc.finish()]);
            let slice = buf.slice(0..k * snap_bytes);
            slice.map_async(wgpu::MapMode::Read, |r| r.expect("map failed"));
            let _ = self.gpu.device.poll(wgpu::PollType::wait_indefinitely());
            {
                let data = slice.get_mapped_range().expect("mapped range");
                let rows: &[[i32; 4]] = bytemuck::cast_slice(&data);
                for t in 0..k as usize {
                    let snap = &rows[t * n as usize..(t + 1) * n as usize];
                    for (s, &a) in ids.iter().enumerate() {
                        by_id[a as usize] = snap[s];
                    }
                    sink(&by_id);
                }
            }
            buf.unmap();
            done += k;
            self.step += k * stride;
        }
    }

    /// Move the GPU's cumulative ledger slots into the host's i128 totals (exact),
    /// so the int64 accumulators never approach 2^62 (§10.6). U is instantaneous and kept.
    pub fn rebase(&mut self) {
        let raw = self.read_ledger_raw();
        let mut words = [0u32; 2 * NQ];
        for q in 0..NQ {
            if q == Q_U {
                words[2 * q] = raw[q] as u64 as u32;
                words[2 * q + 1] = ((raw[q] as u64) >> 32) as u32;
            } else {
                self.ledger_base[q] += raw[q] as i128;
            }
        }
        self.gpu.queue.write_buffer(&self.ledger_buf, 0, bytemuck::cast_slice(&words));
        self.steps_since_rebase = 0;
    }

    /// Permute storage slots into the current cell order (sorted by cell, then atom id).
    /// Pure data movement: the physics is keyed by atom id, so results are unchanged.
    pub fn reorder(&mut self) {
        let n = self.params.n as u64;
        let dev = &self.gpu.device;
        let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("reorder") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("gather"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[self.parity], &[]);
            self.dispatch(&mut pass, &self.pipes.reorder_gather, self.nwg_atoms);
        }
        enc.copy_buffer_to_buffer(&self.tmp_types, 0, &self.types_buf, 0, n * 4);
        enc.copy_buffer_to_buffer(&self.tmp_bonds, 0, &self.bonds_buf, 0, n * 16);
        enc.copy_buffer_to_buffer(&self.tmp_types, n * 4, &self.id_buf, 0, n * 4);
        self.parity ^= 1;
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("bslot"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[self.parity], &[]);
            self.dispatch(&mut pass, &self.pipes.reorder_bonds, self.nwg_atoms);
        }
        self.gpu.queue.submit([enc.finish()]);
        self.steps_since_reorder = 0;
    }

    /// Atom id of every storage slot.
    fn read_ids(&self) -> Vec<u32> {
        let b = self.read_bytes(&self.id_buf, self.params.n as u64 * 4);
        bytemuck::cast_slice::<u8, u32>(&b).to_vec()
    }

    fn by_id<T: Copy + Default>(&self, by_slot: &[T]) -> Vec<T> {
        let ids = self.read_ids();
        let mut out = vec![T::default(); by_slot.len()];
        for (s, &a) in ids.iter().enumerate() {
            out[a as usize] = by_slot[s];
        }
        out
    }

    /// Block until all submitted work is done.
    pub fn sync(&self) {
        let _ = self.gpu.device.poll(wgpu::PollType::wait_indefinitely());
    }

    fn read_bytes(&self, src: &wgpu::Buffer, size: u64) -> Vec<u8> {
        self.read_bytes_at(src, 0, size)
    }

    fn read_bytes_at(&self, src: &wgpu::Buffer, offset: u64, size: u64) -> Vec<u8> {
        let dev = &self.gpu.device;
        let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("readback") });
        enc.copy_buffer_to_buffer(src, offset, &self.staging, 0, size);
        self.gpu.queue.submit([enc.finish()]);
        let slice = self.staging.slice(0..size);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("map failed"));
        let _ = dev.poll(wgpu::PollType::wait_indefinitely());
        let out = slice.get_mapped_range().expect("mapped range").to_vec();
        self.staging.unmap();
        out
    }

    fn read_ledger_raw(&self) -> [i64; NQ] {
        let lb = self.read_bytes(&self.ledger_buf, (NQ * 8) as u64);
        let words: &[u32] = bytemuck::cast_slice(&lb);
        let mut q = [0i64; NQ];
        for (k, v) in q.iter_mut().enumerate() {
            *v = ((words[2 * k + 1] as u64) << 32 | words[2 * k] as u64) as i64;
        }
        q
    }

    pub fn read_ledger(&self) -> Result<Ledger> {
        let raw = self.read_ledger_raw();
        let cb = self.read_bytes(&self.ctrl_buf, 16);
        // §10.6 / ADR-0024 R7: no int64 slot (the light line included) may reach 2^62 between re-bases
        if let Some(k) = ledger_overflow(&raw) {
            bail!("ledger slot {k} reached 2^62 before re-basing (rebase_every too large)");
        }
        let mut q = [0i128; NQ];
        for k in 0..NQ {
            q[k] = self.ledger_base[k] + raw[k] as i128;
        }
        let c: &[u32] = bytemuck::cast_slice(&cb);
        let step = (c[1] as u64) << 32 | c[0] as u64;
        if step != self.step {
            bail!("GPU step counter {step} != host {}", self.step);
        }
        Ok(Ledger { step, q })
    }

    /// ADR-0024: the ledger slot of the light line (the slot after the bath classes), None with light off.
    pub fn light_slot(&self) -> Option<usize> {
        if self.light.on {
            Some(self.params.light_slot as usize)
        } else {
            None
        }
    }

    /// The GPU's int64 ledger slots since the last re-base (for the R7 overflow check in tests).
    pub fn ledger_raw(&self) -> [i64; NQ] {
        self.read_ledger_raw()
    }

    /// Cumulative reaction event counters.
    pub fn read_events(&self) -> Events {
        let b = self.read_bytes(&self.rxn_buf, (self.rxn_words * 4) as u64);
        let w: &[u32] = bytemuck::cast_slice(&b);
        let ctr = |i: usize| (w[RX_EV + 2 * i + 1] as u64) << 32 | w[RX_EV + 2 * i] as u64;
        let p = &self.params;
        let mut totals = [0u64; N_TOTALS];
        for (i, t) in totals.iter_mut().enumerate() {
            *t = ctr(i);
        }
        let range = |a: u32, b: u32| (a as usize..b as usize).map(ctr).collect::<Vec<u64>>();
        let k = p.k;
        Events {
            k: k as usize,
            nbins: p.nbins as usize,
            totals,
            form: range(p.ev_form, p.ev_break),
            brk: range(p.ev_break, p.ev_swap),
            swap: range(p.ev_swap, p.ev_swap + k * k * k * p.nbins * p.nbins),
        }
    }

    /// Cumulative exp-010b event histogram (None if it is off).
    pub fn read_hist(&self) -> Option<RxnHist> {
        let h = self.hist?;
        let b = self.read_bytes_at(&self.rxn_buf, h.base_word as u64 * 4, h.words() as u64 * 4);
        let w: &[u32] = bytemuck::cast_slice(&b);
        let ctr = |i: usize| (w[2 * i + 1] as u64) << 32 | w[2 * i] as u64;
        let nc = h.n_cnt();
        Some(RxnHist {
            cnt: (0..nc).map(ctr).collect(),
            du: (nc..2 * nc).map(|i| ctr(i) as i64).collect(),
            pair: (2 * nc..h.n_counters()).map(ctr).collect(),
        })
    }

    /// Cumulative §6.7 excitation event counters (None with the law off).
    pub fn read_xevents(&self) -> Option<XEvents> {
        if !self.xlaw.on {
            return None;
        }
        let p = &self.params;
        let (k, nb) = (p.k as usize, p.nbins as usize);
        let nx = n_xcounters(k, nb);
        let b = self.read_bytes_at(&self.rxn_buf, p.xev as u64 * 4, nx as u64 * 8);
        let w: &[u32] = bytemuck::cast_slice(&b);
        let ctr = |i: usize| (w[2 * i + 1] as u64) << 32 | w[2 * i] as u64;
        let mut totals = [0u64; N_XTOTALS];
        for (i, t) in totals.iter_mut().enumerate() {
            *t = ctr(i);
        }
        let f0 = N_XTOTALS;
        let fo = f0 + 2 * k;
        let bo = fo + k * k * nb;
        Some(XEvents {
            k,
            nbins: nb,
            totals,
            flip: (f0..fo).map(ctr).collect(),
            form: (fo..bo).map(ctr).collect(),
            brk: (bo..bo + k * k * nb).map(ctr).collect(),
        })
    }

    /// Cumulative excitation histogram (None unless both the law and the histogram are on).
    pub fn read_xhist(&self) -> Option<XHist> {
        let h = self.hist?;
        if !self.xlaw.on {
            return None;
        }
        let nc = (4 * h.nv * h.nd) as usize;
        let ntot = n_xhist_counters(h.nv as usize, h.nd as usize, self.params.k as usize);
        let b = self.read_bytes_at(&self.rxn_buf, self.params.xh_base as u64 * 4, (ntot * 8) as u64);
        let w: &[u32] = bytemuck::cast_slice(&b);
        let ctr = |i: usize| (w[2 * i + 1] as u64) << 32 | w[2 * i] as u64;
        Some(XHist {
            cnt: (0..nc).map(ctr).collect(),
            es: (nc..2 * nc).map(|i| ctr(i) as i64).collect(),
            du: (2 * nc..3 * nc).map(|i| ctr(i) as i64).collect(),
            pair: (3 * nc..ntot).map(ctr).collect(),
        })
    }

    /// §2.5 excited state e by atom id (all 0 with the law off).
    pub fn read_excited(&self) -> Vec<u8> {
        let n = self.params.n as usize;
        if !self.xlaw.on {
            return vec![0; n];
        }
        let b = self.read_bytes(&self.xs_buf, n as u64 * 4);
        bytemuck::cast_slice::<u8, u32>(&b).iter().map(|&x| x as u8).collect()
    }

    /// Excited atoms per type (observation only).
    pub fn excited_by_type(&self, types: &[u32]) -> Vec<u64> {
        let mut out = vec![0u64; self.params.k as usize];
        for (i, &x) in self.read_excited().iter().enumerate() {
            if x != 0 {
                out[types[i] as usize] += 1;
            }
        }
        out
    }

    /// Current bond table indexed by atom id (partner ids ascending, -1 padded).
    pub fn read_bonds(&self) -> Vec<[i32; 4]> {
        let b = self.read_bytes(&self.bonds_buf, self.params.n as u64 * 16);
        self.by_id(bytemuck::cast_slice::<u8, [i32; 4]>(&b))
    }

    /// Bond partner slots by slot (consistency checks).
    pub fn read_bslots(&self) -> (Vec<u32>, Vec<[i32; 4]>, Vec<[i32; 4]>) {
        let n = self.params.n as u64;
        let ids = self.read_ids();
        let b = self.read_bytes(&self.bonds_buf, n * 16);
        let s = self.read_bytes(&self.bslot_buf, n * 16);
        (ids, bytemuck::cast_slice(&b).to_vec(), bytemuck::cast_slice(&s).to_vec())
    }

    /// §2.2 atom conservation (the oracle's atoms_ok): the slot→id map is a permutation
    /// of 0..N, and every atom keeps its type. Returns a reason on failure.
    pub fn check_atoms(&self, initial_types: &[u32]) -> std::result::Result<(), String> {
        let n = self.params.n as usize;
        let ids = self.read_ids();
        let mut seen = vec![false; n];
        for &a in &ids {
            let a = a as usize;
            if a >= n || seen[a] {
                return Err(format!("slot map is not a permutation (id {a})"));
            }
            seen[a] = true;
        }
        let tb = self.read_bytes(&self.types_buf, n as u64 * 4);
        let types = self.by_id(bytemuck::cast_slice::<u8, u32>(&tb));
        if types.len() != initial_types.len() {
            return Err("atom count changed".into());
        }
        if let Some(i) = (0..n).find(|&i| types[i] != initial_types[i]) {
            return Err(format!("atom {i} changed type {} -> {}", initial_types[i], types[i]));
        }
        Ok(())
    }

    /// Current positions, indexed by atom id.
    pub fn read_positions(&self) -> Vec<[f32; 2]> {
        let b = self.read_bytes(&self.pos[self.parity], self.params.n as u64 * 8);
        self.by_id(bytemuck::cast_slice::<u8, [f32; 2]>(&b))
    }

    /// Forces and per-atom half energies at the current positions, indexed by atom id.
    pub fn read_forces(&self) -> (Vec<[f32; 2]>, Vec<f32>) {
        let fb = self.read_bytes(&self.f[self.parity], self.params.n as u64 * 8);
        let eb = self.read_bytes(&self.e[self.parity], self.params.n as u64 * 4);
        (self.by_id(bytemuck::cast_slice::<u8, [f32; 2]>(&fb)), self.by_id(bytemuck::cast_slice::<u8, f32>(&eb)))
    }

    fn run_test_kernel(&self, pipe: &wgpu::ComputePipeline, n: u32, input: &[u32], out_words: usize) -> Vec<u32> {
        let mut p = self.params;
        p.n = n;
        self.gpu.queue.write_buffer(&self.params_buf, 0, bytemuck::bytes_of(&p));
        self.gpu.queue.write_buffer(&self.test_io, 0, bytemuck::cast_slice(input));
        let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("test") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("test"), timestamp_writes: None });
            pass.set_bind_group(0, &self.bg[0], &[]);
            self.dispatch(&mut pass, pipe, n.div_ceil(self.wg));
        }
        self.gpu.queue.submit([enc.finish()]);
        let b = self.read_bytes(&self.test_io, ((input.len() + out_words) * 4) as u64);
        self.gpu.queue.write_buffer(&self.params_buf, 0, bytemuck::bytes_of(&self.params));
        bytemuck::cast_slice::<u8, u32>(&b)[input.len()..].to_vec()
    }

    /// Per-kernel timing: `reps` back-to-back dispatches of one kernel per submit.
    /// Diagnostic only — repeated binning/scatter corrupt the cell list, so the
    /// simulation must be discarded afterwards.
    pub fn profile(&mut self, reps: u32) -> Vec<(&'static str, f64)> {
        let p = &self.pipes;
        let stages: [(&'static str, &wgpu::ComputePipeline, u32); 9] = [
            ("forces", &p.forces, self.nwg_atoms),
            ("sort", &p.sort, self.nblocks),
            ("scan_blocks", &p.scan_blocks, self.nblocks),
            ("scan_top", &p.scan_top, 1),
            ("scan_add", &p.scan_add, self.nblocks),
            ("reduce", &p.reduce, self.params.fin_n),
            ("finish", &p.finish_step, 1),
            ("move", &p.mv, self.nwg_atoms),
            ("scatter", &p.scatter, self.nwg_atoms),
        ];
        let mut out = vec![];
        self.sync();
        if self.reactions {
            // cumulative prefixes of the sweep (mark, +prep, +colours), each followed by
            // k_finish_frozen; per-stage times are the differences
            let names = ["rxn_mark", "rxn_mark+prep", "rxn_sweep(all)"];
            let mut prev = 0.0;
            for (stage, name) in names.iter().enumerate() {
                let t = std::time::Instant::now();
                let mut enc =
                    self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("prof") });
                {
                    let mut pass = enc
                        .begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("prof"), timestamp_writes: None });
                    pass.set_bind_group(0, &self.bg[self.parity ^ 1], &[]);
                    for _ in 0..reps {
                        self.dispatch(&mut pass, &self.pipes.rxn_mark, self.nwg_atoms);
                        if stage >= 1 {
                            self.dispatch(&mut pass, &self.pipes.rxn_prep, self.params.gcap.div_ceil(self.wg));
                        }
                        if stage >= 2 {
                            for (pipe, &nwg) in self.pipes.react.iter().zip(&self.react_nwg) {
                                self.dispatch(&mut pass, pipe, nwg);
                            }
                        }
                        self.dispatch(&mut pass, &self.pipes.finish_frozen, 1);
                    }
                }
                self.gpu.queue.submit([enc.finish()]);
                self.sync();
                let us = t.elapsed().as_secs_f64() * 1e6 / reps as f64;
                out.push((*name, us - prev));
                prev = us;
            }
        }
        for (name, pipe, nwg) in stages {
            let t = std::time::Instant::now();
            let mut enc = self.gpu.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("prof") });
            {
                let mut pass =
                    enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("prof"), timestamp_writes: None });
                pass.set_bind_group(0, &self.bg[self.parity], &[]);
                for _ in 0..reps {
                    self.dispatch(&mut pass, pipe, nwg);
                }
            }
            self.gpu.queue.submit([enc.finish()]);
            self.sync();
            out.push((name, t.elapsed().as_secs_f64() * 1e6 / reps as f64));
        }
        out
    }

    /// GPU Philox: for each (key, counter) returns (4 words, u24(w0), u24(w2), normal0, normal1).
    pub fn gpu_philox(&self, items: &[([u32; 2], [u32; 4])]) -> Vec<([u32; 4], [f32; 2], [f32; 2])> {
        assert!(items.len() * 14 <= TEST_IO_WORDS);
        let input: Vec<u32> = items.iter().flat_map(|(k, c)| [k[0], k[1], c[0], c[1], c[2], c[3]]).collect();
        let out = self.run_test_kernel(&self.pipes.test_philox, items.len() as u32, &input, items.len() * 8);
        out.chunks_exact(8)
            .map(|w| {
                (
                    [w[0], w[1], w[2], w[3]],
                    [f32::from_bits(w[4]), f32::from_bits(w[5])],
                    [f32::from_bits(w[6]), f32::from_bits(w[7])],
                )
            })
            .collect()
    }

    /// GPU §6.3 barriers (ADR-0023, v0.4-draft) with this simulation's G0, G0s, ΔG table, arm and κ0,
    /// through the kernels' own `pair_barrier` / `swap_barrier`. Each item is a `BarrierQuery`.
    pub fn gpu_barriers(&self, items: &[BarrierQuery]) -> Vec<f32> {
        assert!(items.len() * 6 <= TEST_IO_WORDS);
        let input: Vec<u32> = items
            .iter()
            .flat_map(|q| match *q {
                BarrierQuery::Pair { lam, ti, tj } => [0, lam.to_bits(), 0, ti, tj],
                BarrierQuery::Swap { lab, lbc, ta, tb, tc } => [1 | (tc << 8), lab.to_bits(), lbc.to_bits(), ta, tb],
            })
            .collect();
        let out = self.run_test_kernel(&self.pipes.test_barrier, items.len() as u32, &input, items.len());
        out.iter().map(|w| f32::from_bits(*w)).collect()
    }

    /// GPU fixed-point conversion: (int64 value, bad flag) per input.
    pub fn gpu_fix(&self, xs: &[f32]) -> Vec<(i64, bool)> {
        assert!(xs.len() * 4 <= TEST_IO_WORDS);
        let input: Vec<u32> = xs.iter().map(|x| x.to_bits()).collect();
        let out = self.run_test_kernel(&self.pipes.test_fix, xs.len() as u32, &input, xs.len() * 3);
        out.chunks_exact(3).map(|w| ((((w[1] as u64) << 32) | w[0] as u64) as i64, w[2] != 0)).collect()
    }
}
