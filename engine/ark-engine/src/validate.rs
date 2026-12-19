//! Validation against the oracle (used by `ark-engine validate` and the tests).

use crate::observe::min_image;
use crate::philox::{fix, normals2_f32, philox4x32_10, u24};
use crate::sim::{GpuSim, Q_U};
use crate::state::State;
use anyhow::{bail, Result};
use serde::Deserialize;
use std::fs;

#[derive(Deserialize)]
struct Kat {
    key: [u32; 2],
    ctr: [u32; 3],
    words: [u32; 4],
}

#[derive(Deserialize)]
struct NormalVec {
    key: [u32; 2],
    ctr: [u32; 3],
    z: [f64; 2],
}

#[derive(Deserialize)]
struct PhiloxFile {
    kat: Vec<Kat>,
    normals: Vec<NormalVec>,
}

#[derive(Debug)]
pub struct PhiloxReport {
    pub n_words: usize,
    pub word_mismatches: usize,
    pub u24_mismatches: usize,
    pub n_normals: usize,
    /// max |z_gpu − z_oracle(f64)|
    pub normal_max_abs_err: f64,
    /// max |z_gpu − z_cpu(f32, same formula)|
    pub normal_max_abs_err_f32: f64,
}

/// Validation 1: GPU Philox words are bit-identical to the oracle's; normals agree to f32 precision.
pub fn philox(sim: &GpuSim, st: &State) -> Result<PhiloxReport> {
    let pf: PhiloxFile = serde_json::from_str(&fs::read_to_string(st.dir.join("philox.json"))?)?;
    let mut items: Vec<([u32; 2], [u32; 4])> =
        pf.kat.iter().map(|k| (k.key, [k.ctr[0], k.ctr[1], k.ctr[2], 0])).collect();
    // Random123 known-answer vectors (full 4-word counters).
    let r123 = [
        ([0u32, 0], [0u32, 0, 0, 0], [0x6627E8D5u32, 0xE169C58D, 0xBC57AC4C, 0x9B00DBD8]),
        ([0xFFFF_FFFF, 0xFFFF_FFFF], [0xFFFF_FFFF; 4], [0x408F276D, 0x41C83B0E, 0xA20BC7C6, 0x6D5451FD]),
        (
            [0xA4093822, 0x299F31D0],
            [0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344],
            [0xD16CFE09, 0x94FDCCEB, 0x5001E420, 0x24126EA1],
        ),
    ];
    for (k, c, _) in r123.iter() {
        items.push((*k, *c));
    }
    let nk = pf.kat.len();
    for nv in &pf.normals {
        items.push((nv.key, [nv.ctr[0], nv.ctr[1], nv.ctr[2], 0]));
    }
    let out = sim.gpu_philox(&items);
    let mut word_mm = 0;
    let mut u24_mm = 0;
    for (idx, (w, u, _)) in out.iter().enumerate() {
        let want = if idx < nk {
            pf.kat[idx].words
        } else if idx < nk + r123.len() {
            r123[idx - nk].2
        } else {
            philox4x32_10(items[idx].1, items[idx].0)
        };
        word_mm += w.iter().zip(want.iter()).filter(|(a, b)| a != b).count();
        if u[0].to_bits() != u24(want[0]).to_bits() || u[1].to_bits() != u24(want[2]).to_bits() {
            u24_mm += 1;
        }
    }
    let mut e64: f64 = 0.0;
    let mut e32: f64 = 0.0;
    for (m, nv) in pf.normals.iter().enumerate() {
        let (_, _, z) = out[nk + r123.len() + m];
        let c = normals2_f32(nv.key, nv.ctr[0], nv.ctr[1], nv.ctr[2]);
        for d in 0..2 {
            e64 = e64.max((z[d] as f64 - nv.z[d]).abs());
        }
        e32 = e32.max((z[0] - c.0).abs() as f64).max((z[1] - c.1).abs() as f64);
    }
    Ok(PhiloxReport {
        n_words: out.len() * 4,
        word_mismatches: word_mm,
        u24_mismatches: u24_mm,
        n_normals: pf.normals.len() * 2,
        normal_max_abs_err: e64,
        normal_max_abs_err_f32: e32,
    })
}

#[derive(Debug)]
pub struct ForceReport {
    pub n: usize,
    /// sqrt(Σ|ΔF|²) / sqrt(Σ|F|²)
    pub force_rel_rms: f64,
    /// max_i |ΔF_i| / max(|F_i|, median |F|)
    pub force_rel_max: f64,
    pub force_abs_max: f64,
    pub e_atom_abs_max: f64,
    pub u_oracle: f64,
    pub u_gpu_fixed: f64,
    pub u_rel_err: f64,
}

/// Validation 2: single-state forces and energies vs the oracle (f64).
pub fn forces(sim: &GpuSim, st: &State) -> Result<ForceReport> {
    if !st.meta.has_forces {
        bail!("export has no oracle forces");
    }
    let (fo, eo) = st.oracle_forces()?;
    let (fg, eg) = sim.read_forces();
    let mut num = 0.0;
    let mut den = 0.0;
    let mut fabs = 0.0f64;
    let mut eabs = 0.0f64;
    let mut mags: Vec<f64> = fo.iter().map(|f| f[0].hypot(f[1])).collect();
    mags.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = mags[mags.len() / 2].max(1e-12);
    let mut rmax = 0.0f64;
    for i in 0..st.meta.n {
        let dx = fg[i][0] as f64 - fo[i][0];
        let dy = fg[i][1] as f64 - fo[i][1];
        let d = dx.hypot(dy);
        let m = fo[i][0].hypot(fo[i][1]);
        num += d * d;
        den += m * m;
        fabs = fabs.max(d);
        rmax = rmax.max(d / m.max(med));
        eabs = eabs.max((eg[i] as f64 - eo[i]).abs());
    }
    let ledger = sim.read_ledger()?;
    let ug = crate::sim::unfix128(ledger.q[Q_U]);
    let uo = st.meta.u_total.unwrap_or(eo.iter().sum());
    // the fixed-point U must equal the sum of the per-atom f32 energies, truncated per atom
    let ufix: i64 = eg.iter().map(|e| fix(*e).unwrap_or(0)).sum();
    if ufix as i128 != ledger.q[Q_U] {
        bail!("fixed-point U {} != Σ fix(E_i) {}", ledger.q[Q_U], ufix);
    }
    Ok(ForceReport {
        n: st.meta.n,
        force_rel_rms: (num / den).sqrt(),
        force_rel_max: rmax,
        force_abs_max: fabs,
        e_atom_abs_max: eabs,
        u_oracle: uo,
        u_gpu_fixed: ug,
        u_rel_err: (ug - uo).abs() / uo.abs().max(1.0),
    })
}

#[derive(Debug)]
pub struct TrajReport {
    pub steps: u64,
    pub max_abs_dx: f64,
    pub rms_dx: f64,
    pub u_oracle: f64,
    pub u_gpu: f64,
    /// (oracle, gpu) heat per bath class, integrator residual R, entropy production S
    pub q_classes: Vec<(f64, f64)>,
    pub r: (f64, f64),
    pub s: (f64, f64),
}

/// Short-trajectory comparison: GPU (f32, u24 normals) vs oracle (f64, u53 normals) from the
/// same state and the same Philox counters. Differences grow from ~1e-6 at step 1 (chaos).
pub fn trajectory(sim: &mut GpuSim, st: &State) -> Result<Vec<TrajReport>> {
    let mut out = vec![];
    let l = st.meta.l;
    let s0 = st.meta.step;
    for rec in &st.meta.traj {
        let n = rec["steps"].as_u64().unwrap();
        let target = s0 + n;
        if target < sim.step {
            bail!("trajectory records must be visited in increasing order");
        }
        sim.advance(target - sim.step);
        let pg = sim.read_positions();
        let po = st.oracle_traj(n)?;
        let mut mx = 0.0f64;
        let mut ss = 0.0;
        for i in 0..st.meta.n {
            let dx = min_image(pg[i][0] as f64 - po[i][0], l);
            let dy = min_image(pg[i][1] as f64 - po[i][1], l);
            let d = dx.hypot(dy);
            mx = mx.max(d);
            ss += d * d;
        }
        let led = sim.read_ledger()?;
        out.push(TrajReport {
            steps: n,
            max_abs_dx: mx,
            rms_dx: (ss / st.meta.n as f64).sqrt(),
            u_oracle: rec["U"].as_f64().unwrap_or(f64::NAN),
            u_gpu: led.u(),
            q_classes: (0..st.meta.class_t.len())
                .map(|c| (rec["Q"][c].as_f64().unwrap_or(f64::NAN), led.q_class(c)))
                .collect(),
            r: (rec["R"].as_f64().unwrap_or(f64::NAN), led.r()),
            s: (rec["S"].as_f64().unwrap_or(f64::NAN), led.s()),
        });
    }
    Ok(out)
}
