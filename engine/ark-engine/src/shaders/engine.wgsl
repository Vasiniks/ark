// ARK engine (phase 2: motion + reactions). Spec v0.2.2; laws ADR-0022 (§6.7), ADR-0023 (§3.7 / §6.3 kinetic locks; arm F = ADR-0025) and ADR-0024 (§6.7 light) behind flags; all on = spec v0.6.
//
// One step (see sim.rs for the dispatch order):
//   k_move        §5 Leimkuhler–Matthews move, §7.1 T(x_old), bin into cells (integer atomics)
//   k_scan_*      exclusive prefix sum of the cell counts (cell_start)
//   k_scatter     atom -> slot in its cell (integer atomics; leaves cell_cnt = 0)
//   k_sort        per cell: sort atom ids ascending (deterministic order, §10.5),
//                 then write the cell-sorted (x, y, type, id) array
//   k_forces      §4 per-atom gather (3x3 stencil in order, ascending id within cell,
//                 then bond partners in row order, exactly the oracle's order),
//                 §8.1 Sekimoto heat + integrator residual + entropy, per-atom values
//                 converted to int64 fixed point (quantum 2^-32 kT, §10.4) and reduced
//                 per workgroup (integer adds: exact, order-independent)
//   k_react       §6 reaction sweep at x' by spatial colouring (§10.3): one dispatch per
//                 colour class in a fixed sequence, one thread per reaction cell, which
//                 applies its cell's proposals sequentially in §6.2 order
//   k_x_*         §6.7 excitation channel (ADR-0022, spec v0.3-draft; only with the law on and
//                 p_x > 0): k_x_mark (XPROPOSE coin), k_x_prep (static part of each attempt),
//                 k_xreact (same spatial colouring as k_react; flips and coupled Form/Break)
//   k_finish_*    sum of the workgroup partials into the running ledger, fold in the
//                 reaction heat; step += 1
//
// No floating-point atomics anywhere (§10.5). Integer atomics: u32 counters for cell
// binning, whose results are made order-independent by k_sort; and integer adds into
// the reaction accumulators and event counters (rxn), whose final values do not depend
// on the order of the adds (integer addition mod 2^32 / 2^64 is commutative and
// associative) and which are never read back into the dynamics.
//
// Storage slots vs atom ids: per-atom arrays are indexed by storage slot s; id[s] is
// the atom id. k_reorder_* periodically permutes the slots into cell order (memory
// locality). Everything physical is keyed by atom id — the Philox counter, the
// neighbour order within a cell (ascending id) and the bond rows (partner ids,
// ascending) — so results are bit-identical for any slot permutation.
//
// Placeholders substituted by the host: WG (workgroup size); SG_ENABLE, SG_PARAM,
// SG_ARG and the reduce_and_store body select subgroup or workgroup reductions.
{{SG_ENABLE}}

const WG: u32 = {{WG}}u;
const NQ: u32 = 8u;           // ledger quantities
const MAX_CLASSES: u32 = 4u;  // slots 0..3: Q per bath class (§8.1)
const Q_R: u32 = 4u;          // integrator residual R (§8.1)
const Q_S: u32 = 5u;          // entropy production Σ_env (§8.4)
const Q_U: u32 = 6u;          // U = Σ_i E_i (instantaneous, assigned not added)
const Q_BAD: u32 = 7u;        // count of non-finite / out-of-range values (must stay 0)
const MAXK: u32 = 8u;
const OFF_EPS: u32 = 0u;      // tables layout (f32): eps[8][8], B[8][8], vents[16][4], vent_class[16];
                              // more than 16 vents, and the vent grid, come after word 800 (P.v_base, P.vc_base, P.vg_base)
const OFF_B: u32 = 64u;
const OFF_LAM: u32 = 208u;    // lam[c][a][b] (§3.4), 8x8x8
const OFF_VAL: u32 = 720u;    // valence[8]
const OFF_ESTAR: u32 = 728u;  // §3.6 E*_t[8] (ADR-0022; zeros with the law off)
const OFF_DG: u32 = 736u;     // §3.7 lock table ΔG[8][8] (ADR-0023; zeros with the law off)
// rxn buffer (atomic u32 words): reaction ledger accumulators (folded into the ledger and
// cleared by k_finish_*), error count, then cumulative 64-bit event counters.
const RX_Q: u32 = 0u;         // Q per class, (lo, hi) × 4
const RX_S: u32 = 8u;         // entropy production
const RX_DU: u32 = 10u;       // ΔU of this step's reactions
const RX_ERR: u32 = 12u;      // capacity overflows (must stay 0), folded into Q_BAD
const RX_EV: u32 = 16u;       // counters: totals[8], form[K][K][nb], break[K][K][nb], swap[K][K][K][nb][nb]
const T_ATTEMPTS: u32 = 0u;
const T_FORM: u32 = 1u;
const T_BREAK: u32 = 2u;
const T_SWAP: u32 = 3u;
const T_PAIR_PROP: u32 = 4u;
const T_SWAP_PROP: u32 = 5u;
const T_INVALID: u32 = 6u;
const T_REJECT: u32 = 7u;
const NB_MAX: u32 = 48u;      // |N_b| capacity (overflow -> RX_ERR)
const NONE: u32 = 0xffffffffu;

// Colour class of a k_react pipeline (set per pipeline by the host).
override COLOUR: u32 = 0u;

struct Params {
    n: u32,
    nc: u32,
    ncell: u32,
    nvents: u32,
    key0: u32,          // Philox key for (run_seed, MOVE) (§10.1)
    key1: u32,
    integrator: u32,    // 1 = Leimkuhler–Matthews (spec), 0 = Euler–Maruyama (comparison only)
    nblocks: u32,       // ceil(ncell / WG)
    box_l: f32,
    half_l: f32,
    cell_size: f32,
    dt: f32,
    mu: f32,
    t0: f32,
    a_rep: f32,
    rc: f32,
    sigma: f32,
    ks: f32,
    r0: f32,
    hot_thr: f32,
    k: u32,
    nwg_atoms: u32,     // number of workgroups of the per-atom kernels (= number of partials)
    fin_off: u32,       // k_finish reads fin_n partials (×NQ) starting at partials[fin_off]
    fin_n: u32,
    nclass: u32,        // bath classes in use (≤ MAX_CLASSES); unused Q slots are skipped
    h_base: u32,        // exp-010b event histogram (observation only): first rxn word,
    h_nd: u32,          // distance bins (0 = off), vents (≥ 1); bin width h_w (σ)
    h_nv: u32,
    // ---- reactions (§6, §10.3)
    nc_r: u32,          // reaction cells per axis (side ≥ 2 r_react)
    ncol: u32,          // colours per axis (1, 2 or 3); colour classes = ncol²
    nbins: u32,         // distance bins of width 0.1σ below r_react
    ev_form: u32,       // counter index of form[0][0][0] (counters are 64-bit, at RX_EV + 2·index)
    ev_break: u32,
    ev_swap: u32,
    prop_hi: u32,       // p_att as a 53-bit integer threshold: u53 < p_att <=> (w0>>5, w1>>6) < (hi, lo)
    prop_lo: u32,
    side_r: f32,
    r_react: f32,
    r_cat: f32,
    g0: f32,
    g0s: f32,
    h_w: f32,
    rl_base: u32,       // rxn word of the proposer count; per-cell counts follow (nc_r² words)
    rl_list: u32,       // per-cell lists of record indices (rcap each)
    rl_glist: u32,      // global proposer list (gcap)
    rl_rec: u32,        // records start (in rrec, RS words each)
    rcap: u32,
    gcap: u32,
    t_light: f32,       // §6.7 light (ADR-0024, spec v0.6): Flip T_L, 0 = off (Flip at T(x_b)); was padding
    light_slot: u32,    // ledger slot of the light line (= bath classes; < MAX_CLASSES); was padding
    ko0: u32,           // Philox keys (§10.1) for ORDER, PROPOSE, KIND, PICK1, PICK2, ACCEPT
    ko1: u32,
    kp0: u32,
    kp1: u32,
    kk0: u32,
    kk1: u32,
    k10: u32,
    k11: u32,
    k20: u32,
    k21: u32,
    ka0: u32,
    ka1: u32,
    // ---- §6.7 excitation channel (ADR-0022, spec v0.3-draft); all 0 with the law off
    x_on: u32,          // law on: U is U_total = U + Σ e·E* (§4.4)
    xprop_hi: u32,      // p_x as a 53-bit integer threshold (as prop_hi / prop_lo)
    xprop_lo: u32,
    gx: f32,            // §9 G_x
    xl_base: u32,       // rxn words: proposer count + per-cell counts (as rl_base)
    xl_list: u32,
    xl_glist: u32,
    xev: u32,           // 64-bit counters: totals[9], xflip[K][2], xform[K][K][nb], xbreak[K][K][nb]
    xh_base: u32,       // excitation histogram (with h_nd > 0): cnt, es, du [4][h_nv][h_nd], xpair [2][K·K][h_nd]
    // ---- §6.3 kinetic lock (ADR-0023, spec v0.4-draft); formerly padding, 0 with the law off
    lock_on: u32,       // law on (informational: ΔG is read from tables, zeros with the law off)
    lock_armf: u32,     // arm F: each Λ term capped at κ0; 0 = arm A / law off
    kappa0: f32,        // §3.4 κ0 (the arm-F cap; 0 unless arm F)
    kxo0: u32,          // Philox keys for XORDER, XPROPOSE, XKIND, XPICK, XACCEPT (§10.1, 11..15)
    kxo1: u32,
    kxp0: u32,
    kxp1: u32,
    kxk0: u32,
    kxk1: u32,
    kxq0: u32,
    kxq1: u32,
    kxa0: u32,
    kxa1: u32,
    // ---- §7.1 vents: where they are in tables, and the lookup grid (vg_n = 0: loop over all vents)
    v_base: u32,        // rows (cx, cy, R, T_v)
    vc_base: u32,       // bath class per vent
    vg_n: u32,          // grid cells per axis
    vg_cap: u32,        // entries per grid cell: vent indices in ascending order, then -1
    vg_base: u32,
    vg_pad: u32,
}

// Is ledger slot q in use? (uniform: depends only on P)
fn slot_used(q: u32) -> bool {
    return q < P.nclass || q >= MAX_CLASSES;
}

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read_write> pos_cur: array<vec2<f32>>;
@group(0) @binding(2) var<storage, read_write> pos_new: array<vec2<f32>>;
@group(0) @binding(3) var<storage, read_write> f_cur: array<vec2<f32>>;
@group(0) @binding(4) var<storage, read_write> f_new: array<vec2<f32>>;
@group(0) @binding(5) var<storage, read_write> e_cur: array<f32>;
@group(0) @binding(6) var<storage, read_write> e_new: array<f32>;
@group(0) @binding(7) var<storage, read_write> types: array<u32>;
@group(0) @binding(8) var<storage, read_write> bonds: array<vec4<i32>>;     // partner ids, ascending, -1 padded
@group(0) @binding(9) var<storage, read_write> tables: array<f32>;
@group(0) @binding(10) var<storage, read_write> cell_of: array<u32>;
@group(0) @binding(11) var<storage, read_write> cell_cnt: array<atomic<u32>>;
@group(0) @binding(12) var<storage, read_write> cell_start: array<u32>;
@group(0) @binding(13) var<storage, read_write> block_sum: array<u32>;
@group(0) @binding(14) var<storage, read_write> cell_atoms: array<u32>;
@group(0) @binding(15) var<storage, read_write> sorted: array<vec4<f32>>;
@group(0) @binding(16) var<storage, read_write> aux: array<vec2<f32>>;      // (T(x_old), bitcast class)
@group(0) @binding(17) var<storage, read_write> partials: array<vec2<u32>>;
@group(0) @binding(18) var<storage, read_write> ledger: array<vec2<u32>>;
@group(0) @binding(19) var<storage, read_write> ctrl: array<u32>;          // [0] step lo, [1] step hi
@group(0) @binding(20) var<storage, read_write> test_io: array<u32>;
@group(0) @binding(21) var<storage, read_write> id: array<u32>;              // atom id of slot
@group(0) @binding(22) var<storage, read_write> bslot: array<vec4<i32>>;     // bond partner slots (row order of bonds)
@group(0) @binding(23) var<storage, read_write> tmp_bonds: array<vec4<i32>>;
@group(0) @binding(24) var<storage, read_write> tmp_types: array<u32>;   // [0, n) types, [n, 2n) ids (reorder)
@group(0) @binding(25) var<storage, read_write> xs: array<u32>;          // §2.5 e per ATOM ID (ADR-0022)
@group(0) @binding(26) var<storage, read_write> slot_of: array<u32>;         // slot of atom id
@group(0) @binding(27) var<storage, read_write> rxn: array<atomic<u32>>;     // reaction accumulators, events, lists
@group(0) @binding(28) var<storage, read_write> rrec: array<u32>;            // proposal records (k_rxn_prep, k_x_prep)

var<workgroup> red: array<vec2<u32>, WG>;
var<workgroup> scan_sh: array<u32, WG>;

// ------------------------------------------------------------------ indexing
fn linear_wg(wid: vec3<u32>, nwg: vec3<u32>) -> u32 {
    return wid.x + wid.y * nwg.x;
}

// ------------------------------------------------------------------ §10.1 Philox4x32-10
fn mulhilo(a: u32, b: u32) -> vec2<u32> {   // (hi, lo) of the 64-bit product
    let a0 = a & 0xffffu;
    let a1 = a >> 16u;
    let b0 = b & 0xffffu;
    let b1 = b >> 16u;
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 16u) + (p01 & 0xffffu) + (p10 & 0xffffu);
    let hi = p11 + (p01 >> 16u) + (p10 >> 16u) + (mid >> 16u);
    return vec2<u32>(hi, a * b);
}

fn philox(ctr: vec4<u32>, key: vec2<u32>) -> vec4<u32> {
    var c = ctr;
    var k = key;
    for (var r = 0u; r < 10u; r++) {
        let p0 = mulhilo(0xD2511F53u, c.x);
        let p1 = mulhilo(0xCD9E8D57u, c.z);
        c = vec4<u32>(p1.x ^ c.y ^ k.x, p1.y, p0.x ^ c.w ^ k.y, p0.y);
        k = k + vec2<u32>(0x9E3779B9u, 0xBB67AE85u);
    }
    return c;
}

fn u24(w: u32) -> f32 {   // §10.1 float32 uniform in [0, 1)
    return f32(w >> 8u) * (1.0 / 16777216.0);
}

// Box–Muller on one counter: u1 from word 0, u2 from word 2 (the f32 analogue of the
// oracle's u53(w0, w1), u53(w2, w3); agrees with it to ~2^-24).
fn normals2(key: vec2<u32>, c0: u32, c1: u32, c2: u32) -> vec2<f32> {
    let w = philox(vec4<u32>(c0, c1, c2, 0u), key);
    let u1 = u24(w.x);
    let u2 = u24(w.z);
    let rad = sqrt(-2.0 * log(1.0 - u1));
    let th = 6.283185307179586 * u2;
    return vec2<f32>(rad * cos(th), rad * sin(th));
}

// ------------------------------------------------------------------ int64 fixed point (§10.4)
// A value v is stored as the two's-complement int64 trunc(v * 2^32) in (lo, hi) u32 words.
fn fix(x: f32) -> vec2<u32> {
    let b = bitcast<u32>(x);
    let e = i32((b >> 23u) & 0xffu);
    if (e == 0 || e == 255) {
        return vec2<u32>(0u, 0u);       // zero/subnormal -> 0; inf/nan flagged by fix_bad
    }
    let m = (b & 0x7fffffu) | 0x800000u;
    let s = e - 118;                     // x * 2^32 = m * 2^s
    var lo = 0u;
    var hi = 0u;
    if (s <= -24) {
        return vec2<u32>(0u, 0u);
    } else if (s < 0) {
        lo = m >> u32(-s);
    } else if (s == 0) {
        lo = m;
    } else if (s < 32) {
        lo = m << u32(s);
        hi = m >> u32(32 - s);
    } else if (s <= 39) {
        hi = m << u32(s - 32);
    } else {
        return vec2<u32>(0u, 0u);       // |x| >= 2^31: flagged by fix_bad
    }
    if ((b >> 31u) != 0u) {
        lo = ~lo + 1u;
        hi = ~hi + select(0u, 1u, lo == 0u);
    }
    return vec2<u32>(lo, hi);
}

fn fix_bad(x: f32) -> u32 {
    let e = i32((bitcast<u32>(x) >> 23u) & 0xffu);
    return select(0u, 1u, e == 255 || e - 118 > 39);
}

fn add64(a: vec2<u32>, b: vec2<u32>) -> vec2<u32> {
    let lo = a.x + b.x;
    return vec2<u32>(lo, a.y + b.y + select(0u, 1u, lo < a.x));
}

fn neg64(a: vec2<u32>) -> vec2<u32> {
    let lo = ~a.x + 1u;
    return vec2<u32>(lo, ~a.y + select(0u, 1u, lo == 0u));
}

fn sub64(a: vec2<u32>, b: vec2<u32>) -> vec2<u32> {
    return add64(a, neg64(b));
}

// ------------------------------------------------------------------ §1.2 torus
fn minimg(d: f32) -> f32 {
    if (d > P.half_l) {
        return d - P.box_l;
    }
    if (d < -P.half_l) {
        return d + P.box_l;
    }
    return d;
}

fn wrap(x: f32) -> f32 {   // §5.1
    var y = x - P.box_l * floor(x / P.box_l);
    if (y >= P.box_l) {
        y = y - P.box_l;
    }
    if (y < 0.0) {
        y = 0.0;
    }
    return y;
}

fn cell_index(p: vec2<f32>) -> u32 {
    if (P.nc < 3u) {
        return 0u;
    }
    let cx = min(u32(p.x / P.cell_size), P.nc - 1u);
    let cy = min(u32(p.y / P.cell_size), P.nc - 1u);
    return cy * P.nc + cx;
}

// ------------------------------------------------------------------ §7.1 temperature
fn smoothstep_q(q: f32) -> f32 {
    if (q <= 0.8) {
        return 1.0;
    }
    if (q >= 1.2) {
        return 0.0;
    }
    let t = (q - 0.8) / 0.4;
    return 1.0 - (3.0 * t * t - 2.0 * t * t * t);
}

// Returns (T(x), bath class) — class as in oracle temperature.py (display only).
fn temp_class(p: vec2<f32>) -> vec2<f32> {
    var T = P.t0;
    var best = 0.0;
    var bestv = -1;
    // With the grid only the vents that reach this cell are visited, in the same order. The others add exactly 0
    // (s(q) = 0 beyond 1.2 R), so both ways give the same bits (test vent_grid_matches_loop).
    var count = P.nvents;
    var list = 0u;
    if (P.vg_n > 0u) {
        let g = vec2<u32>(clamp(floor((p / P.box_l - floor(p / P.box_l)) * f32(P.vg_n)), vec2<f32>(0.0), vec2<f32>(f32(P.vg_n - 1u))));
        list = P.vg_base + (g.y * P.vg_n + g.x) * P.vg_cap;
        count = P.vg_cap;
    }
    for (var n = 0u; n < count; n++) {
        var v = n;
        if (P.vg_n > 0u) {
            let id = tables[list + n];
            if (id < 0.0) {
                break;
            }
            v = u32(id);
        }
        let o = P.v_base + 4u * v;
        var dx = p.x - tables[o];
        var dy = p.y - tables[o + 1u];
        dx = dx - P.box_l * round(dx / P.box_l);
        dy = dy - P.box_l * round(dy / P.box_l);
        let q = sqrt(dx * dx + dy * dy) / tables[o + 2u];
        let c = (tables[o + 3u] - P.t0) * smoothstep_q(q);
        T = T + c;
        if (abs(c) > best) {
            best = abs(c);
            bestv = i32(v);
        }
    }
    var cls = 0.0;
    if (abs(T - P.t0) > P.hot_thr && bestv >= 0) {
        cls = tables[P.vc_base + u32(bestv)];
    }
    return vec2<f32>(T, cls);
}

// ------------------------------------------------------------------ §4 pair terms
fn u_nb(r: f32, eps: f32) -> vec2<f32> {   // (U, dU/dr), §4.1 v0.2.1
    if (r < P.sigma) {
        let t = 1.0 - r / P.sigma;
        return vec2<f32>(0.5 * P.a_rep * t * t - eps, -P.a_rep * t / P.sigma);
    }
    if (r < P.rc) {
        let w = P.rc - P.sigma;
        let q = (r - P.sigma) / w;
        let g = 1.0 - q * q;
        return vec2<f32>(-eps * g * g, -eps * 2.0 * g * (-2.0 * q) / w);
    }
    return vec2<f32>(0.0, 0.0);
}

fn u_b(r: f32, b: f32) -> vec2<f32> {      // §4.2
    let d = r - P.r0;
    return vec2<f32>(b + 0.5 * P.ks * d * d, P.ks * d);
}

fn is_bonded(row: vec4<i32>, j: u32) -> bool {
    let jj = i32(j);
    return row.x == jj || row.y == jj || row.z == jj || row.w == jj;
}

// Force and half-energy E_i = ½ Σ_j U_pair(i, j) on atom i (slot si) at position xi (all
// from pos_new), summed in the oracle's order (energy.py forces_energies).
fn force_energy(si: u32, i: u32, xi: vec2<f32>, ti: u32) -> vec3<f32> {
    let row = bonds[si];
    let srow = bslot[si];
    let rc2 = P.rc * P.rc;
    var fx = 0.0;
    var fy = 0.0;
    var e = 0.0;
    let ci = cell_of[si];
    let cx = ci % P.nc;
    let cy = ci / P.nc;
    var nvis = 1u;
    if (P.nc >= 3u) {
        nvis = 9u;
    }
    for (var v = 0u; v < nvis; v++) {
        var cc = 0u;
        if (P.nc >= 3u) {
            let ox = (v % 3u) + P.nc - 1u;   // offsets −1..1, kept non-negative
            let oy = (v / 3u) + P.nc - 1u;
            cc = ((cy + oy) % P.nc) * P.nc + (cx + ox) % P.nc;
        }
        let s = cell_start[cc];
        let t = cell_start[cc + 1u];
        for (var kk = s; kk < t; kk++) {
            let w = sorted[kk];
            let j = bitcast<u32>(w.w);
            if (j == i) {
                continue;
            }
            let dx = minimg(xi.x - w.x);
            let dy = minimg(xi.y - w.y);
            let r2 = dx * dx + dy * dy;
            if (r2 >= rc2) {
                continue;
            }
            if (is_bonded(row, j)) {
                continue;
            }
            let r = sqrt(r2);
            let tj = bitcast<u32>(w.z);
            let ud = u_nb(r, tables[OFF_EPS + ti * MAXK + tj]);
            e = e + 0.5 * ud.x;
            if (r > 0.0) {
                fx = fx - ud.y * dx / r;
                fy = fy - ud.y * dy / r;
            }
        }
    }
    for (var s = 0u; s < 4u; s++) {
        let j = row[s];
        if (j < 0) {
            break;
        }
        let sj = u32(srow[s]);
        let pj = pos_new[sj];
        let dx = minimg(xi.x - pj.x);
        let dy = minimg(xi.y - pj.y);
        let r = sqrt(dx * dx + dy * dy);
        let ud = u_b(r, tables[OFF_B + ti * MAXK + types[sj]]);
        e = e + 0.5 * ud.x;
        if (r > 0.0) {
            fx = fx - ud.y * dx / r;
            fy = fy - ud.y * dy / r;
        }
    }
    return vec3<f32>(fx, fy, e);
}

// ------------------------------------------------------------------ kernels: motion + binning
fn bin_atom(i: u32, p: vec2<f32>) {
    let c = cell_index(p);
    cell_of[i] = c;
    atomicAdd(&cell_cnt[c], 1u);
}

@compute @workgroup_size(WG)
fn k_move(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
          @builtin(local_invocation_id) lid: vec3<u32>) {
    let i = linear_wg(wid, nwg) * WG + lid.x;
    if (i >= P.n) {
        return;
    }
    let step = ctrl[0];
    let x = pos_cur[i];
    let tc = temp_class(x);
    aux[i] = vec2<f32>(tc.x, bitcast<f32>(u32(tc.y)));
    let key = vec2<u32>(P.key0, P.key1);
    let aid = id[i];               // i is a storage slot; the counter uses the atom id
    var z = normals2(key, step, aid, 0u);
    if (P.integrator == 1u) {
        let z1 = normals2(key, step + 1u, aid, 0u);
        z = 0.5 * (z + z1);
    }
    let amp = sqrt(2.0 * P.mu * tc.x * P.dt);
    let f = f_cur[i];
    let xn = vec2<f32>(wrap(x.x + P.mu * f.x * P.dt + amp * z.x),
                       wrap(x.y + P.mu * f.y * P.dt + amp * z.y));
    pos_new[i] = xn;
    bin_atom(i, xn);
}

// Binning only (initialisation: positions already in pos_new).
@compute @workgroup_size(WG)
fn k_bin(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
         @builtin(local_invocation_id) lid: vec3<u32>) {
    let i = linear_wg(wid, nwg) * WG + lid.x;
    if (i >= P.n) {
        return;
    }
    bin_atom(i, pos_new[i]);
}

// ------------------------------------------------------------------ kernels: scan
@compute @workgroup_size(WG)
fn k_scan_blocks(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                 @builtin(local_invocation_id) lid: vec3<u32>) {
    let b = linear_wg(wid, nwg);
    let c = b * WG + lid.x;
    var v = 0u;
    if (c < P.ncell) {
        v = atomicLoad(&cell_cnt[c]);
    }
    scan_sh[lid.x] = v;
    workgroupBarrier();
    for (var off = 1u; off < WG; off = off * 2u) {
        var add = 0u;
        if (lid.x >= off) {
            add = scan_sh[lid.x - off];
        }
        workgroupBarrier();
        scan_sh[lid.x] = scan_sh[lid.x] + add;
        workgroupBarrier();
    }
    let incl = scan_sh[lid.x];
    if (c < P.ncell) {
        cell_start[c] = incl - v;
    }
    if (lid.x == WG - 1u && b < P.nblocks) {
        block_sum[b] = incl;
    }
}

@compute @workgroup_size(WG)
fn k_scan_top(@builtin(local_invocation_id) lid: vec3<u32>) {
    let nb = P.nblocks;
    let chunk = (nb + WG - 1u) / WG;
    let b0 = min(lid.x * chunk, nb);
    let b1 = min(b0 + chunk, nb);
    var s = 0u;
    for (var b = b0; b < b1; b++) {
        s = s + block_sum[b];
    }
    scan_sh[lid.x] = s;
    workgroupBarrier();
    for (var off = 1u; off < WG; off = off * 2u) {
        var add = 0u;
        if (lid.x >= off) {
            add = scan_sh[lid.x - off];
        }
        workgroupBarrier();
        scan_sh[lid.x] = scan_sh[lid.x] + add;
        workgroupBarrier();
    }
    var run = scan_sh[lid.x] - s;
    for (var b = b0; b < b1; b++) {
        let v = block_sum[b];
        block_sum[b] = run;
        run = run + v;
    }
    if (lid.x == WG - 1u) {
        cell_start[P.ncell] = scan_sh[WG - 1u];
    }
}

@compute @workgroup_size(WG)
fn k_scan_add(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
              @builtin(local_invocation_id) lid: vec3<u32>) {
    let b = linear_wg(wid, nwg);
    let c = b * WG + lid.x;
    if (c < P.ncell) {
        cell_start[c] = cell_start[c] + block_sum[b];
    }
}

// ------------------------------------------------------------------ kernels: scatter + sort
@compute @workgroup_size(WG)
fn k_scatter(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
             @builtin(local_invocation_id) lid: vec3<u32>) {
    let i = linear_wg(wid, nwg) * WG + lid.x;
    if (i >= P.n) {
        return;
    }
    let c = cell_of[i];
    let k = atomicSub(&cell_cnt[c], 1u) - 1u;   // leaves cell_cnt at 0 for the next step
    cell_atoms[cell_start[c] + k] = i;
}

@compute @workgroup_size(WG)
fn k_sort(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
          @builtin(local_invocation_id) lid: vec3<u32>) {
    let c = linear_wg(wid, nwg) * WG + lid.x;
    if (c >= P.ncell) {
        return;
    }
    let s = cell_start[c];
    let e = cell_start[c + 1u];
    // insertion sort of the cell's slots by atom id
    for (var a = s + 1u; a < e; a++) {
        let slot = cell_atoms[a];
        let key = id[slot];
        var b = a;
        loop {
            if (b <= s) {
                break;
            }
            let prev = cell_atoms[b - 1u];
            if (id[prev] <= key) {
                break;
            }
            cell_atoms[b] = prev;
            b = b - 1u;
        }
        cell_atoms[b] = slot;
    }
    for (var k = s; k < e; k++) {
        let si = cell_atoms[k];
        let p = pos_new[si];
        sorted[k] = vec4<f32>(p.x, p.y, bitcast<f32>(types[si]), bitcast<f32>(id[si]));
    }
}

// ------------------------------------------------------------------ kernels: forces + ledger
// Workgroup sum of one int64 per thread (fixed tree order; integer adds are exact).
// Must be called in uniform control flow. Result is returned to every thread.
fn wg_sum64(lid: u32, v: vec2<u32>) -> vec2<u32> {
    workgroupBarrier();
    red[lid] = v;
    for (var stride = WG / 2u; stride > 0u; stride = stride / 2u) {
        workgroupBarrier();
        if (lid < stride) {
            red[lid] = add64(red[lid], red[lid + stride]);
        }
    }
    workgroupBarrier();
    return red[0];
}

{{REDUCE_AND_STORE}}

fn forces_common(wid: vec3<u32>, nwg: vec3<u32>, lid: u32, book: bool, sg_inv: u32) {
    let wgi = linear_wg(wid, nwg);
    let k = wgi * WG + lid;
    var vals: array<vec2<u32>, 8>;
    for (var q = 0u; q < NQ; q++) {
        vals[q] = vec2<u32>(0u, 0u);
    }
    if (k < P.n) {
        let w = sorted[k];
        let si = cell_atoms[k];
        let xi = vec2<f32>(w.x, w.y);
        let fe = force_energy(si, bitcast<u32>(w.w), xi, bitcast<u32>(w.z));
        let f = vec2<f32>(fe.x, fe.y);
        f_new[si] = f;
        e_new[si] = fe.z;
        var bad = fix_bad(fe.x) + fix_bad(fe.y) + fix_bad(fe.z);
        let qe = fix(fe.z);
        vals[Q_U] = qe;
        if (P.x_on != 0u) {
            // §4.4 U_total = U + Σ e·E* (ADR-0022); the same fix(E*) the §6.7 channel books
            let aid = bitcast<u32>(w.w);
            if (xs[aid] != 0u) {
                vals[Q_U] = add64(qe, fix(tables[OFF_ESTAR + bitcast<u32>(w.z)]));
            }
        }
        if (book) {
            // §8.1 Sekimoto heat of the move just made, booked at T(x_old) and its class.
            let xo = pos_cur[si];
            let dx = minimg(xi.x - xo.x);
            let dy = minimg(xi.y - xo.y);
            let fo = f_cur[si];
            let Q = -0.5 * ((fo.x + f.x) * dx + (fo.y + f.y) * dy);
            let ax = aux[si];
            let cls = min(bitcast<u32>(ax.y), MAX_CLASSES - 1u);
            let S = -Q / ax.x;
            let qq = fix(Q);
            vals[cls] = qq;
            vals[Q_R] = sub64(sub64(qe, fix(e_cur[si])), qq);
            vals[Q_S] = fix(S);
            bad = bad + fix_bad(Q) + fix_bad(S);
        }
        vals[Q_BAD] = vec2<u32>(bad, 0u);
    }
    reduce_and_store(lid, wgi, vals, sg_inv);
}

@compute @workgroup_size(WG)
fn k_forces(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
            @builtin(local_invocation_id) lid: vec3<u32>{{SG_PARAM}}) {
    forces_common(wid, nwg, lid.x, true, {{SG_ARG}});
}

@compute @workgroup_size(WG)
fn k_forces_init(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                 @builtin(local_invocation_id) lid: vec3<u32>{{SG_PARAM}}) {
    forces_common(wid, nwg, lid.x, false, {{SG_ARG}});
}

// Level-2 reduction for large N: workgroup w sums first-level partials
// [w*WG, (w+1)*WG) into partials[fin_off + w*NQ + q].
@compute @workgroup_size(WG)
fn k_reduce_partials(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                     @builtin(local_invocation_id) lid: vec3<u32>) {
    let w = linear_wg(wid, nwg);
    let src = w * WG + lid.x;
    for (var q = 0u; q < NQ; q++) {
        var v = vec2<u32>(0u, 0u);
        if (src < P.nwg_atoms) {
            v = partials[src * NQ + q];
        }
        let t = wg_sum64(lid.x, v);
        if (lid.x == 0u && w < P.fin_n) {
            partials[P.fin_off + w * NQ + q] = t;
        }
    }
}

fn rx_take(w: u32) -> vec2<u32> {
    let v = vec2<u32>(atomicLoad(&rxn[w]), atomicLoad(&rxn[w + 1u]));
    atomicStore(&rxn[w], 0u);
    atomicStore(&rxn[w + 1u], 0u);
    return v;
}

// Fold this step's reaction heat, entropy, ΔU and error count into the ledger (one thread).
fn fold_reactions() {
    for (var c = 0u; c < MAX_CLASSES; c++) {
        ledger[c] = add64(ledger[c], rx_take(RX_Q + 2u * c));
    }
    ledger[Q_S] = add64(ledger[Q_S], rx_take(RX_S));
    ledger[Q_U] = add64(ledger[Q_U], rx_take(RX_DU));
    let err = atomicLoad(&rxn[RX_ERR]);
    atomicStore(&rxn[RX_ERR], 0u);
    ledger[Q_BAD] = add64(ledger[Q_BAD], vec2<u32>(err, 0u));
}

fn step_inc() {
    atomicStore(&rxn[P.rl_base], 0u);   // proposer list consumed
    if (P.x_on != 0u) {
        atomicStore(&rxn[P.xl_base], 0u);
    }
    let s0 = ctrl[0] + 1u;
    ctrl[0] = s0;
    if (s0 == 0u) {
        ctrl[1] = ctrl[1] + 1u;
    }
}

fn finish_common(lid: u32, inc: bool) {
    for (var q = 0u; q < NQ; q++) {
        var s = vec2<u32>(0u, 0u);
        for (var w = lid; w < P.fin_n; w = w + WG) {
            s = add64(s, partials[P.fin_off + w * NQ + q]);
        }
        let tot = wg_sum64(lid, s);
        if (lid == 0u) {
            if (q == Q_U) {
                ledger[q] = tot;
            } else {
                ledger[q] = add64(ledger[q], tot);
            }
        }
    }
    if (lid == 0u) {
        fold_reactions();
        if (inc) {
            step_inc();
        }
    }
}

@compute @workgroup_size(WG)
fn k_finish_step(@builtin(local_invocation_id) lid: vec3<u32>) {
    finish_common(lid.x, true);
}

@compute @workgroup_size(WG)
fn k_finish_init(@builtin(local_invocation_id) lid: vec3<u32>) {
    finish_common(lid.x, false);
}

// Frozen positions (reaction sweeps only, §6 test mode): fold the reactions, step += 1.
@compute @workgroup_size(1)
fn k_finish_frozen() {
    fold_reactions();
    step_inc();
}

// ------------------------------------------------------------------ §6 reactions (spatial colouring, §10.3)
// Contract: oracle/ark_oracle/reactions.py (draws, lists, null rule, barrier, acceptance,
// event bins). Differences from the oracle's single global sequence: the visit order is
// §6.2 order *within each reaction cell*, cells of one colour class run in parallel, and
// colour classes run in the fixed sequence 0, 1, ... (engine/PHASE2.md). Positions are
// those after the motion step (pos_new); F and E of every participant of an accepted
// move are recomputed from scratch with force_energy(), and the exact fixed-point change
// Σ_p fix(E_p') − fix(E_p) is booked as reaction heat at the class of T(reaction point).

fn rx_add64(w: u32, v: vec2<u32>) {
    if (v.x == 0u && v.y == 0u) {
        return;
    }
    let old = atomicAdd(&rxn[w], v.x);
    let hi = v.y + select(0u, 1u, old + v.x < old);
    if (hi != 0u) {
        atomicAdd(&rxn[w + 1u], hi);
    }
}

fn ev_inc(idx: u32) {   // 64-bit event counter idx
    let w = RX_EV + 2u * idx;
    let old = atomicAdd(&rxn[w], 1u);
    if (old == 0xffffffffu) {
        atomicAdd(&rxn[w + 1u], 1u);
    }
}

// ---- exp-010b reaction-event histogram (observation only, law 6). Integer atomics only
// (§10.5: the final counts do not depend on the order of the adds); no kernel ever reads
// these words, so the trajectory does not depend on whether the histogram is on (P.h_nd = 0).
// Layout (64-bit counters at rxn[P.h_base + 2·index]); see sim.rs HistLayout:
//   cnt[kind][vent][bin], du[kind][vent][bin] (signed fixed point), pair[pk][K·K][bin].
fn h_inc(idx: u32) {
    let w = P.h_base + 2u * idx;
    let old = atomicAdd(&rxn[w], 1u);
    if (old == 0xffffffffu) {
        atomicAdd(&rxn[w + 1u], 1u);
    }
}

// (bin, vent) of point p: torus distance to the nearest vent centre (ties: lower index),
// bin = floor(r / h_w) clamped to the last bin. Without vents: (last bin, 0).
fn h_bin(p: vec2<f32>) -> vec2<u32> {
    var best = 3.0e38;
    var bv = 0u;
    for (var v = 0u; v < P.nvents; v++) {
        let o = P.v_base + 4u * v;
        var dx = p.x - tables[o];
        var dy = p.y - tables[o + 1u];
        dx = dx - P.box_l * round(dx / P.box_l);
        dy = dy - P.box_l * round(dy / P.box_l);
        let d2 = dx * dx + dy * dy;
        if (d2 < best) {
            best = d2;
            bv = v;
        }
    }
    let last = P.h_nd - 1u;
    var bin = last;
    if (P.nvents > 0u) {
        bin = u32(min(sqrt(best) / P.h_w, f32(last)));
    }
    return vec2<u32>(bin, bv);
}

fn h_pair(a: u32, b: u32) -> u32 {
    return min(a, b) * P.k + max(a, b);
}

// kind 0 Form, 1 Break, 2 Swap; du = exact fixed-point ΔU of the event; pairs: Form/Break
// pk = kind with pair0; Swap pk 2 (bond lost, pair0) and pk 3 (bond gained, pair1).
fn hist_event(kind: u32, p: vec2<f32>, du: vec2<u32>, pair0: u32, pair1: u32) {
    if (P.h_nd == 0u) {
        return;
    }
    let bv = h_bin(p);
    let nd = P.h_nd;
    let ncnt = 3u * P.h_nv * nd;
    let i = (kind * P.h_nv + bv.y) * nd + bv.x;
    h_inc(i);
    rx_add64(P.h_base + 2u * (ncnt + i), du);
    let kk = P.k * P.k;
    h_inc(2u * ncnt + (kind * kk + pair0) * nd + bv.x);
    if (kind == 2u) {
        h_inc(2u * ncnt + (3u * kk + pair1) * nd + bv.x);
    }
}

// u53(w0, w1) < p exactly (p in f32): u53 = I · 2^-53 with I = (w0 >> 5) · 2^26 + (w1 >> 6),
// and u < p <=> I < ceil(p · 2^53) for integer I. All f32 operations below are exact.
fn u53_lt(w: vec4<u32>, p: f32) -> bool {
    if (p >= 1.0) {
        return true;
    }
    if (!(p > 0.0)) {
        return false;
    }
    let x = ceil(p * 9007199254740992.0);
    let hf = floor(x * (1.0 / 67108864.0));
    let hi = u32(hf);
    let lo = u32(x - hf * 67108864.0);
    let a = w.x >> 5u;
    let b = w.y >> 6u;
    return a < hi || (a == hi && b < lo);
}

fn u53_lt_int(w: vec4<u32>, hi: u32, lo: u32) -> bool {
    let a = w.x >> 5u;
    let b = w.y >> 6u;
    return a < hi || (a == hi && b < lo);
}

fn pick(w: u32, n: u32) -> u32 {   // (w · n) >> 32
    return mulhilo(w, n).x;
}

fn degree(row: vec4<i32>) -> u32 {
    var n = 0u;
    for (var s = 0u; s < 4u; s++) {
        if (row[s] >= 0) {
            n++;
        }
    }
    return n;
}

fn valence(t: u32) -> u32 {
    return u32(tables[OFF_VAL + t]);
}

fn form_delta(r: f32, ta: u32, tb: u32) -> f32 {   // §6.5 U_b(r) − U_nb(r)
    return u_b(r, tables[OFF_B + ta * MAXK + tb]).x - u_nb(r, tables[OFF_EPS + ta * MAXK + tb]).x;
}

fn rbin(r: f32) -> u32 {
    return min(u32(r / 0.1), P.nbins - 1u);
}

fn dist(a: vec2<f32>, b: vec2<f32>) -> f32 {
    let dx = minimg(a.x - b.x);
    let dy = minimg(a.y - b.y);
    return sqrt(dx * dx + dy * dy);
}

fn stencil_cell(c: u32, v: u32) -> u32 {
    if (P.nc < 3u) {
        return 0u;
    }
    let cx = c % P.nc;
    let cy = c / P.nc;
    let ox = (v % 3u) + P.nc - 1u;
    let oy = (v / 3u) + P.nc - 1u;
    return ((cy + oy) % P.nc) * P.nc + (cx + ox) % P.nc;
}

fn n_stencil() -> u32 {
    return select(1u, 9u, P.nc >= 3u);
}

// §6.3 Λ(i, j) about the canonical midpoint m = x_lo + ½·minimg(x_hi − x_lo) (lo < hi by id),
// over catalysts c ∉ {i, j, excl} with |x_c − m| < r_cat; stencil order, ascending id.
fn catalysis(i: u32, j: u32, xi: vec2<f32>, xj: vec2<f32>, ti: u32, tj: u32, excl: u32) -> f32 {
    var xl = xi;
    var xh = xj;
    if (j < i) {
        xl = xj;
        xh = xi;
    }
    let m = vec2<f32>(wrap(xl.x + 0.5 * minimg(xh.x - xl.x)), wrap(xl.y + 0.5 * minimg(xh.y - xl.y)));
    let r2max = P.r_cat * P.r_cat;
    let cm = cell_index(m);
    var lam = 0.0;
    for (var v = 0u; v < n_stencil(); v++) {
        let cc = stencil_cell(cm, v);
        for (var k = cell_start[cc]; k < cell_start[cc + 1u]; k++) {
            let w = sorted[k];
            let c = bitcast<u32>(w.w);
            if (c == i || c == j || c == excl) {
                continue;
            }
            let dx = minimg(w.x - m.x);
            let dy = minimg(w.y - m.y);
            if (dx * dx + dy * dy < r2max) {
                lam = lam + tables[OFF_LAM + (bitcast<u32>(w.z) * MAXK + ti) * MAXK + tj];
            }
        }
    }
    return lam;
}

// §6.3 barriers, spec v0.4-draft (ADR-0023; oracle reactions.pair_barrier / swap_barrier).
// Arm F caps each Λ term at κ0; arm A (and the law off) uses Λ as is. ΔG comes from tables (zeros
// with the law off), so with ΔG = 0 and arm A the arithmetic is the v0.3 barrier to the bit:
// (G0 + 0.0) − Λ = G0 − Λ, and G0s + 0.0 − ½(Λab + Λbc) = G0s − ½(Λab + Λbc). This also holds if
// the Metal compiler (fast math is its default) reassociates: G0 + (0.0 − Λ) = G0 − Λ exactly, and
// ½(Λab + Λbc) is an exact halving, so a fused multiply-add gives the same value.
fn lam_eff(lam: f32) -> f32 {
    if (P.lock_armf != 0u) {
        return min(lam, P.kappa0);
    }
    return lam;
}

fn lock_dg(ta: u32, tb: u32) -> f32 {
    return tables[OFF_DG + ta * MAXK + tb];
}

// Form/Break: G‡ = max(0, G0 + ΔG[t_i][t_j] − Λ_eff(i, j)).
fn pair_barrier(lam: f32, ti: u32, tj: u32) -> f32 {
    return max(0.0, P.g0 + lock_dg(ti, tj) - lam_eff(lam));
}

// Swap a–b + c -> a + b–c: G‡ = max(0, G0s + max(ΔG_ab, ΔG_bc) − (Λ_eff(a, b) + Λ_eff(b, c))/2).
// The max is over the broken and the formed pair, which the reverse Swap exchanges.
fn swap_barrier(lab: f32, lbc: f32, ta: u32, tb: u32, tc: u32) -> f32 {
    let lock = max(lock_dg(ta, tb), lock_dg(tb, tc));
    return max(0.0, P.g0s + lock - 0.5 * (lam_eff(lab) + lam_eff(lbc)));
}

fn pair_midpoint(i: u32, j: u32, xi: vec2<f32>, xj: vec2<f32>) -> vec2<f32> {
    var xl = xi;
    var xh = xj;
    if (j < i) {
        xl = xj;
        xh = xi;
    }
    return vec2<f32>(wrap(xl.x + 0.5 * minimg(xh.x - xl.x)), wrap(xl.y + 0.5 * minimg(xh.y - xl.y)));
}

// Bond rows: partner ids ascending (-1 padded) and partner slots in the same positions.
fn row_add(s: u32, j: i32, js: i32) -> bool {
    var r = bonds[s];
    var q = bslot[s];
    let n = degree(r);
    if (n >= 4u) {
        return false;
    }
    var k = n;
    while (k > 0u && r[k - 1u] > j) {
        r[k] = r[k - 1u];
        q[k] = q[k - 1u];
        k--;
    }
    r[k] = j;
    q[k] = js;
    bonds[s] = r;
    bslot[s] = q;
    return true;
}

fn row_remove(s: u32, j: i32) {
    var r = bonds[s];
    var q = bslot[s];
    let n = degree(r);
    var k = 0u;
    while (k < n && r[k] != j) {
        k++;
    }
    while (k + 1u < n) {
        r[k] = r[k + 1u];
        q[k] = q[k + 1u];
        k++;
    }
    if (n > 0u) {
        r[n - 1u] = -1;
        q[n - 1u] = -1;
    }
    bonds[s] = r;
    bslot[s] = q;
}

// §6 / oracle patch_pair: pair (i, j) switched bond state at fixed positions; update the
// cached F, E of both atoms (exact up to rounding). Returns the exact fixed-point change
// of E_i + E_j and adds non-finite values to *bad.
fn patch_pair(si: u32, sj: u32, xi: vec2<f32>, xj: vec2<f32>, ti: u32, tj: u32, now_bonded: bool,
              bad: ptr<function, u32>) -> vec2<u32> {
    let dx = minimg(xi.x - xj.x);
    let dy = minimg(xi.y - xj.y);
    let r = sqrt(dx * dx + dy * dy);
    let ub = u_b(r, tables[OFF_B + ti * MAXK + tj]);
    let un = u_nb(r, tables[OFF_EPS + ti * MAXK + tj]);
    var de = ub.x - un.x;
    var dd = ub.y - un.y;
    if (!now_bonded) {
        de = -de;
        dd = -dd;
    }
    var fx = 0.0;
    var fy = 0.0;
    if (r > 0.0) {
        fx = -dd * dx / r;
        fy = -dd * dy / r;
    }
    let ei = e_new[si];
    let ej = e_new[sj];
    let ei2 = ei + 0.5 * de;
    let ej2 = ej + 0.5 * de;
    f_new[si] = f_new[si] + vec2<f32>(fx, fy);
    f_new[sj] = f_new[sj] - vec2<f32>(fx, fy);
    e_new[si] = ei2;
    e_new[sj] = ej2;
    *bad = *bad + fix_bad(ei2) + fix_bad(ej2);
    return add64(sub64(fix(ei2), fix(ei)), sub64(fix(ej2), fix(ej)));
}

fn rcell_coord(x: f32) -> u32 {
    return min(u32(x / P.side_r), P.nc_r - 1u);
}

// Proposal records (written by k_rxn_prep, read by k_react), RS words each.
const RS: u32 = 20u;
const R_KEY: u32 = 0u;     // ORDER word 0
const R_B: u32 = 1u;       // proposer id
const R_KB: u32 = 2u;      // its index into sorted
const R_SB: u32 = 3u;      // its slot
const R_FLAGS: u32 = 4u;   // bit 0: pair move; bits 16..: |N_b|
const R_ACC0: u32 = 5u;    // ACCEPT words 0, 1
const R_ACC1: u32 = 6u;
const R_P1: u32 = 7u;      // PICK1 word 0
const R_P: u32 = 8u;       // partner id (j or c), NONE if N_b is empty
const R_SP: u32 = 9u;      // partner slot
const R_KP: u32 = 10u;     // partner index into sorted
const R_R: u32 = 11u;      // r_bj or r_bc
const R_DELTA: u32 = 12u;  // form_delta(r, t_b, t_partner)
const R_G: u32 = 13u;      // pair: G‡       | swap: a_pre (id of D_b[pick] at prepass time, NONE if none)
const R_T: u32 = 14u;      // pair: T(m_bj)  | swap: Λ(b, c; excl a_pre)
const R_CLS: u32 = 15u;    // pair: class    | swap: Λ(a_pre, b; excl c)
const R_ST: u32 = 16u;     // swap: T at the centroid (a_pre, b, c)
const R_SCLS: u32 = 17u;   // swap: its class
const R_TB: u32 = 18u;     // type of b
const R_TP: u32 = 19u;     // type of the partner

// §6.2 coin per atom (one thread per sorted index): proposers go to the global list
// (one global atomic per workgroup; the list order is erased later by the (key, id) sort).
var<workgroup> mk_cnt: atomic<u32>;
var<workgroup> mk_base: u32;

@compute @workgroup_size(WG)
fn k_rxn_mark(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
              @builtin(local_invocation_id) lid: vec3<u32>) {
    let k = linear_wg(wid, nwg) * WG + lid.x;
    if (lid.x == 0u) {
        atomicStore(&mk_cnt, 0u);
    }
    workgroupBarrier();
    var prop = false;
    if (k < P.n) {
        let a = bitcast<u32>(sorted[k].w);
        let wp = philox(vec4<u32>(ctrl[0], a, 0u, 0u), vec2<u32>(P.kp0, P.kp1));
        prop = u53_lt_int(wp, P.prop_hi, P.prop_lo);
    }
    var local = 0u;
    if (prop) {
        local = atomicAdd(&mk_cnt, 1u);
    }
    workgroupBarrier();
    if (lid.x == 0u) {
        let c = atomicLoad(&mk_cnt);
        var base = 0u;
        if (c > 0u) {
            base = atomicAdd(&rxn[P.rl_base], c);
        }
        mk_base = base;
    }
    workgroupBarrier();
    if (prop) {
        let t = mk_base + local;
        if (t < P.gcap) {
            atomicStore(&rxn[P.rl_glist + t], k);
        } else {
            atomicAdd(&rxn[RX_ERR], 1u);
        }
    }
}

fn swap_centroid(xa: vec2<f32>, xb: vec2<f32>, xc: vec2<f32>) -> vec2<f32> {
    return vec2<f32>(wrap(xb.x + (minimg(xa.x - xb.x) + minimg(xc.x - xb.x)) / 3.0),
                     wrap(xb.y + (minimg(xa.y - xb.y) + minimg(xc.y - xb.y)) / 3.0));
}

// Everything about a proposal that depends only on positions, types and the draws
// (static during the sweep): one thread per proposer. The record is a pure function
// of the proposer, so the (atomic) list order does not matter.
@compute @workgroup_size(WG)
fn k_rxn_prep(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
              @builtin(local_invocation_id) lid: vec3<u32>) {
    let t = linear_wg(wid, nwg) * WG + lid.x;
    if (t >= min(atomicLoad(&rxn[P.rl_base]), P.gcap)) {
        return;
    }
    let kb = atomicLoad(&rxn[P.rl_glist + t]);
    let step = ctrl[0];
    let wb = sorted[kb];
    let xb = vec2<f32>(wb.x, wb.y);
    let b = bitcast<u32>(wb.w);
    let tb = bitcast<u32>(wb.z);
    let sb = cell_atoms[kb];
    let ctr = vec4<u32>(step, b, 0u, 0u);
    let pair_move = philox(ctr, vec2<u32>(P.kk0, P.kk1)).x < 0x80000000u;   // u53 < 1/2 <=> w0 < 2^31
    let p1 = philox(ctr, vec2<u32>(P.k10, P.k11)).x;
    let wacc = philox(ctr, vec2<u32>(P.ka0, P.ka1));
    // N_b: atoms j != b with r_bj < r_react, sorted by id (insertion; |N_b| is small)
    let rr2 = P.r_react * P.r_react;
    var nbl: array<vec2<u32>, NB_MAX>;   // (id, index into sorted)
    var n = 0u;
    let cb = cell_index(xb);
    for (var v = 0u; v < n_stencil(); v++) {
        let cc = stencil_cell(cb, v);
        for (var k = cell_start[cc]; k < cell_start[cc + 1u]; k++) {
            let w = sorted[k];
            let j = bitcast<u32>(w.w);
            let dx = minimg(w.x - xb.x);
            let dy = minimg(w.y - xb.y);
            if (j != b && dx * dx + dy * dy < rr2) {
                if (n >= NB_MAX) {
                    atomicAdd(&rxn[RX_ERR], 1u);
                    continue;
                }
                var z = n;
                while (z > 0u && nbl[z - 1u].x > j) {
                    nbl[z] = nbl[z - 1u];
                    z--;
                }
                nbl[z] = vec2<u32>(j, k);
                n++;
            }
        }
    }
    var pw = p1;
    if (!pair_move) {
        pw = philox(ctr, vec2<u32>(P.k20, P.k21)).x;
    }
    let o = P.rl_rec + t * RS;
    rrec[o + R_KEY] = philox(ctr, vec2<u32>(P.ko0, P.ko1)).x;
    rrec[o + R_B] = b;
    rrec[o + R_KB] = kb;
    rrec[o + R_SB] = sb;
    rrec[o + R_FLAGS] = select(0u, 1u, pair_move) | (min(n, 0xffffu) << 16u);
    rrec[o + R_ACC0] = wacc.x;
    rrec[o + R_ACC1] = wacc.y;
    rrec[o + R_P1] = p1;
    rrec[o + R_TB] = tb;
    rrec[o + R_P] = NONE;
    if (n > 0u) {
        let kp = nbl[pick(pw, n)].y;
        let wp = sorted[kp];
        let xp = vec2<f32>(wp.x, wp.y);
        let p = bitcast<u32>(wp.w);
        let tp = bitcast<u32>(wp.z);
        let r = dist(xb, xp);
        rrec[o + R_P] = p;
        rrec[o + R_SP] = cell_atoms[kp];
        rrec[o + R_KP] = kp;
        rrec[o + R_TP] = tp;
        rrec[o + R_R] = bitcast<u32>(r);
        rrec[o + R_DELTA] = bitcast<u32>(form_delta(r, tb, tp));
        if (pair_move) {
            let G = pair_barrier(catalysis(b, p, xb, xp, tb, tp, NONE), tb, tp);   // §6.3 (v0.4-draft)
            let tc = temp_class(pair_midpoint(b, p, xb, xp));
            rrec[o + R_G] = bitcast<u32>(G);
            rrec[o + R_T] = bitcast<u32>(tc.x);
            rrec[o + R_CLS] = u32(tc.y);
        } else {
            // Swap: a = D_b[pick(p1, deg)] with the bond row as it is now; k_react
            // recomputes these if an earlier move in the sweep changed b's row.
            let rowb = bonds[sb];
            let deg = degree(rowb);
            var a = NONE;
            var lab = 0.0;
            var tcl = vec2<f32>(0.0, 0.0);
            if (deg > 0u) {
                let ia = pick(p1, deg);
                a = u32(rowb[ia]);
                let sa = u32(bslot[sb][ia]);
                let xa = pos_new[sa];
                lab = catalysis(a, b, xa, xb, types[sa], tb, p);
                tcl = temp_class(swap_centroid(xa, xb, xp));
            }
            rrec[o + R_G] = a;
            rrec[o + R_T] = bitcast<u32>(catalysis(b, p, xb, xp, tb, tp, a));
            rrec[o + R_CLS] = bitcast<u32>(lab);
            rrec[o + R_ST] = bitcast<u32>(tcl.x);
            rrec[o + R_SCLS] = u32(tcl.y);
        }
    }
    // append to the proposer's reaction cell (order erased by the (key, id) sort in k_react)
    let rc = rcell_coord(xb.y) * P.nc_r + rcell_coord(xb.x);
    let q = atomicAdd(&rxn[P.rl_base + 1u + rc], 1u);
    if (q < P.rcap) {
        atomicStore(&rxn[P.rl_list + rc * P.rcap + q], t);
    } else {
        atomicAdd(&rxn[RX_ERR], 1u);
    }
}

// One thread per reaction cell of colour class COLOUR: the cell's proposals in §6.2
// order, applied sequentially (§6.1, null rule, §6.4 acceptance).
var<workgroup> rt_tot: array<atomic<u32>, 8>;

@compute @workgroup_size(WG)
fn k_react(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
           @builtin(local_invocation_id) lid: vec3<u32>) {
    let t = linear_wg(wid, nwg) * WG + lid.x;
    let m = P.ncol;
    let ox = COLOUR % m;
    let oy = COLOUR / m;
    let nx = (P.nc_r - ox + m - 1u) / m;
    let ny = (P.nc_r - oy + m - 1u) / m;
    var tot: array<u32, 8>;
    for (var q = 0u; q < 8u; q++) {
        tot[q] = 0u;
    }
    if (lid.x < 8u) {
        atomicStore(&rt_tot[lid.x], 0u);
    }
    workgroupBarrier();
    var cnt = 0u;
    var rc = 0u;
    if (t < nx * ny) {
        rc = (oy + m * (t / nx)) * P.nc_r + ox + m * (t % nx);
        let c0 = atomicLoad(&rxn[P.rl_base + 1u + rc]);
        cnt = min(c0, P.rcap);
        if (c0 > 0u) {
            atomicStore(&rxn[P.rl_base + 1u + rc], 0u);
        }
    }
    let lb = P.rl_list + rc * P.rcap;
    // §6.2 order within the cell: ascending (ORDER word 0, id); in-place insertion sort
    for (var q = 1u; q < cnt; q++) {
        let r = atomicLoad(&rxn[lb + q]);
        let key = rrec[P.rl_rec + r * RS + R_KEY];
        let id_ = rrec[P.rl_rec + r * RS + R_B];
        var z = q;
        loop {
            if (z == 0u) {
                break;
            }
            let r2 = atomicLoad(&rxn[lb + z - 1u]);
            let key2 = rrec[P.rl_rec + r2 * RS + R_KEY];
            let id2 = rrec[P.rl_rec + r2 * RS + R_B];
            if (key2 < key || (key2 == key && id2 < id_)) {
                break;
            }
            atomicStore(&rxn[lb + z], r2);
            z--;
        }
        atomicStore(&rxn[lb + z], r);
    }
    var err = 0u;
    var qacc: array<vec2<u32>, 4>;
    for (var q = 0u; q < 4u; q++) {
        qacc[q] = vec2<u32>(0u, 0u);
    }
    var sacc = vec2<u32>(0u, 0u);
    var uacc = vec2<u32>(0u, 0u);
    for (var pi = 0u; pi < cnt; pi++) {
        let o = P.rl_rec + atomicLoad(&rxn[lb + pi]) * RS;
        let b = rrec[o + R_B];
        let sb = rrec[o + R_SB];
        let flags = rrec[o + R_FLAGS];
        let n = flags >> 16u;
        let wacc = vec4<u32>(rrec[o + R_ACC0], rrec[o + R_ACC1], 0u, 0u);
        let tb = rrec[o + R_TB];
        let p = rrec[o + R_P];
        let sp = rrec[o + R_SP];
        let tp = rrec[o + R_TP];
        tot[T_ATTEMPTS]++;
        let rowb = bonds[sb];
        if ((flags & 1u) != 0u) {
            // ---------------- Form / Break
            tot[T_PAIR_PROP]++;
            if (n == 0u) {
                tot[T_INVALID]++;
                continue;
            }
            let bonded = is_bonded(rowb, p);
            let delta = bitcast<f32>(rrec[o + R_DELTA]);
            var dE = delta;
            if (bonded) {
                dE = -delta;
            } else if (degree(rowb) >= valence(tb) || degree(bonds[sp]) >= valence(tp)) {
                tot[T_INVALID]++;
                continue;
            }
            let G = bitcast<f32>(rrec[o + R_G]);
            let T = bitcast<f32>(rrec[o + R_T]);
            if (u53_lt(wacc, exp(-(max(0.0, dE) + G) / T))) {
                let r = bitcast<f32>(rrec[o + R_R]);
                let lo = min(tb, tp);
                let hi = max(tb, tp);
                if (bonded) {
                    row_remove(sb, i32(p));
                    row_remove(sp, i32(b));
                    ev_inc(P.ev_break + (lo * P.k + hi) * P.nbins + rbin(r));
                    tot[T_BREAK]++;
                } else {
                    let ok1 = row_add(sb, i32(p), i32(sp));
                    let ok2 = row_add(sp, i32(b), i32(sb));
                    if (!ok1 || !ok2) {
                        err++;
                    }
                    ev_inc(P.ev_form + (lo * P.k + hi) * P.nbins + rbin(r));
                    tot[T_FORM]++;
                }
                let kb = rrec[o + R_KB];
                let kp = rrec[o + R_KP];
                let wb = sorted[kb];
                let wp = sorted[kp];
                var bad = 0u;
                let du = patch_pair(sb, sp, vec2<f32>(wb.x, wb.y), vec2<f32>(wp.x, wp.y), tb, tp, !bonded, &bad);
                hist_event(select(0u, 1u, bonded), pair_midpoint(b, p, vec2<f32>(wb.x, wb.y), vec2<f32>(wp.x, wp.y)),
                           du, lo * P.k + hi, 0u);
                let cls = min(rrec[o + R_CLS], MAX_CLASSES - 1u);
                qacc[cls] = add64(qacc[cls], du);
                uacc = add64(uacc, du);
                sacc = add64(sacc, fix(-dE / T));
                err = err + bad + fix_bad(-dE / T);
            } else {
                tot[T_REJECT]++;
            }
        } else {
            // ---------------- Swap a–b + c -> a + b–c
            tot[T_SWAP_PROP]++;
            let deg = degree(rowb);
            if (deg == 0u || n == 0u) {
                tot[T_INVALID]++;
                continue;
            }
            let ia = pick(rrec[o + R_P1], deg);
            let a = u32(rowb[ia]);
            let sa = u32(bslot[sb][ia]);
            let c = p;
            let sc = sp;
            let tc_ = tp;
            if (c == a || is_bonded(rowb, c) || degree(bonds[sc]) >= valence(tc_)) {
                tot[T_INVALID]++;
                continue;
            }
            let wb = sorted[rrec[o + R_KB]];
            let xb = vec2<f32>(wb.x, wb.y);
            let xa = pos_new[sa];
            let ta = types[sa];
            let rab = dist(xa, xb);
            if (rab >= P.r_react) {
                tot[T_INVALID]++;
                continue;
            }
            let wc = sorted[rrec[o + R_KP]];
            let xc = vec2<f32>(wc.x, wc.y);
            let rbc = bitcast<f32>(rrec[o + R_R]);
            let dE = -form_delta(rab, ta, tb) + bitcast<f32>(rrec[o + R_DELTA]);
            var lbc = bitcast<f32>(rrec[o + R_T]);
            var lab = bitcast<f32>(rrec[o + R_CLS]);
            var tcl = vec2<f32>(bitcast<f32>(rrec[o + R_ST]), f32(rrec[o + R_SCLS]));
            if (a != rrec[o + R_G]) {
                // b's row changed earlier in this sweep: same pure functions, computed now
                lbc = catalysis(b, c, xb, xc, tb, tc_, a);
                lab = catalysis(a, b, xa, xb, ta, tb, c);
                tcl = temp_class(swap_centroid(xa, xb, xc));
            }
            let G = swap_barrier(lab, lbc, ta, tb, tc_);   // §6.3 (v0.4-draft)
            let T = tcl.x;
            if (u53_lt(wacc, exp(-(max(0.0, dE) + G) / T))) {
                row_remove(sa, i32(b));
                row_remove(sb, i32(a));
                let ok1 = row_add(sb, i32(c), i32(sc));
                let ok2 = row_add(sc, i32(b), i32(sb));
                if (!ok1 || !ok2) {
                    err++;
                }
                var bad = 0u;
                var du = patch_pair(sa, sb, xa, xb, ta, tb, false, &bad);
                du = add64(du, patch_pair(sb, sc, xb, xc, tb, tc_, true, &bad));
                hist_event(2u, swap_centroid(xa, xb, xc), du, h_pair(ta, tb), h_pair(tb, tc_));
                let cls = min(u32(tcl.y), MAX_CLASSES - 1u);
                qacc[cls] = add64(qacc[cls], du);
                uacc = add64(uacc, du);
                sacc = add64(sacc, fix(-dE / T));
                err = err + bad + fix_bad(-dE / T);
                ev_inc(P.ev_swap + (((ta * P.k + tb) * P.k + tc_) * P.nbins + rbin(rab)) * P.nbins + rbin(rbc));
                tot[T_SWAP]++;
            } else {
                tot[T_REJECT]++;
            }
        }
    }
    for (var q = 0u; q < 4u; q++) {
        rx_add64(RX_Q + 2u * q, qacc[q]);
    }
    rx_add64(RX_S, sacc);
    rx_add64(RX_DU, uacc);
    if (err > 0u) {
        atomicAdd(&rxn[RX_ERR], err);
    }
    // event totals: workgroup aggregate first (avoids contention on 8 global words)
    for (var q = 0u; q < 8u; q++) {
        if (tot[q] != 0u) {
            atomicAdd(&rt_tot[q], tot[q]);
        }
    }
    workgroupBarrier();
    if (lid.x < 8u) {
        let v = atomicLoad(&rt_tot[lid.x]);
        if (v != 0u) {
            rx_add64(RX_EV + 2u * lid.x, vec2<u32>(v, 0u));
        }
    }
}

// ------------------------------------------------------------------ §6.7 excitation channel (ADR-0022)
// Spec v0.3-draft (PROPOSED law). Contract: oracle/ark_oracle/excitation.py excite_sweep (draws,
// N_b, null rule, Λ̂ = max, T, acceptance, event layout). It runs after the §6.2 sweep with the
// same spatial colouring (§10.3): the attempting atoms of each reaction cell in (XORDER word 0,
// id) order, cells of one colour class in parallel, colour classes in the fixed sequence. A flip
// touches only b; a coupled move touches b and j ∈ N_b (r_bj < r_react), the same footprint as a
// §6.2 pair move, so the colouring constraint is unchanged. Positions are frozen during the
// channel, so N_b, Λ̂ and T are computed once per attempt by k_x_prep. Only b changes e, and each
// atom is visited at most once per step. The ledger change of an accepted move is booked exactly
// in fixed point: Σ_p fix(E_p') − fix(E_p) (patch_pair) ± fix(E*_{t_b}), the same fix(E*) that
// k_forces adds to U_total, at the class of T(x_b) (flip) or T(midpoint) (coupled).
const X_ATTEMPTS: u32 = 0u;
const X_FLIP_PROP: u32 = 1u;
const X_COUP_PROP: u32 = 2u;
const X_INVALID: u32 = 3u;
const X_REJECT: u32 = 4u;
const X_FLIP_UP: u32 = 5u;
const X_FLIP_DOWN: u32 = 6u;
const X_CFORM: u32 = 7u;
const X_CBREAK: u32 = 8u;
const N_XTOT: u32 = 9u;

fn x_ev_inc(idx: u32) {   // 64-bit excitation counter idx (sim.rs XEvents layout)
    let w = P.xev + 2u * idx;
    let old = atomicAdd(&rxn[w], 1u);
    if (old == 0xffffffffu) {
        atomicAdd(&rxn[w + 1u], 1u);
    }
}

// Excitation histogram (observation only, law 6; integer atomics, §10.5; no kernel reads it).
// kind 0 flip up, 1 flip down, 2 coupled Form, 3 coupled Break; es = Δ(Σ e·E*), du = booked ΔU.
// Coupled moves (kind ≥ 2) also count xpair[kind − 2][pair][bin], pair = lo·K + hi of the bonded
// pair's types (b, j) (exp-012b: the nominal bond energy of a coupled move, per bin); flips ignore pair.
fn xhist_event(kind: u32, p: vec2<f32>, es: vec2<u32>, du: vec2<u32>, pair: u32) {
    if (P.h_nd == 0u) {
        return;
    }
    let bv = h_bin(p);
    let nd = P.h_nd;
    let ncnt = 4u * P.h_nv * nd;
    let i = (kind * P.h_nv + bv.y) * nd + bv.x;
    let w = P.xh_base + 2u * i;
    let old = atomicAdd(&rxn[w], 1u);
    if (old == 0xffffffffu) {
        atomicAdd(&rxn[w + 1u], 1u);
    }
    rx_add64(P.xh_base + 2u * (ncnt + i), es);
    rx_add64(P.xh_base + 2u * (2u * ncnt + i), du);
    if (kind >= 2u) {
        let wp = P.xh_base + 2u * (3u * ncnt + ((kind - 2u) * P.k * P.k + pair) * nd + bv.x);
        let oldp = atomicAdd(&rxn[wp], 1u);
        if (oldp == 0xffffffffu) {
            atomicAdd(&rxn[wp + 1u], 1u);
        }
    }
}

// §6.7 Λ̂(i, j) = max over single catalysts c ∉ {i, j} within r_cat of the canonical i–j midpoint
// of λ_{t_c}(t_i, t_j) (review R1: the single best catalyst, not the §6.3 sum); 0 if none (λ ≥ 0).
fn catalysis_max(i: u32, j: u32, xi: vec2<f32>, xj: vec2<f32>, ti: u32, tj: u32) -> f32 {
    let m = pair_midpoint(i, j, xi, xj);
    let r2max = P.r_cat * P.r_cat;
    let cm = cell_index(m);
    var lmax = 0.0;
    for (var v = 0u; v < n_stencil(); v++) {
        let cc = stencil_cell(cm, v);
        for (var k = cell_start[cc]; k < cell_start[cc + 1u]; k++) {
            let w = sorted[k];
            let c = bitcast<u32>(w.w);
            if (c == i || c == j) {
                continue;
            }
            let dx = minimg(w.x - m.x);
            let dy = minimg(w.y - m.y);
            if (dx * dx + dy * dy < r2max) {
                lmax = max(lmax, tables[OFF_LAM + (bitcast<u32>(w.z) * MAXK + ti) * MAXK + tj]);
            }
        }
    }
    return lmax;
}

// XPROPOSE coin per atom (one thread per sorted index), as k_rxn_mark: attempting atoms go to
// the global excitation list; its order is erased later by the (XORDER key, id) sort.
@compute @workgroup_size(WG)
fn k_x_mark(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
            @builtin(local_invocation_id) lid: vec3<u32>) {
    let k = linear_wg(wid, nwg) * WG + lid.x;
    if (lid.x == 0u) {
        atomicStore(&mk_cnt, 0u);
    }
    workgroupBarrier();
    var prop = false;
    if (k < P.n) {
        let a = bitcast<u32>(sorted[k].w);
        let wp = philox(vec4<u32>(ctrl[0], a, 0u, 0u), vec2<u32>(P.kxp0, P.kxp1));
        prop = u53_lt_int(wp, P.xprop_hi, P.xprop_lo);
    }
    var local = 0u;
    if (prop) {
        local = atomicAdd(&mk_cnt, 1u);
    }
    workgroupBarrier();
    if (lid.x == 0u) {
        let c = atomicLoad(&mk_cnt);
        var base = 0u;
        if (c > 0u) {
            base = atomicAdd(&rxn[P.xl_base], c);
        }
        mk_base = base;
    }
    workgroupBarrier();
    if (prop) {
        let t = mk_base + local;
        if (t < P.gcap) {
            atomicStore(&rxn[P.xl_glist + t], k);
        } else {
            atomicAdd(&rxn[RX_ERR], 1u);
        }
    }
}

// Static part of one excitation attempt (positions, types and draws only), one thread per
// attempting atom. Record fields as RS / R_* (k_rxn_prep): R_FLAGS bit 0 = flip; R_G = coupled
// G‡ = max(0, G_x − Λ̂); R_T, R_CLS = T and class at x_b (flip) or at the b–j midpoint (coupled).
// With the ADR-0024 light law (P.t_light > 0) a flip records T = T_L and the light ledger slot instead.
@compute @workgroup_size(WG)
fn k_x_prep(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
            @builtin(local_invocation_id) lid: vec3<u32>) {
    let t = linear_wg(wid, nwg) * WG + lid.x;
    if (t >= min(atomicLoad(&rxn[P.xl_base]), P.gcap)) {
        return;
    }
    let kb = atomicLoad(&rxn[P.xl_glist + t]);
    let step = ctrl[0];
    let wb = sorted[kb];
    let xb = vec2<f32>(wb.x, wb.y);
    let b = bitcast<u32>(wb.w);
    let tb = bitcast<u32>(wb.z);
    let sb = cell_atoms[kb];
    let ctr = vec4<u32>(step, b, 0u, 0u);
    let flip = philox(ctr, vec2<u32>(P.kxk0, P.kxk1)).x < 0x80000000u;   // u53 < 1/2 <=> w0 < 2^31
    let wacc = philox(ctr, vec2<u32>(P.kxa0, P.kxa1));
    let o = P.rl_rec + t * RS;
    rrec[o + R_KEY] = philox(ctr, vec2<u32>(P.kxo0, P.kxo1)).x;
    rrec[o + R_B] = b;
    rrec[o + R_KB] = kb;
    rrec[o + R_SB] = sb;
    rrec[o + R_ACC0] = wacc.x;
    rrec[o + R_ACC1] = wacc.y;
    rrec[o + R_TB] = tb;
    rrec[o + R_P] = NONE;
    var n = 0u;
    if (flip) {
        if (P.t_light > 0.0) {
            // §6.7 light (ADR-0024, spec v0.6): Flip accepted at the uniform T_L, heat on the light line
            rrec[o + R_T] = bitcast<u32>(P.t_light);
            rrec[o + R_CLS] = P.light_slot;
        } else {
            let tc = temp_class(xb);
            rrec[o + R_T] = bitcast<u32>(tc.x);
            rrec[o + R_CLS] = u32(tc.y);
        }
    } else {
        // N_b: atoms j != b with r_bj < r_react, bonded included, sorted by id (§6.2 list, R3)
        let rr2 = P.r_react * P.r_react;
        var nbl: array<vec2<u32>, NB_MAX>;   // (id, index into sorted)
        let cb = cell_index(xb);
        for (var v = 0u; v < n_stencil(); v++) {
            let cc = stencil_cell(cb, v);
            for (var k = cell_start[cc]; k < cell_start[cc + 1u]; k++) {
                let w = sorted[k];
                let j = bitcast<u32>(w.w);
                let dx = minimg(w.x - xb.x);
                let dy = minimg(w.y - xb.y);
                if (j != b && dx * dx + dy * dy < rr2) {
                    if (n >= NB_MAX) {
                        atomicAdd(&rxn[RX_ERR], 1u);
                        continue;
                    }
                    var z = n;
                    while (z > 0u && nbl[z - 1u].x > j) {
                        nbl[z] = nbl[z - 1u];
                        z--;
                    }
                    nbl[z] = vec2<u32>(j, k);
                    n++;
                }
            }
        }
        if (n > 0u) {
            let pw = philox(ctr, vec2<u32>(P.kxq0, P.kxq1)).x;
            let kp = nbl[pick(pw, n)].y;
            let wp = sorted[kp];
            let xp = vec2<f32>(wp.x, wp.y);
            let p = bitcast<u32>(wp.w);
            let tp = bitcast<u32>(wp.z);
            let r = dist(xb, xp);
            rrec[o + R_P] = p;
            rrec[o + R_SP] = cell_atoms[kp];
            rrec[o + R_KP] = kp;
            rrec[o + R_TP] = tp;
            rrec[o + R_R] = bitcast<u32>(r);
            rrec[o + R_DELTA] = bitcast<u32>(form_delta(r, tb, tp));
            rrec[o + R_G] = bitcast<u32>(max(0.0, P.gx - catalysis_max(b, p, xb, xp, tb, tp)));
            let tc = temp_class(pair_midpoint(b, p, xb, xp));
            rrec[o + R_T] = bitcast<u32>(tc.x);
            rrec[o + R_CLS] = u32(tc.y);
        }
    }
    rrec[o + R_FLAGS] = select(0u, 1u, flip) | (min(n, 0xffffu) << 16u);
    let rc = rcell_coord(xb.y) * P.nc_r + rcell_coord(xb.x);
    let q = atomicAdd(&rxn[P.xl_base + 1u + rc], 1u);
    if (q < P.rcap) {
        atomicStore(&rxn[P.xl_list + rc * P.rcap + q], t);
    } else {
        atomicAdd(&rxn[RX_ERR], 1u);
    }
}

// One thread per reaction cell of colour class COLOUR: the cell's excitation attempts in
// (XORDER, id) order, applied sequentially (§6.7, null rule, §6.4 acceptance).
var<workgroup> xt_tot: array<atomic<u32>, 9>;

@compute @workgroup_size(WG)
fn k_xreact(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
            @builtin(local_invocation_id) lid: vec3<u32>) {
    let t = linear_wg(wid, nwg) * WG + lid.x;
    let m = P.ncol;
    let ox = COLOUR % m;
    let oy = COLOUR / m;
    let nx = (P.nc_r - ox + m - 1u) / m;
    let ny = (P.nc_r - oy + m - 1u) / m;
    var tot: array<u32, 9>;
    for (var q = 0u; q < N_XTOT; q++) {
        tot[q] = 0u;
    }
    if (lid.x < N_XTOT) {
        atomicStore(&xt_tot[lid.x], 0u);
    }
    workgroupBarrier();
    var cnt = 0u;
    var rc = 0u;
    if (t < nx * ny) {
        rc = (oy + m * (t / nx)) * P.nc_r + ox + m * (t % nx);
        let c0 = atomicLoad(&rxn[P.xl_base + 1u + rc]);
        cnt = min(c0, P.rcap);
        if (c0 > 0u) {
            atomicStore(&rxn[P.xl_base + 1u + rc], 0u);
        }
    }
    let lb = P.xl_list + rc * P.rcap;
    for (var q = 1u; q < cnt; q++) {
        let r = atomicLoad(&rxn[lb + q]);
        let key = rrec[P.rl_rec + r * RS + R_KEY];
        let id_ = rrec[P.rl_rec + r * RS + R_B];
        var z = q;
        loop {
            if (z == 0u) {
                break;
            }
            let r2 = atomicLoad(&rxn[lb + z - 1u]);
            let key2 = rrec[P.rl_rec + r2 * RS + R_KEY];
            let id2 = rrec[P.rl_rec + r2 * RS + R_B];
            if (key2 < key || (key2 == key && id2 < id_)) {
                break;
            }
            atomicStore(&rxn[lb + z], r2);
            z--;
        }
        atomicStore(&rxn[lb + z], r);
    }
    var err = 0u;
    var qacc: array<vec2<u32>, 4>;
    for (var q = 0u; q < 4u; q++) {
        qacc[q] = vec2<u32>(0u, 0u);
    }
    var sacc = vec2<u32>(0u, 0u);
    var uacc = vec2<u32>(0u, 0u);
    for (var pi = 0u; pi < cnt; pi++) {
        let o = P.rl_rec + atomicLoad(&rxn[lb + pi]) * RS;
        let b = rrec[o + R_B];
        let sb = rrec[o + R_SB];
        let flags = rrec[o + R_FLAGS];
        let wacc = vec4<u32>(rrec[o + R_ACC0], rrec[o + R_ACC1], 0u, 0u);
        let tb = rrec[o + R_TB];
        let T = bitcast<f32>(rrec[o + R_T]);
        let cls = min(rrec[o + R_CLS], MAX_CLASSES - 1u);
        let es = tables[OFF_ESTAR + tb];
        let qes = fix(es);
        let eb = xs[b];
        tot[X_ATTEMPTS]++;
        if ((flags & 1u) != 0u) {
            // ---------------- Flip: e_b -> 1 − e_b, ΔE = ±E*, G‡ = G_x (not catalysed), T(x_b)
            // (light on: T = T_L and cls = the light slot, set by k_x_prep; Σ_env gains −ΔE/T_L)
            tot[X_FLIP_PROP]++;
            let up = eb == 0u;
            var dE = es;
            var du = qes;
            if (!up) {
                dE = -es;
                du = neg64(qes);
            }
            if (u53_lt(wacc, exp(-(max(0.0, dE) + P.gx) / T))) {
                xs[b] = select(0u, 1u, up);
                if (up) {
                    x_ev_inc(N_XTOT + 2u * tb);
                    tot[X_FLIP_UP]++;
                } else {
                    x_ev_inc(N_XTOT + 2u * tb + 1u);
                    tot[X_FLIP_DOWN]++;
                }
                let wb = sorted[rrec[o + R_KB]];
                xhist_event(select(1u, 0u, up), vec2<f32>(wb.x, wb.y), du, du, 0u);
                qacc[cls] = add64(qacc[cls], du);
                uacc = add64(uacc, du);
                sacc = add64(sacc, fix(-dE / T));
                err = err + fix_bad(-dE / T);
            } else {
                tot[X_REJECT]++;
            }
            continue;
        }
        // ---------------- Coupled Form (b excited) / Break (b ground) with j ∈ N_b
        tot[X_COUP_PROP]++;
        let n = flags >> 16u;
        if (n == 0u) {
            tot[X_INVALID]++;
            continue;
        }
        let p = rrec[o + R_P];
        let sp = rrec[o + R_SP];
        let tp = rrec[o + R_TP];
        let rowb = bonds[sb];
        let bonded = is_bonded(rowb, p);
        if (bonded == (eb != 0u)) {
            tot[X_INVALID]++;                 // null rule: bonded and excited, or free and ground
            continue;
        }
        if (!bonded && (degree(rowb) >= valence(tb) || degree(bonds[sp]) >= valence(tp))) {
            tot[X_INVALID]++;
            continue;
        }
        let delta = bitcast<f32>(rrec[o + R_DELTA]);
        var dE = delta - es;                  // Form b–j, b's E* paid into it
        var des = neg64(qes);
        if (bonded) {
            dE = es - delta;                  // Break b–j, b excited
            des = qes;
        }
        let G = bitcast<f32>(rrec[o + R_G]);
        if (u53_lt(wacc, exp(-(max(0.0, dE) + G) / T))) {
            let r = bitcast<f32>(rrec[o + R_R]);
            let pr = (tb * P.k + tp) * P.nbins + rbin(r);
            let kk = P.k * P.k * P.nbins;
            if (bonded) {
                row_remove(sb, i32(p));
                row_remove(sp, i32(b));
                xs[b] = 1u;
                x_ev_inc(N_XTOT + 2u * P.k + kk + pr);
                tot[X_CBREAK]++;
            } else {
                let ok1 = row_add(sb, i32(p), i32(sp));
                let ok2 = row_add(sp, i32(b), i32(sb));
                if (!ok1 || !ok2) {
                    err++;
                }
                xs[b] = 0u;
                x_ev_inc(N_XTOT + 2u * P.k + pr);
                tot[X_CFORM]++;
            }
            let wb = sorted[rrec[o + R_KB]];
            let wp = sorted[rrec[o + R_KP]];
            let xb = vec2<f32>(wb.x, wb.y);
            let xp = vec2<f32>(wp.x, wp.y);
            var bad = 0u;
            let du = add64(patch_pair(sb, sp, xb, xp, tb, tp, !bonded, &bad), des);
            xhist_event(select(2u, 3u, bonded), pair_midpoint(b, p, xb, xp), des, du, h_pair(tb, tp));
            qacc[cls] = add64(qacc[cls], du);
            uacc = add64(uacc, du);
            sacc = add64(sacc, fix(-dE / T));
            err = err + bad + fix_bad(-dE / T);
        } else {
            tot[X_REJECT]++;
        }
    }
    for (var q = 0u; q < 4u; q++) {
        rx_add64(RX_Q + 2u * q, qacc[q]);
    }
    rx_add64(RX_S, sacc);
    rx_add64(RX_DU, uacc);
    if (err > 0u) {
        atomicAdd(&rxn[RX_ERR], err);
    }
    for (var q = 0u; q < N_XTOT; q++) {
        if (tot[q] != 0u) {
            atomicAdd(&xt_tot[q], tot[q]);
        }
    }
    workgroupBarrier();
    if (lid.x < N_XTOT) {
        let v = atomicLoad(&xt_tot[lid.x]);
        if (v != 0u) {
            rx_add64(P.xev + 2u * lid.x, vec2<u32>(v, 0u));
        }
    }
}

// ------------------------------------------------------------------ kernels: slot reorder (locality)
// Run right after a step: cell_atoms (sorted by cell, then id) defines the new slot order.
// Gathers the current state (cur) into the other ping-pong buffers (new) and the slot-indexed
// constants into tmp_*; the host then copies tmp_* back and flips the parity.
@compute @workgroup_size(WG)
fn k_reorder_gather(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                    @builtin(local_invocation_id) lid: vec3<u32>) {
    let k = linear_wg(wid, nwg) * WG + lid.x;
    if (k >= P.n) {
        return;
    }
    let old = cell_atoms[k];
    pos_new[k] = pos_cur[old];
    f_new[k] = f_cur[old];
    e_new[k] = e_cur[old];
    tmp_types[k] = types[old];
    tmp_bonds[k] = bonds[old];
    let a = id[old];
    tmp_types[P.n + k] = a;
    slot_of[a] = k;
}

// After the copy-back: partner slots from partner ids.
@compute @workgroup_size(WG)
fn k_reorder_bonds(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                   @builtin(local_invocation_id) lid: vec3<u32>) {
    let k = linear_wg(wid, nwg) * WG + lid.x;
    if (k >= P.n) {
        return;
    }
    let row = bonds[k];
    var out = vec4<i32>(-1, -1, -1, -1);
    for (var r = 0u; r < 4u; r++) {
        if (row[r] >= 0) {
            out[r] = i32(slot_of[u32(row[r])]);
        }
    }
    bslot[k] = out;
}

// ------------------------------------------------------------------ test kernel (Philox, normals)
// Input: test_io[6m .. 6m+6] = (k0, k1, c0, c1, c2, c3) for m < P.n.
// Output at base 6 * P.n + 8m: 4 Philox words, u24(w0), u24(w2) (f32 bits), normals2 (2 × f32 bits).
@compute @workgroup_size(WG)
fn k_test_philox(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                 @builtin(local_invocation_id) lid: vec3<u32>) {
    let m = linear_wg(wid, nwg) * WG + lid.x;
    if (m >= P.n) {
        return;
    }
    let a = 6u * m;
    let key = vec2<u32>(test_io[a], test_io[a + 1u]);
    let ctr = vec4<u32>(test_io[a + 2u], test_io[a + 3u], test_io[a + 4u], test_io[a + 5u]);
    let w = philox(ctr, key);
    let o = 6u * P.n + 8u * m;
    test_io[o] = w.x;
    test_io[o + 1u] = w.y;
    test_io[o + 2u] = w.z;
    test_io[o + 3u] = w.w;
    test_io[o + 4u] = bitcast<u32>(u24(w.x));
    test_io[o + 5u] = bitcast<u32>(u24(w.z));
    let z = normals2(key, ctr.x, ctr.y, ctr.z);
    test_io[o + 6u] = bitcast<u32>(z.x);
    test_io[o + 7u] = bitcast<u32>(z.y);
}

// Fixed-point conversion test: test_io[m] (f32 bits) -> (lo, hi, bad) at 3m + P.n.
@compute @workgroup_size(WG)
fn k_test_fix(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
              @builtin(local_invocation_id) lid: vec3<u32>) {
    let m = linear_wg(wid, nwg) * WG + lid.x;
    if (m >= P.n) {
        return;
    }
    let x = bitcast<f32>(test_io[m]);
    let q = fix(x);
    let o = P.n + 3u * m;
    test_io[o] = q.x;
    test_io[o + 1u] = q.y;
    test_io[o + 2u] = fix_bad(x);
}

// §6.3 barrier test (ADR-0023): test_io[5m .. 5m+5] = (kind | t_c << 8, Λ1 bits, Λ2 bits, t_a, t_b) for
// m < P.n; kind 0 = Form/Break of (t_a, t_b) with Λ1, kind 1 = Swap (t_a, t_b, t_c) with Λab = Λ1,
// Λbc = Λ2. Output: G‡ (f32 bits) at 5 * P.n + m.
@compute @workgroup_size(WG)
fn k_test_barrier(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>,
                  @builtin(local_invocation_id) lid: vec3<u32>) {
    let m = linear_wg(wid, nwg) * WG + lid.x;
    if (m >= P.n) {
        return;
    }
    let a = 5u * m;
    let kind = test_io[a] & 0xffu;
    let tc = test_io[a] >> 8u;
    let l1 = bitcast<f32>(test_io[a + 1u]);
    let l2 = bitcast<f32>(test_io[a + 2u]);
    let ta = test_io[a + 3u];
    let tb = test_io[a + 4u];
    var g = 0.0;
    if (kind == 0u) {
        g = pair_barrier(l1, ta, tb);
    } else {
        g = swap_barrier(l1, l2, ta, tb, tc);
    }
    test_io[5u * P.n + m] = bitcast<u32>(g);
}
