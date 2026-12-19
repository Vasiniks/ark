// ARK engine, phase 1 (motion only). Spec v0.2.2.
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
//   k_finish_*    sum of the workgroup partials into the running ledger; step += 1
//
// No floating-point atomics anywhere (§10.5). The only atomics are u32 counters
// for cell binning, whose results are made order-independent by k_sort.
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
const OFF_EPS: u32 = 0u;      // tables layout (f32): eps[8][8], B[8][8], vents[16][4], vent_class[16]
const OFF_B: u32 = 64u;
const OFF_VENT: u32 = 128u;
const OFF_VCLASS: u32 = 192u;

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
    pad0: u32,
    pad1: u32,
    pad2: u32,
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
@group(0) @binding(24) var<storage, read_write> tmp_types: array<u32>;
@group(0) @binding(25) var<storage, read_write> tmp_id: array<u32>;
@group(0) @binding(26) var<storage, read_write> slot_of: array<u32>;         // slot of atom id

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
    for (var v = 0u; v < P.nvents; v++) {
        let o = OFF_VENT + 4u * v;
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
        cls = tables[OFF_VCLASS + u32(bestv)];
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
    if (lid == 0u && inc) {
        let s0 = ctrl[0] + 1u;
        ctrl[0] = s0;
        if (s0 == 0u) {
            ctrl[1] = ctrl[1] + 1u;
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
    tmp_id[k] = a;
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
