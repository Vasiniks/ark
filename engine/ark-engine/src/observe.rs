//! CPU-side observation and checks (read-only on state, law 6 / §11.4).
//! Float64 reference computations used for validation and for metrics columns.

use crate::state::State;

pub fn min_image(d: f64, l: f64) -> f64 {
    let h = 0.5 * l;
    if d > h {
        d - l
    } else if d < -h {
        d + l
    } else {
        d
    }
}

/// Simple CPU cell list (same convention as the oracle: nc = floor(L/cut), < 3 → 1).
pub struct CellList {
    pub nc: usize,
    pub start: Vec<usize>,
    pub atoms: Vec<usize>,
    pub cell_of: Vec<usize>,
}

impl CellList {
    pub fn build(pos: &[[f64; 2]], l: f64, cut: f64) -> CellList {
        let mut nc = (l / cut).floor() as usize;
        if nc < 3 {
            nc = 1;
        }
        let cs = l / nc as f64;
        let n = pos.len();
        let cell_of: Vec<usize> = pos
            .iter()
            .map(|p| {
                let cx = ((p[0] / cs) as usize).min(nc - 1);
                let cy = ((p[1] / cs) as usize).min(nc - 1);
                cy * nc + cx
            })
            .collect();
        let mut start = vec![0usize; nc * nc + 1];
        for &c in &cell_of {
            start[c + 1] += 1;
        }
        for c in 0..nc * nc {
            start[c + 1] += start[c];
        }
        let mut fill = start.clone();
        let mut atoms = vec![0usize; n];
        for (i, &c) in cell_of.iter().enumerate() {
            atoms[fill[c]] = i;
            fill[c] += 1;
        }
        CellList { nc, start, atoms, cell_of }
    }

    pub fn stencil(&self, c: usize) -> Vec<usize> {
        if self.nc < 3 {
            return vec![0];
        }
        let nc = self.nc;
        let (cx, cy) = (c % nc, c / nc);
        (0..9)
            .map(|v| {
                let ox = (v % 3 + nc - 1) % nc;
                let oy = (v / 3 + nc - 1) % nc;
                ((cy + oy) % nc) * nc + (cx + ox) % nc
            })
            .collect()
    }
}

/// §11.2 maximum over atoms of the number of other atoms within `rad`.
pub fn max_local_density(pos: &[[f64; 2]], l: f64, rad: f64) -> usize {
    let cl = CellList::build(pos, l, rad.max(2.0));
    let r2 = rad * rad;
    let mut best = 0;
    for i in 0..pos.len() {
        let mut cnt = 0;
        for cc in cl.stencil(cl.cell_of[i]) {
            for &j in &cl.atoms[cl.start[cc]..cl.start[cc + 1]] {
                if j == i {
                    continue;
                }
                let dx = min_image(pos[j][0] - pos[i][0], l);
                let dy = min_image(pos[j][1] - pos[i][1], l);
                if dx * dx + dy * dy < r2 {
                    cnt += 1;
                }
            }
        }
        best = best.max(cnt);
    }
    best
}

/// §4 total energy in float64 (pairs i < j, then bonds), the oracle's
/// `total_energy`, for an independent check of the GPU ledger.
pub fn total_energy_f64(st: &State, pos: &[[f64; 2]], bonds: &[[i32; 4]]) -> f64 {
    let ph = &st.meta.physics;
    let l = st.meta.l;
    let (a, rc, sigma, ks, r0) = (ph.a, ph.r_c, ph.sigma, ph.k_s, ph.r0);
    let cut = ph.r_c.max(ph.r_react).max(ph.r_cat);
    let cl = CellList::build(pos, l, cut);
    let mut unb = 0.0;
    let mut ub = 0.0;
    for i in 0..pos.len() {
        let ti = st.types[i] as usize;
        let row = bonds[i];
        for cc in cl.stencil(cl.cell_of[i]) {
            for &j in &cl.atoms[cl.start[cc]..cl.start[cc + 1]] {
                if j <= i || row.contains(&(j as i32)) {
                    continue;
                }
                let dx = min_image(pos[i][0] - pos[j][0], l);
                let dy = min_image(pos[i][1] - pos[j][1], l);
                let r2 = dx * dx + dy * dy;
                if r2 >= rc * rc {
                    continue;
                }
                let r = r2.sqrt();
                let eps = st.meta.eps[ti][st.types[j] as usize];
                unb += if r < sigma {
                    let t = 1.0 - r / sigma;
                    0.5 * a * t * t - eps
                } else {
                    let q = (r - sigma) / (rc - sigma);
                    let g = 1.0 - q * q;
                    -eps * g * g
                };
            }
        }
        for &j in row.iter() {
            if j < 0 {
                break;
            }
            let j = j as usize;
            if j <= i {
                continue;
            }
            let dx = min_image(pos[i][0] - pos[j][0], l);
            let dy = min_image(pos[i][1] - pos[j][1], l);
            let d = (dx * dx + dy * dy).sqrt() - r0;
            ub += st.meta.b[ti][st.types[j] as usize] + 0.5 * ks * d * d;
        }
    }
    unb + ub
}

/// §4.4 (ADR-0022, spec v0.3-draft) Σ_i e_i E*_{t_i} in float64, index order (oracle
/// excitation.excited_energy). U_total = total_energy_f64 + this.
pub fn excited_energy_f64(types: &[u32], exc: &[u8], estar: &[f64]) -> f64 {
    let mut s = 0.0;
    for (i, &e) in exc.iter().enumerate() {
        if e != 0 {
            s += estar[types[i] as usize];
        }
    }
    s
}

pub fn to_f64(pos: &[[f32; 2]]) -> Vec<[f64; 2]> {
    pos.iter().map(|p| [p[0] as f64, p[1] as f64]).collect()
}

// ------------------------------------------------------------------ §11.1 molecules

fn splitmix(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E3779B97F4A7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

/// Union-find; comp[i] = smallest atom index of i's molecule (oracle observe.components).
pub fn components(bonds: &[[i32; 4]]) -> Vec<usize> {
    let n = bonds.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut a: usize) -> usize {
        while p[a] != a {
            p[a] = p[p[a]];
            a = p[a];
        }
        a
    }
    for i in 0..n {
        for &j in &bonds[i] {
            if j < 0 {
                break;
            }
            let a = root(&mut parent, i);
            let b = root(&mut parent, j as usize);
            if a != b {
                if a < b {
                    parent[b] = a;
                } else {
                    parent[a] = b;
                }
            }
        }
    }
    (0..n).map(|i| root(&mut parent, i)).collect()
}

/// Per-atom WL labels for iterations 0..=iters (oracle observe.wl_labels).
pub fn wl_labels(types: &[u32], bonds: &[[i32; 4]], iters: usize) -> Vec<Vec<u64>> {
    let n = types.len();
    let mut lab = vec![vec![0u64; n]; iters + 1];
    for i in 0..n {
        lab[0][i] = splitmix(types[i] as u64 + 1);
    }
    for it in 1..=iters {
        for i in 0..n {
            let mut nb: Vec<u64> = bonds[i].iter().take_while(|&&j| j >= 0).map(|&j| lab[it - 1][j as usize]).collect();
            nb.sort_unstable();
            let mut h = splitmix(lab[it - 1][i]);
            for x in nb {
                h = splitmix(h ^ x);
            }
            lab[it][i] = h;
        }
    }
    lab
}

/// §11.2 structural observables, with the oracle's definitions (observe.summary):
/// n_molecules and n_distinct count molecules of size ≥ 2.
#[derive(Clone, Debug, Default)]
pub struct MolStats {
    pub n_bonds: u64,
    pub n_molecules: u64,
    pub n_distinct: u64,
    pub largest: u64,
    pub n_free: u64,
    /// size_hist[s] = number of molecules of size s (monomers included)
    pub size_hist: Vec<u64>,
    /// bonds by unordered type pair, [K][K] upper triangle (a ≤ b), flattened
    pub bonds_by_pair: Vec<u64>,
}

impl MolStats {
    pub fn observables(&self) -> crate::state::Observables {
        crate::state::Observables {
            n_bonds: self.n_bonds as i64,
            n_molecules: self.n_molecules as i64,
            n_distinct: self.n_distinct as i64,
            largest_molecule: self.largest as i64,
            n_free_atoms: self.n_free as i64,
        }
    }
}

pub fn molecule_stats(types: &[u32], bonds: &[[i32; 4]], k: usize) -> MolStats {
    let n = types.len();
    let comp = components(bonds);
    let lab = wl_labels(types, bonds, 3);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (comp[i], i));
    let mut st = MolStats { bonds_by_pair: vec![0; k * k], ..Default::default() };
    let mut hashes = std::collections::HashSet::new();
    let mut a = 0;
    while a < n {
        let r = comp[order[a]];
        let mut e = a;
        while e < n && comp[order[e]] == r {
            e += 1;
        }
        let size = e - a;
        if st.size_hist.len() <= size {
            st.size_hist.resize(size + 1, 0);
        }
        st.size_hist[size] += 1;
        st.largest = st.largest.max(size as u64);
        if size == 1 {
            st.n_free += 1;
        } else {
            st.n_molecules += 1;
            let mut flat: Vec<u64> = Vec::with_capacity(size * 4);
            for &i in &order[a..e] {
                for l in &lab {
                    flat.push(l[i]);
                }
            }
            flat.sort_unstable();
            let mut h = splitmix(size as u64);
            for x in flat {
                h = splitmix(h ^ x);
            }
            hashes.insert(h);
        }
        a = e;
    }
    st.n_distinct = hashes.len() as u64;
    for i in 0..n {
        for &j in &bonds[i] {
            if j < 0 {
                break;
            }
            let j = j as usize;
            if i < j {
                let (ta, tb) = (types[i] as usize, types[j] as usize);
                st.bonds_by_pair[ta.min(tb) * k + ta.max(tb)] += 1;
                st.n_bonds += 1;
            }
        }
    }
    st
}

/// exp-001 check-3 sampler (oracle observe.pair_bond_histogram): for pairs with
/// r < r_react where neither atom is bonded to a third atom, counts of bonded and
/// unbonded pairs and Σ of the Boltzmann prediction 1/(1 + exp(U_b − U_nb)) (kT = 1)
/// per r-bin of width 0.1.
pub fn pair_bond_histogram(st: &State, pos: &[[f64; 2]], bonds: &[[i32; 4]], nbins: usize) -> [Vec<f64>; 3] {
    let ph = &st.meta.physics;
    let l = st.meta.l;
    let cl = CellList::build(pos, l, 2.0);
    let mut out = [vec![0.0; nbins], vec![0.0; nbins], vec![0.0; nbins]];
    let deg = |i: usize| bonds[i].iter().filter(|&&j| j >= 0).count();
    for i in 0..pos.len() {
        let di = deg(i);
        if di > 1 {
            continue;
        }
        for cc in cl.stencil(cl.cell_of[i]) {
            for &j in &cl.atoms[cl.start[cc]..cl.start[cc + 1]] {
                if j <= i {
                    continue;
                }
                let dx = min_image(pos[j][0] - pos[i][0], l);
                let dy = min_image(pos[j][1] - pos[i][1], l);
                let r = (dx * dx + dy * dy).sqrt();
                if r >= ph.r_react {
                    continue;
                }
                let dj = deg(j);
                let bij = bonds[i].contains(&(j as i32));
                if bij {
                    if di != 1 || dj != 1 {
                        continue;
                    }
                } else if di != 0 || dj != 0 {
                    continue;
                }
                let (ti, tj) = (st.types[i] as usize, st.types[j] as usize);
                let du = u_b_f64(st, r, ti, tj) - u_nb_f64(st, r, ti, tj);
                let b = ((r / 0.1) as usize).min(nbins - 1);
                out[if bij { 0 } else { 1 }][b] += 1.0;
                out[2][b] += 1.0 / (1.0 + du.exp());
            }
        }
    }
    out
}

pub fn u_nb_f64(st: &State, r: f64, ti: usize, tj: usize) -> f64 {
    let ph = &st.meta.physics;
    let eps = st.meta.eps[ti][tj];
    if r < ph.sigma {
        let t = 1.0 - r / ph.sigma;
        0.5 * ph.a * t * t - eps
    } else if r < ph.r_c {
        let q = (r - ph.sigma) / (ph.r_c - ph.sigma);
        let g = 1.0 - q * q;
        -eps * g * g
    } else {
        0.0
    }
}

pub fn u_b_f64(st: &State, r: f64, ti: usize, tj: usize) -> f64 {
    let ph = &st.meta.physics;
    let d = r - ph.r0;
    st.meta.b[ti][tj] + 0.5 * ph.k_s * d * d
}

/// §2.3/§2.4 bond-table consistency, as the oracle's ledger.bonds_consistent: symmetric,
/// no self-bonds or duplicates, valence respected, rows ascending with −1 padding.
pub fn bonds_consistent(bonds: &[[i32; 4]], types: &[u32], valence: &[i64]) -> std::result::Result<(), String> {
    let n = bonds.len();
    for i in 0..n {
        let row = bonds[i];
        let d = row.iter().take_while(|&&j| j >= 0).count();
        if row[d..].iter().any(|&j| j != -1) {
            return Err(format!("row {i} not compact"));
        }
        if d as i64 > valence[types[i] as usize] {
            return Err(format!("valence exceeded at atom {i}"));
        }
        for q in 0..d {
            let j = row[q];
            if q > 0 && j <= row[q - 1] {
                return Err(format!("row {i} not strictly ascending (duplicate?)"));
            }
            if j as usize == i {
                return Err(format!("self bond at {i}"));
            }
            if j as usize >= n || !bonds[j as usize].contains(&(i as i32)) {
                return Err(format!("asymmetric bond {i}-{j}"));
            }
        }
    }
    Ok(())
}

/// exp-010b radially binned state (observation only, law 6): for every atom, the torus
/// distance r of its position to the nearest vent centre (ties: lower index), bin =
/// floor(r / width) clamped to the last bin (the same binning as the GPU event histogram).
/// Sums over the samples added, each indexed [vent][type][bin]:
///   atoms  — atom count;
///   deg    — Σ bond count k_i (saturation = deg / (atoms · valence));
///   ebond  — Σ over the atom's bonds of B[t_i][t_j] (mean bond energy per bond = ebond / deg);
///   exc    — excited-atom count (ADR-0022 e ≠ 0; filled by `add_excited` at the same samples, exp-012b).
#[derive(Clone, Debug)]
pub struct RadialProfile {
    pub nv: usize,
    pub k: usize,
    pub nd: usize,
    pub width: f64,
    pub samples: u64,
    pub atoms: Vec<u64>,
    pub deg: Vec<u64>,
    pub ebond: Vec<f64>,
    pub exc: Vec<u64>,
}

impl RadialProfile {
    pub fn new(nv: usize, k: usize, nd: usize, width: f64) -> RadialProfile {
        let n = nv.max(1) * k * nd;
        RadialProfile {
            nv: nv.max(1),
            k,
            nd,
            width,
            samples: 0,
            atoms: vec![0; n],
            deg: vec![0; n],
            ebond: vec![0.0; n],
            exc: vec![0; n],
        }
    }

    pub fn clear(&mut self) {
        self.samples = 0;
        self.atoms.iter_mut().for_each(|x| *x = 0);
        self.deg.iter_mut().for_each(|x| *x = 0);
        self.ebond.iter_mut().for_each(|x| *x = 0.0);
        self.exc.iter_mut().for_each(|x| *x = 0);
    }

    /// (bin, vent) of a point.
    pub fn bin(&self, p: [f64; 2], vents: &[[f64; 4]], l: f64) -> (usize, usize) {
        if vents.is_empty() {
            return (self.nd - 1, 0);
        }
        let mut best = f64::INFINITY;
        let mut bv = 0;
        for (v, c) in vents.iter().enumerate() {
            let dx = min_image(p[0] - c[0], l);
            let dy = min_image(p[1] - c[1], l);
            let d2 = dx * dx + dy * dy;
            if d2 < best {
                best = d2;
                bv = v;
            }
        }
        (((best.sqrt() / self.width) as usize).min(self.nd - 1), bv)
    }

    /// Add one sample (positions and bonds indexed by atom id).
    pub fn add(&mut self, pos: &[[f32; 2]], types: &[u32], bonds: &[[i32; 4]], b: &[Vec<f64>], vents: &[[f64; 4]], l: f64) {
        for (i, p) in pos.iter().enumerate() {
            let (bin, v) = self.bin([p[0] as f64, p[1] as f64], vents, l);
            let t = types[i] as usize;
            let idx = (v * self.k + t) * self.nd + bin;
            self.atoms[idx] += 1;
            for &j in bonds[i].iter().take_while(|&&j| j >= 0) {
                self.deg[idx] += 1;
                self.ebond[idx] += b[t][types[j as usize] as usize];
            }
        }
        self.samples += 1;
    }

    /// The excited atoms of the sample just added with `add` (same positions; e indexed by atom
    /// id). Does not count a new sample.
    pub fn add_excited(&mut self, pos: &[[f32; 2]], types: &[u32], e: &[u8], vents: &[[f64; 4]], l: f64) {
        for (i, p) in pos.iter().enumerate() {
            if e[i] != 0 {
                let (bin, v) = self.bin([p[0] as f64, p[1] as f64], vents, l);
                self.exc[(v * self.k + types[i] as usize) * self.nd + bin] += 1;
            }
        }
    }
}
