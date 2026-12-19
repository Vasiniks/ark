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
pub fn total_energy_f64(st: &State, pos: &[[f64; 2]]) -> f64 {
    let ph = &st.meta.physics;
    let l = st.meta.l;
    let (a, rc, sigma, ks, r0) = (ph.a, ph.r_c, ph.sigma, ph.k_s, ph.r0);
    let cut = ph.r_c.max(ph.r_react).max(ph.r_cat);
    let cl = CellList::build(pos, l, cut);
    let mut unb = 0.0;
    let mut ub = 0.0;
    for i in 0..pos.len() {
        let ti = st.types[i] as usize;
        let row = st.bonds[i];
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

pub fn to_f64(pos: &[[f32; 2]]) -> Vec<[f64; 2]> {
    pos.iter().map(|p| [p[0] as f64, p[1] as f64]).collect()
}
