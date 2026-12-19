//! Oracle-compatible state files ("ark-export-v1", written by
//! engine/tools/export_oracle_state.py; format documented in engine/tools/ark_export.py).

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Physics {
    pub sigma: f64,
    pub mu: f64,
    #[serde(rename = "T0")]
    pub t0: f64,
    #[serde(rename = "A")]
    pub a: f64,
    pub r_c: f64,
    pub eps0: f64,
    #[serde(rename = "B1")]
    pub b1: f64,
    pub k_s: f64,
    pub r0: f64,
    pub r_react: f64,
    pub r_cat: f64,
    /// §6.2 attempt rate per atom per unit time (v0.2.3, ADR-0015). Exports from v0.2.2
    /// have no k_att; the default 100/τ gives their p_att = 0.1 at Δt = 0.001.
    #[serde(default = "k_att_default")]
    pub k_att: f64,
    /// v0.2.2 exports store the derived p_att; v0.2.3 derives it (see `Meta::attempt`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub p_att: Option<f64>,
    pub dt: f64,
    pub density: f64,
    pub hot_threshold: f64,
    pub ledger_rtol: f64,
    #[serde(flatten)]
    pub other: serde_json::Map<String, serde_json::Value>,
}

/// §6.2 default attempt rate k_att (per τ), spec v0.2.3.
pub const K_ATT_DEFAULT: f64 = 100.0;
/// §6.2: the physical attempt probability p_att = k_att·Δt must not exceed this.
pub const P_ATT_MAX: f64 = 0.2;

fn k_att_default() -> f64 {
    K_ATT_DEFAULT
}

/// The resolved §6.2 attempt probability of a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Attempt {
    pub k_att: f64,
    /// p_att used by the PROPOSE coin.
    pub p_att: f64,
    /// true if p_att is an explicit override (tests and controls, still ≤ 0.2), not k_att·Δt.
    pub test_override: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Observables {
    pub n_bonds: i64,
    pub n_molecules: i64,
    pub n_distinct: i64,
    pub largest_molecule: i64,
    pub n_free_atoms: i64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Meta {
    pub format: String,
    pub spec_version: String,
    pub n: usize,
    pub l: f64,
    pub k: usize,
    pub step: u64,
    pub run_seed: u64,
    pub chem_seed: u64,
    pub chemistry: serde_json::Value,
    pub integrator: String,
    pub physics: Physics,
    pub eps: Vec<Vec<f64>>,
    pub b: Vec<Vec<f64>>,
    /// §3.4 catalysis table lam[c][a][b] (needed for reactions).
    #[serde(default)]
    pub lam: Vec<Vec<Vec<f64>>>,
    pub valence: Vec<i64>,
    pub type_counts: Vec<i64>,
    pub vents_cfg: serde_json::Value,
    pub vents: Vec<[f64; 4]>,
    pub vent_class: Vec<i64>,
    pub class_t: Vec<f64>,
    pub class_names: Vec<String>,
    pub move_key: [u32; 2],
    pub observables: Observables,
    #[serde(default)]
    pub has_forces: bool,
    #[serde(default)]
    pub u_total: Option<f64>,
    #[serde(default)]
    pub traj: Vec<serde_json::Value>,
    #[serde(flatten)]
    pub other: serde_json::Map<String, serde_json::Value>,
}

#[derive(Clone, Debug)]
pub struct State {
    pub dir: PathBuf,
    pub meta: Meta,
    pub pos: Vec<[f64; 2]>,
    pub types: Vec<u32>,
    pub bonds: Vec<[i32; 4]>,
}

fn read_f64(p: &Path) -> Result<Vec<f64>> {
    let b = fs::read(p).with_context(|| format!("reading {}", p.display()))?;
    Ok(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}

fn read_i32(p: &Path) -> Result<Vec<i32>> {
    let b = fs::read(p).with_context(|| format!("reading {}", p.display()))?;
    Ok(b.chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap())).collect())
}

pub fn pairs(v: Vec<f64>) -> Vec<[f64; 2]> {
    v.chunks_exact(2).map(|c| [c[0], c[1]]).collect()
}

impl Meta {
    /// Oracle RunConfig physics overrides recorded in the export (tests and designed runs).
    pub fn physics_overrides(&self) -> serde_json::Map<String, serde_json::Value> {
        self.other.get("physics_overrides").and_then(|v| v.as_object()).cloned().unwrap_or_default()
    }

    /// §6.2 (v0.2.3, ADR-0015): p_att = k_att·Δt with k_att from `k_att` (CLI), else the
    /// export's physics (default 100/τ); p_att ≤ 0.2 is required. An explicit p_att
    /// (`p_override`, or a "p_att" entry in the export's physics_overrides; tests and
    /// controls such as p_att = 0) replaces k_att·Δt but must also lie in [0, 0.2], as in
    /// the oracle (config.py Physics validation): no run is exempt from the §6.2 bound.
    pub fn attempt(&self, k_att: Option<f64>, p_override: Option<f64>) -> Result<Attempt> {
        let ph = &self.physics;
        let over = p_override.or_else(|| self.physics_overrides().get("p_att").and_then(|v| v.as_f64()));
        let k = k_att.unwrap_or(ph.k_att);
        if let Some(p) = over {
            if !(0.0..=P_ATT_MAX).contains(&p) {
                bail!("§6.2: explicit p_att = {p} must be in [0, {P_ATT_MAX}] (spec v0.2.3, ADR-0015)");
            }
            return Ok(Attempt { k_att: k, p_att: p, test_override: true });
        }
        if !(k >= 0.0 && k.is_finite()) {
            bail!("k_att = {k} must be finite and ≥ 0");
        }
        let p = k * ph.dt;
        if k_att.is_none() {
            if let Some(q) = ph.p_att {
                if (q - p).abs() > 1e-12 * p.max(1.0) {
                    bail!(
                        "export has p_att = {q} but k_att·Δt = {k}·{} = {p} and no p_att override is recorded                          (spec v0.2.3: p_att = k_att·Δt); pass --k-att or re-export",
                        ph.dt
                    );
                }
            }
        }
        if p > P_ATT_MAX {
            bail!("p_att = k_att·Δt = {p} exceeds {P_ATT_MAX} (spec v0.2.3 §6.2); lower k_att or Δt");
        }
        Ok(Attempt { k_att: k, p_att: p, test_override: false })
    }
}

impl State {
    pub fn load(dir: impl AsRef<Path>) -> Result<State> {
        let dir = dir.as_ref().to_path_buf();
        let meta: Meta = serde_json::from_str(&fs::read_to_string(dir.join("meta.json"))?)
            .context("parsing meta.json")?;
        if meta.format != "ark-export-v1" {
            bail!("unknown export format {}", meta.format);
        }
        let n = meta.n;
        let pos = pairs(read_f64(&dir.join("pos.f64"))?);
        let types: Vec<u32> = read_i32(&dir.join("types.i32"))?.into_iter().map(|t| t as u32).collect();
        let b = read_i32(&dir.join("bonds.i32"))?;
        let bonds: Vec<[i32; 4]> = b.chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect();
        if pos.len() != n || types.len() != n || bonds.len() != n {
            bail!("array sizes do not match N = {n}");
        }
        if meta.k > 8 {
            bail!("K = {} > 8 not supported (spec §3.5: K ≤ 8)", meta.k);
        }
        Ok(State { dir, meta, pos, types, bonds })
    }

    pub fn oracle_forces(&self) -> Result<(Vec<[f64; 2]>, Vec<f64>)> {
        Ok((pairs(read_f64(&self.dir.join("forces.f64"))?), read_f64(&self.dir.join("energies.f64"))?))
    }

    pub fn oracle_traj(&self, steps: u64) -> Result<Vec<[f64; 2]>> {
        Ok(pairs(read_f64(&self.dir.join(format!("traj_{steps}.f64")))?))
    }

    /// Write this state (with new positions and step) as an export directory, so
    /// a run can be resumed or handed back to the oracle.
    pub fn write_with(&self, dir: &Path, pos: &[[f32; 2]], bonds: &[[i32; 4]], step: u64) -> Result<()> {
        fs::create_dir_all(dir)?;
        let mut meta = self.meta.clone();
        meta.step = step;
        meta.has_forces = false;
        meta.u_total = None;
        meta.traj.clear();
        meta.observables = crate::observe::molecule_stats(&self.types, bonds, self.meta.k).observables();
        let mut pb = Vec::with_capacity(pos.len() * 16);
        for p in pos {
            pb.extend_from_slice(&(p[0] as f64).to_le_bytes());
            pb.extend_from_slice(&(p[1] as f64).to_le_bytes());
        }
        fs::write(dir.join("pos.f64"), pb)?;
        let tb: Vec<u8> = self.types.iter().flat_map(|t| (*t as i32).to_le_bytes()).collect();
        fs::write(dir.join("types.i32"), tb)?;
        let bb: Vec<u8> = bonds.iter().flat_map(|r| r.iter().flat_map(|x| x.to_le_bytes())).collect();
        fs::write(dir.join("bonds.i32"), bb)?;
        fs::write(dir.join("meta.json"), serde_json::to_string_pretty(&meta)?)?;
        Ok(())
    }
}
