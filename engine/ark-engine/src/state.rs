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
    pub p_att: f64,
    pub dt: f64,
    pub density: f64,
    pub hot_threshold: f64,
    pub ledger_rtol: f64,
    #[serde(flatten)]
    pub other: serde_json::Map<String, serde_json::Value>,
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
    pub fn write_with(&self, dir: &Path, pos: &[[f32; 2]], step: u64) -> Result<()> {
        fs::create_dir_all(dir)?;
        let mut meta = self.meta.clone();
        meta.step = step;
        meta.has_forces = false;
        meta.u_total = None;
        meta.traj.clear();
        let mut pb = Vec::with_capacity(pos.len() * 16);
        for p in pos {
            pb.extend_from_slice(&(p[0] as f64).to_le_bytes());
            pb.extend_from_slice(&(p[1] as f64).to_le_bytes());
        }
        fs::write(dir.join("pos.f64"), pb)?;
        let tb: Vec<u8> = self.types.iter().flat_map(|t| (*t as i32).to_le_bytes()).collect();
        fs::write(dir.join("types.i32"), tb)?;
        let bb: Vec<u8> = self.bonds.iter().flat_map(|r| r.iter().flat_map(|x| x.to_le_bytes())).collect();
        fs::write(dir.join("bonds.i32"), bb)?;
        fs::write(dir.join("meta.json"), serde_json::to_string_pretty(&meta)?)?;
        Ok(())
    }
}
