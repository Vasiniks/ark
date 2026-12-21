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
    /// ADR-0022 (spec v0.3-draft, PROPOSED): the excitation law is on in this export
    /// (oracle RunConfig.law_excitation). Absent = off; old exports read unchanged.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub law_excitation: bool,
    /// §3.6 excitation energy E*_t per type: Track B the oracle's CHEM group-4 draw, Track A the
    /// designed values (written by engine/tools/ark_export.py). Empty when not exported.
    #[serde(default, rename = "Estar", skip_serializing_if = "Vec::is_empty")]
    pub estar: Vec<f64>,
    /// ADR-0023 (spec v0.4-draft, PROPOSED): the kinetic-lock law is on in this export (oracle
    /// RunConfig.law_kinetic_lock). Absent = off; old exports read unchanged.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub law_kinetic_lock: bool,
    /// ADR-0023 §6.3 arm ("A" or "F"; oracle RunConfig.kinetic_lock_arm), written with the law on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kinetic_lock_arm: Option<String>,
    /// §3.1 kinetic angle χ_t per type: Track B the oracle's CHEM group-5 draw, Track A the designed
    /// values (absent for a Track A chemistry that gives only a ΔG table).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub chi: Vec<f64>,
    /// §3.7 lock table ΔG[K][K] (≥ 0, symmetric): the oracle Simulation's own table with the law on,
    /// else the one it would use (the formula at the export's G1, or a Track A table). Empty when the
    /// chemistry gives neither χ nor a table.
    #[serde(default, rename = "dG", skip_serializing_if = "Vec::is_empty")]
    pub dg: Vec<Vec<f64>>,
    /// ADR-0024 (spec v0.5-draft, PROPOSED): the light law is on in this export (oracle
    /// RunConfig.law_light; needs the excitation law). Absent = off; old exports read unchanged.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub law_light: bool,
    #[serde(flatten)]
    pub other: serde_json::Map<String, serde_json::Value>,
}

/// §3.7 / §6.3 resolved kinetic-lock law of a run (ADR-0023, spec v0.4-draft).
#[derive(Clone, Debug, PartialEq)]
pub struct KineticLock {
    /// Law on: Form/Break G‡ = max(0, G0 + ΔG − Λ_eff), Swap G‡ = max(0, G0s + max(ΔG_ab, ΔG_bc) − ½(Λab_eff + Λbc_eff)).
    pub on: bool,
    /// "A" (Λ_eff = Λ) or "F" (Λ_eff = min(Λ, κ0), per Λ term).
    pub arm: String,
    /// §9 G1 (the export's physics / physics_overrides; default 9). Enters only a ΔG computed from χ.
    pub g1: f64,
    /// §3.4 κ0, the arm-F cap.
    pub kappa0: f64,
    /// ΔG[K][K] used by the kernels (zeros with the law off).
    pub dg: Vec<Vec<f64>>,
    /// χ_t (None: a Track A table without angles, or the law off).
    pub chi: Option<Vec<f64>>,
    /// Where ΔG came from: "export" (the oracle's table in meta.json) or "chi" (computed here).
    pub dg_source: String,
}

impl KineticLock {
    pub fn arm_f(&self) -> bool {
        self.on && self.arm == "F"
    }
}

/// §9 (v0.4-draft) default G1 = G_x + κ0 − G0 = 9 (ADR-0023; an anchor, not recomputed).
pub const G1_DEFAULT: f64 = 9.0;
/// §3.4 default κ0.
pub const KAPPA0_DEFAULT: f64 = 3.0;

/// §2.5 / §6.7 resolved excitation law of a run (ADR-0022, spec v0.3-draft).
#[derive(Clone, Debug, PartialEq)]
pub struct Excitation {
    /// Law on: per-atom state e, U_total = U + Σ e·E* (§4.4), and the §6.7 channel when p_x > 0.
    pub on: bool,
    /// §6.7 attempt probability per visited atom per step (0 with the law off, §6.8).
    pub p_x: f64,
    /// true if p_x is an explicit test override (still ≤ 0.2), not k_att·Δt.
    pub test_override: bool,
    /// §9 flip barrier and uncatalysed coupled barrier.
    pub g_x: f64,
    /// §3.6 E*_t per type (empty with the law off).
    pub estar: Vec<f64>,
}

/// §6.7 / §7.4 resolved light law of a run (ADR-0024, spec v0.5-draft).
#[derive(Clone, Debug, PartialEq)]
pub struct Light {
    /// Law on: the §6.7 Flip is accepted at T_L instead of T(x_b) and booked to the light line.
    pub on: bool,
    /// §9 light temperature T_L (physics / physics_overrides; default 3 = T_v).
    pub t_l: f64,
}

/// §9 (v0.5-draft) default T_L (= T_v, ADR-0024).
pub const T_L_DEFAULT: f64 = 3.0;

/// §9 (v0.3-draft) default G_x.
pub const G_X_DEFAULT: f64 = 10.0; // ADR-0022 A1 (was 8)

#[derive(Clone, Debug)]
pub struct State {
    pub dir: PathBuf,
    pub meta: Meta,
    pub pos: Vec<[f64; 2]>,
    pub types: Vec<u32>,
    pub bonds: Vec<[i32; 4]>,
    /// §2.5 excited state e per atom id (0 ground, 1 excited); all 0 unless the export has e.i8.
    pub exc: Vec<u8>,
}

fn read_f64(p: &Path) -> Result<Vec<f64>> {
    let b = fs::read(p).with_context(|| format!("reading {}", p.display()))?;
    Ok(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}

fn read_u8(p: &Path) -> Result<Vec<u8>> {
    fs::read(p).with_context(|| format!("reading {}", p.display()))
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

    fn num(&self, key: &str) -> Option<f64> {
        self.physics_overrides()
            .get(key)
            .and_then(|v| v.as_f64())
            .or_else(|| self.physics.other.get(key).and_then(|v| v.as_f64()))
    }

    /// ADR-0022 §6.7 (spec v0.3-draft): the law is on if the export says so or `force_on`
    /// (CLI). p_x = k_att·Δt (the §6.2 rate; k_att as in `attempt`), or an explicit "p_x"
    /// test override (physics_overrides / physics), which must lie in [0, 0.2] and is refused
    /// with the law off, as in the oracle (config.py Physics.p_x_eff, simulation.py).
    pub fn excitation(&self, force_on: bool, k_att: Option<f64>) -> Result<Excitation> {
        let on = self.law_excitation || force_on;
        let over = self.num("p_x");
        let g_x = self.num("G_x").unwrap_or(G_X_DEFAULT);
        if !on {
            if over.is_some() {
                bail!("p_x override given but the excitation law (law_excitation) is off");
            }
            return Ok(Excitation { on, p_x: 0.0, test_override: false, g_x, estar: vec![] });
        }
        let (p_x, test_override) = match over {
            Some(p) => (p, true),
            None => (k_att.unwrap_or(self.physics.k_att) * self.physics.dt, false),
        };
        if !(0.0..=P_ATT_MAX).contains(&p_x) {
            bail!("§6.7: p_x = {p_x} must be in [0, {P_ATT_MAX}]");
        }
        if self.estar.len() != self.k {
            bail!(
                "§3.6: the excitation law needs E*_t for all {} types, the export has {} (re-export with \
                 engine/tools/export_oracle_state.py or export_from_run.py)",
                self.k,
                self.estar.len()
            );
        }
        // Track B: the export's E* must be the §3.6 CHEM group-4 draw of its chemistry seed
        let track_b = self.chemistry.get("track").and_then(|v| v.as_str()) == Some("B");
        if track_b {
            let seed = self.chemistry.get("seed").and_then(|v| v.as_u64()).unwrap_or(self.chem_seed);
            let lo = self.physics.other.get("Estar_lo").and_then(|v| v.as_f64()).unwrap_or(3.0);
            let hi = self.physics.other.get("Estar_hi").and_then(|v| v.as_f64()).unwrap_or(7.0);
            let draw = crate::philox::estar_track_b(seed, self.k, lo, hi);
            if draw.iter().zip(&self.estar).any(|(a, b)| (a - b).abs() > 1e-12 * a.abs()) {
                bail!("§3.6: export E* {:?} is not the CHEM group-4 draw {draw:?} of chemistry seed {seed}", self.estar);
            }
        }
        if !self.estar.iter().all(|&e| e > 0.0 && e.is_finite()) {
            bail!("§3.6: E*_t must be > 0, got {:?}", self.estar);
        }
        if !(g_x >= 0.0 && g_x.is_finite()) {
            bail!("§9: G_x = {g_x} must be finite and ≥ 0");
        }
        Ok(Excitation { on, p_x, test_override, g_x, estar: self.estar.clone() })
    }
}

impl Meta {
    /// ADR-0024 §6.7 light (spec v0.5-draft): on if the export says so or `force_on` (CLI --law-light).
    /// As in the oracle (simulation.py): light needs the excitation law (`x_on`, the resolved flag), a
    /// T_L override is refused with the law off, and T_L must be finite and > 0.
    pub fn light(&self, force_on: bool, x_on: bool) -> Result<Light> {
        let on = self.law_light || force_on;
        let t_l = self.num("T_L").unwrap_or(T_L_DEFAULT);
        if !on {
            if self.physics_overrides().contains_key("T_L") {
                bail!("T_L override given but the light law (law_light) is off");
            }
            return Ok(Light { on, t_l });
        }
        if !x_on {
            bail!("ADR-0024: the light law (law_light) needs the excitation law (law_excitation)");
        }
        if !(t_l > 0.0 && t_l.is_finite()) {
            bail!("§9: T_L = {t_l} must be finite and > 0");
        }
        Ok(Light { on, t_l })
    }

    /// ADR-0023 §3.7 / §6.3 (spec v0.4-draft): the law is on if the export says so or `force_on`
    /// (CLI --law-kinetic-lock). The arm is `arm` (CLI --kinetic-lock-arm), else the export's, else
    /// "A". As in the oracle (simulation.py): arm F and a G1 override are refused with the law off.
    /// ΔG is the export's table (the oracle's own), else G1·max(0, cos(χa + χb))^n_cat from χ (the
    /// export's, or the Track B CHEM group-5 draw). Track B: χ must equal the group-5 draw and the
    /// table the formula (≤ 1e-12 relative, libm vs numpy); every table must be K×K, finite, ≥ 0 and
    /// exactly symmetric.
    pub fn kinetic_lock(&self, force_on: bool, arm: Option<&str>) -> Result<KineticLock> {
        let on = self.law_kinetic_lock || force_on;
        let arm = arm.map(|s| s.to_string()).or_else(|| self.kinetic_lock_arm.clone()).unwrap_or_else(|| "A".into());
        let arm = arm.to_uppercase();
        if arm != "A" && arm != "F" {
            bail!("ADR-0023: kinetic_lock_arm must be A or F, got {arm:?}");
        }
        let g1 = self.num("G1").unwrap_or(G1_DEFAULT);
        let kappa0 = self.num("kappa0").unwrap_or(KAPPA0_DEFAULT);
        let k = self.k;
        if !on {
            if arm == "F" {
                bail!("kinetic_lock_arm 'F' given but the kinetic-lock law (law_kinetic_lock) is off");
            }
            if self.physics_overrides().contains_key("G1") {
                bail!("G1 override given but the kinetic-lock law (law_kinetic_lock) is off");
            }
            return Ok(KineticLock {
                on,
                arm,
                g1,
                kappa0,
                dg: vec![vec![0.0; k]; k],
                chi: None,
                dg_source: "off".into(),
            });
        }
        if !(g1 >= 0.0 && g1.is_finite()) {
            bail!("§9: G1 = {g1} must be finite and ≥ 0");
        }
        if !(kappa0 >= 0.0 && kappa0.is_finite()) {
            bail!("§3.4: κ0 = {kappa0} must be finite and ≥ 0");
        }
        let track_b = self.chemistry.get("track").and_then(|v| v.as_str()) == Some("B");
        let n_cat = self.num("n_cat").unwrap_or(8.0) as i32;
        let chi = if !self.chi.is_empty() {
            if self.chi.len() != k {
                bail!("§3.1: export has {} kinetic angles, K = {k}", self.chi.len());
            }
            Some(self.chi.clone())
        } else if track_b {
            let seed = self.chemistry.get("seed").and_then(|v| v.as_u64()).unwrap_or(self.chem_seed);
            Some(crate::philox::chi_track_b(seed, k))
        } else {
            None
        };
        if track_b {
            let seed = self.chemistry.get("seed").and_then(|v| v.as_u64()).unwrap_or(self.chem_seed);
            let draw = crate::philox::chi_track_b(seed, k);
            let c = chi.as_ref().unwrap();
            if draw.iter().zip(c).any(|(a, b)| (a - b).abs() > 2.0 * f64::EPSILON * a.abs()) {
                bail!("§3.1: export χ {c:?} is not the CHEM group-5 draw {draw:?} of chemistry seed {seed}");
            }
        }
        let (dg, src) = if !self.dg.is_empty() {
            (self.dg.clone(), "export")
        } else if let Some(c) = &chi {
            (crate::philox::lock_table_from_chi(c, g1, n_cat), "chi")
        } else {
            bail!(
                "ADR-0023 §3.1: the kinetic-lock law needs the lock table dG[K][K] or the angles chi in the export \
                 (a Track A chemistry must give chi or dG); re-export with engine/tools"
            );
        };
        if dg.len() != k || dg.iter().any(|r| r.len() != k) {
            bail!("§3.7: lock table must be {k}×{k}");
        }
        for a in 0..k {
            for b in 0..k {
                let v = dg[a][b];
                if !(v >= 0.0 && v.is_finite()) {
                    bail!("§3.7: lock ΔG[{a}][{b}] = {v} must be finite and ≥ 0");
                }
                if v.to_bits() != dg[b][a].to_bits() {
                    bail!("§3.7: lock table must be symmetric (bit-exact): ΔG[{a}][{b}] = {v} vs {}", dg[b][a]);
                }
            }
        }
        // Track B: the table must follow the §3.7 formula at this G1 (the oracle draws it so)
        if track_b && src == "export" {
            let f = crate::philox::lock_table_from_chi(chi.as_ref().unwrap(), g1, n_cat);
            for a in 0..k {
                for b in 0..k {
                    if (f[a][b] - dg[a][b]).abs() > 1e-12 * g1.max(1.0) {
                        bail!("§3.7: export ΔG[{a}][{b}] = {} is not G1·max(0, cos(χa+χb))^n = {} (G1 = {g1})",
                              dg[a][b], f[a][b]);
                    }
                }
            }
        }
        Ok(KineticLock { on, arm, g1, kappa0, dg, chi, dg_source: src.into() })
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
        // ADR-0022 §2.5: per-atom excited state (int8 [N], 0/1); absent = all ground
        let ep = dir.join("e.i8");
        let exc = if ep.exists() { read_u8(&ep)? } else { vec![0u8; n] };
        if exc.len() != n || exc.iter().any(|&x| x > 1) {
            bail!("e.i8 must hold N = {n} values in {{0, 1}}");
        }
        if !meta.law_excitation && exc.iter().any(|&x| x != 0) {
            bail!("export carries excited atoms (e.i8) but the excitation law is off");
        }
        Ok(State { dir, meta, pos, types, bonds, exc })
    }

    pub fn oracle_forces(&self) -> Result<(Vec<[f64; 2]>, Vec<f64>)> {
        Ok((pairs(read_f64(&self.dir.join("forces.f64"))?), read_f64(&self.dir.join("energies.f64"))?))
    }

    pub fn oracle_traj(&self, steps: u64) -> Result<Vec<[f64; 2]>> {
        Ok(pairs(read_f64(&self.dir.join(format!("traj_{steps}.f64")))?))
    }

    /// Write this state (with new positions and step) as an export directory, so
    /// a run can be resumed or handed back to the oracle. `exc` (per atom id) is written as
    /// e.i8 when given (ADR-0022 law on); with the law off the files are the v0.2.3 ones.
    pub fn write_with(
        &self,
        dir: &Path,
        pos: &[[f32; 2]],
        bonds: &[[i32; 4]],
        exc: Option<&[u8]>,
        step: u64,
    ) -> Result<()> {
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
        if let Some(e) = exc {
            if !meta.law_excitation {
                bail!("excited state given but the export's law_excitation flag is off");
            }
            fs::write(dir.join("e.i8"), e)?;
        }
        fs::write(dir.join("meta.json"), serde_json::to_string_pretty(&meta)?)?;
        Ok(())
    }
}
