//! runs/<id>/ output contract, mirroring oracle/ark_oracle/run.py:
//!   config.json, progress.json (rewritten atomically), metrics.csv (one row every
//!   n_obs steps; Q_*, R_integrator, entropy_prod and *_events cumulative),
//!   ledger.csv, final_state/ (an export directory, reloadable by the engine and
//!   by engine/tools/ark_export.py::sim_from_export).

use anyhow::Result;
use serde_json::{json, Value};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

pub fn now_iso() -> String {
    let secs = SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
    let days = secs.div_euclid(86_400);
    let sod = secs.rem_euclid(86_400);
    // civil-from-days (H. Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + if m <= 2 { 1 } else { 0 };
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}+00:00", sod / 3600, (sod % 3600) / 60, sod % 60)
}

pub fn timestamp_id() -> String {
    now_iso()[..19].replace(['-', ':'], "").replace('T', "-")
}

pub fn git_commit(repo: &Path) -> Value {
    std::process::Command::new("git")
        .args(["rev-parse", "HEAD"])
        .current_dir(repo)
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| Value::String(String::from_utf8_lossy(&o.stdout).trim().to_string()))
        .unwrap_or(Value::Null)
}

pub fn atomic_json(path: &Path, v: &Value) -> Result<()> {
    let tmp = path.with_extension("json.tmp");
    fs::write(&tmp, serde_json::to_string_pretty(v)?)?;
    fs::rename(tmp, path)?;
    Ok(())
}

/// A metrics value: oracle writes Python repr of floats and plain ints.
#[derive(Clone, Debug)]
pub enum Cell {
    I(i64),
    F(f64),
}

impl Cell {
    fn fmt(&self) -> String {
        match self {
            Cell::I(v) => v.to_string(),
            Cell::F(v) => {
                if v.is_finite() && v.fract() == 0.0 && v.abs() < 1e16 {
                    format!("{v:.1}")
                } else {
                    format!("{v:?}")
                }
            }
        }
    }
    pub fn as_json(&self) -> Value {
        match self {
            Cell::I(v) => json!(v),
            Cell::F(v) => json!(v),
        }
    }
}

pub struct RunDir {
    pub dir: PathBuf,
    pub run_id: String,
    pub experiment: String,
    pub started: String,
    cols: Option<Vec<String>>,
}

impl RunDir {
    pub fn create(root: &Path, run_id: &str, experiment: &str) -> Result<RunDir> {
        let dir = root.join(run_id);
        fs::create_dir_all(&dir)?;
        Ok(RunDir {
            dir,
            run_id: run_id.to_string(),
            experiment: experiment.to_string(),
            started: now_iso(),
            cols: None,
        })
    }

    pub fn write_config(&self, cfg: &Value) -> Result<()> {
        atomic_json(&self.dir.join("config.json"), cfg)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn write_progress(
        &self,
        status: &str,
        step: u64,
        total: u64,
        atoms: usize,
        sps: f64,
        latest: &[(String, Cell)],
        error: Option<&str>,
    ) -> Result<()> {
        let mut lat = serde_json::Map::new();
        for (k, v) in latest {
            lat.insert(k.clone(), v.as_json());
        }
        let mut p = json!({
            "run_id": self.run_id, "experiment": self.experiment, "status": status,
            "step": step, "total_steps": total, "started": self.started, "updated": now_iso(),
            "atoms": atoms, "steps_per_sec": (sps * 100.0).round() / 100.0, "latest": lat,
            "engine": "ark-engine",
        });
        if let Some(e) = error {
            p["error"] = json!(e);
        }
        atomic_json(&self.dir.join("progress.json"), &p)
    }

    pub fn append_metrics(&mut self, row: &[(String, Cell)]) -> Result<()> {
        let path = self.dir.join("metrics.csv");
        if self.cols.is_none() {
            let cols: Vec<String> = row.iter().map(|(k, _)| k.clone()).collect();
            fs::write(&path, format!("{}\r\n", cols.join(",")))?;
            self.cols = Some(cols);
        }
        let line: Vec<String> = row.iter().map(|(_, v)| v.fmt()).collect();
        let mut f = fs::OpenOptions::new().append(true).open(&path)?;
        write!(f, "{}\r\n", line.join(","))?;
        Ok(())
    }

    /// ledger.csv; `extra` names columns appended after bonds_ok (ADR-0024: Q_light with light on).
    pub fn write_ledger(&self, rows: &[Vec<Cell>], extra: &[&str]) -> Result<()> {
        let mut s = String::from("step,U,U_booked,ledger_error,ledger_tol,ledger_ok,atoms_ok,bonds_ok");
        for c in extra {
            s.push(',');
            s.push_str(c);
        }
        s.push_str("\r\n");
        for r in rows {
            let l: Vec<String> = r.iter().map(|c| c.fmt()).collect();
            s.push_str(&l.join(","));
            s.push_str("\r\n");
        }
        fs::write(self.dir.join("ledger.csv"), s)?;
        Ok(())
    }
}
