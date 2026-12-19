//! ark-engine CLI.
//!
//!   ark-engine info
//!   ark-engine validate --state engine/testdata/n4000
//!   ark-engine run --state DIR --steps 20000 [--n-obs 100] [--snapshot-every 500] [--run-id ID]
//!   ark-engine bench --state DIR [--state DIR ...] --steps 1000 --wg 64,128,256

use anyhow::{bail, Result};
use ark_engine::gpu::Gpu;
use ark_engine::observe::{max_local_density, to_f64, total_energy_f64};
use ark_engine::philox::{derive_key, unfix, PURPOSE_MOVE};
use ark_engine::rundir::{git_commit, timestamp_id, Cell, RunDir};
use ark_engine::sim::{GpuSim, MAX_CLASSES};
use ark_engine::state::State;
use ark_engine::validate;
use clap::{Parser, Subcommand};
use serde_json::json;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

#[derive(Parser)]
#[command(name = "ark-engine", about = "ARK GPU engine (spec v0.2.2), phase 1: motion only")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Show the selected GPU adapter, limits and tuning.
    Info,
    /// Compare against the oracle: Philox, forces/energy, short trajectories.
    Validate {
        #[arg(long)]
        state: PathBuf,
        #[arg(long)]
        wg: Option<u32>,
    },
    /// Run from an exported state and write runs/<id>/.
    Run {
        #[arg(long)]
        state: PathBuf,
        #[arg(long)]
        steps: u64,
        #[arg(long, default_value_t = 100)]
        n_obs: u64,
        /// Write positions (raw f32 [N,2]) to snapshots/ every k steps (0 = off).
        #[arg(long, default_value_t = 0)]
        snapshot_every: u64,
        #[arg(long)]
        run_id: Option<String>,
        #[arg(long, default_value = "")]
        experiment: String,
        /// Runs root (default: <repo>/runs).
        #[arg(long)]
        out: Option<PathBuf>,
        #[arg(long)]
        wg: Option<u32>,
        #[arg(long)]
        steps_per_submit: Option<u32>,
        /// Also recompute U in float64 on the CPU at every metrics row (column U_cpu_f64).
        #[arg(long)]
        cpu_check: bool,
        /// Skip max_local_density (avoids a position readback per row).
        #[arg(long)]
        no_density: bool,
        /// Override the export's run seed (MOVE key re-derived, §10.1).
        #[arg(long)]
        run_seed: Option<u64>,
    },
    /// Per-kernel timing (diagnostic; µs per dispatch).
    Profile {
        #[arg(long)]
        state: PathBuf,
        #[arg(long, value_delimiter = ',', default_value = "64,128,256")]
        wg: Vec<u32>,
        #[arg(long, default_value_t = 200)]
        reps: u32,
    },
    /// Steps/s benchmark.
    Bench {
        #[arg(long, required = true)]
        state: Vec<PathBuf>,
        #[arg(long, default_value_t = 1000)]
        steps: u64,
        #[arg(long, default_value_t = 100)]
        warm: u64,
        #[arg(long, value_delimiter = ',', default_value = "64,128,256")]
        wg: Vec<u32>,
        #[arg(long)]
        steps_per_submit: Option<u32>,
    },
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().unwrap_or_else(|_| PathBuf::from("."))
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Info => {
            let g = Gpu::new()?;
            println!("adapter: {}", g.describe());
            println!("driver: {} {}", g.info.driver, g.info.driver_info);
            println!("tuning: {:?}", g.tuning);
            println!(
                "limits: storage buffers/stage {}, workgroup storage {} B, invocations/wg {}, wg/dim {}",
                g.limits.max_storage_buffers_per_shader_stage,
                g.limits.max_compute_workgroup_storage_size,
                g.limits.max_compute_invocations_per_workgroup,
                g.limits.max_compute_workgroups_per_dimension
            );
            Ok(())
        }
        Cmd::Validate { state, wg } => cmd_validate(&state, wg),
        Cmd::Run {
            state,
            steps,
            n_obs,
            snapshot_every,
            run_id,
            experiment,
            out,
            wg,
            steps_per_submit,
            cpu_check,
            no_density,
            run_seed,
        } => cmd_run(RunArgs {
            state,
            steps,
            n_obs,
            snapshot_every,
            run_id,
            experiment,
            out,
            wg,
            steps_per_submit,
            cpu_check,
            no_density,
            run_seed,
        }),
        Cmd::Profile { state, wg, reps } => {
            let st = State::load(&state)?;
            let gpu = Arc::new(Gpu::new()?);
            for w in wg {
                let mut sim = GpuSim::new(gpu.clone(), &st, Some(w))?;
                sim.advance(50);
                sim.sync();
                let t = Instant::now();
                sim.advance(reps as u64);
                sim.sync();
                let full = t.elapsed().as_secs_f64() * 1e6 / reps as f64;
                let prof = sim.profile(reps);
                let s: Vec<String> = prof.iter().map(|(k, v)| format!("{k} {v:.1}")).collect();
                println!("N={} wg={w}: step {full:.1} µs | {}", st.meta.n, s.join(" | "));
            }
            Ok(())
        }
        Cmd::Bench { state, steps, warm, wg, steps_per_submit } => cmd_bench(&state, steps, warm, &wg, steps_per_submit),
    }
}

fn cmd_validate(dir: &Path, wg: Option<u32>) -> Result<()> {
    let st = State::load(dir)?;
    let gpu = Arc::new(Gpu::new()?);
    println!("adapter: {}", gpu.describe());
    let mut sim = GpuSim::new(gpu, &st, wg)?;
    println!("N = {}, L = {}, nc = {}, wg = {}", st.meta.n, st.meta.l, sim.params.nc, sim.wg);
    let p = validate::philox(&sim, &st)?;
    println!("philox: {p:?}");
    if st.meta.has_forces {
        let f = validate::forces(&sim, &st)?;
        println!("forces: {f:?}");
    }
    for t in validate::trajectory(&mut sim, &st)? {
        println!("traj: {t:?}");
    }
    Ok(())
}

struct RunArgs {
    state: PathBuf,
    steps: u64,
    n_obs: u64,
    snapshot_every: u64,
    run_id: Option<String>,
    experiment: String,
    out: Option<PathBuf>,
    wg: Option<u32>,
    steps_per_submit: Option<u32>,
    cpu_check: bool,
    no_density: bool,
    run_seed: Option<u64>,
}

fn next_mult(s: u64, k: u64) -> u64 {
    (s / k + 1) * k
}

fn cmd_run(a: RunArgs) -> Result<()> {
    let mut st = State::load(&a.state)?;
    if let Some(seed) = a.run_seed {
        st.meta.run_seed = seed;
        st.meta.move_key = derive_key(seed, PURPOSE_MOVE);
    }
    let st = st;
    let m = &st.meta;
    let gpu = Arc::new(Gpu::new()?);
    let mut sim = GpuSim::new(gpu.clone(), &st, a.wg)?;
    if let Some(k) = a.steps_per_submit {
        sim.steps_per_submit = k;
    }
    let run_id = a.run_id.clone().unwrap_or_else(|| {
        format!(
            "{}-{}-c{}-s{}-gpu",
            if a.experiment.is_empty() { "run" } else { &a.experiment },
            timestamp_id(),
            m.chem_seed,
            m.run_seed
        )
    });
    let root = a.out.clone().unwrap_or_else(|| repo_root().join("runs"));
    let mut rd = RunDir::create(&root, &run_id, &a.experiment)?;
    let s0 = m.step;
    let total = s0 + a.steps;
    let dt = m.physics.dt;
    rd.write_config(&json!({
        "run_id": run_id, "experiment": a.experiment, "engine": "ark-engine (phase 1: motion only, bonds static)",
        "spec_version": m.spec_version, "git_commit": git_commit(&repo_root()),
        "state_dir": a.state.canonicalize().unwrap_or(a.state.clone()),
        "N": m.n, "L": m.l, "density": m.n as f64 / (m.l * m.l), "start_step": s0, "steps": a.steps,
        "run_seed": m.run_seed, "chemistry": m.chemistry, "chemistry_resolved": m.chemistry,
        "vents": m.vents_cfg, "dt": dt, "integrator": m.integrator, "n_obs": a.n_obs, "n_check": a.n_obs,
        "physics": m.physics, "physics_overrides": {"p_att": 0.0}, "type_counts": m.type_counts,
        "bath_classes": {"names": m.class_names, "T": m.class_t},
        "gpu": gpu.describe(), "workgroup_size": sim.wg, "steps_per_submit": sim.steps_per_submit,
        "precision": "f32 physics, int64 fixed-point ledger (quantum 2^-32 kT)",
        "created": rd.started,
    }))?;
    rd.write_progress("running", s0, total, m.n, 0.0, &[], None)?;
    if a.snapshot_every > 0 {
        std::fs::create_dir_all(rd.dir.join("snapshots"))?;
    }
    let names = &m.class_names;
    let mut ledger_rows: Vec<Vec<Cell>> = vec![];
    let mut sps = 0.0;
    let mut latest: Vec<(String, Cell)> = vec![];
    let mut t_rate = Instant::now();
    let mut s_rate = s0;
    let mut last_progress = Instant::now();

    let result: Result<()> = (|| {
        loop {
            let step = sim.step;
            let is_row = step == s0 || step % a.n_obs == 0 || step == total;
            let is_snap = a.snapshot_every > 0 && (step - s0) % a.snapshot_every == 0;
            if is_row || is_snap {
                let led = sim.read_ledger()?;
                if led.bad() != 0 {
                    bail!("numerical blow-up: {} non-finite or out-of-range values by step {step}", led.bad());
                }
                let need_pos = is_snap || (is_row && (!a.no_density || a.cpu_check));
                let pos = if need_pos { Some(sim.read_positions()) } else { None };
                if is_snap {
                    let p = pos.as_ref().unwrap();
                    std::fs::write(rd.dir.join(format!("snapshots/pos_{step}.f32")), bytemuck::cast_slice(p))?;
                }
                if is_row {
                    let now = Instant::now();
                    if step > s_rate {
                        sps = (step - s_rate) as f64 / now.duration_since(t_rate).as_secs_f64();
                    }
                    t_rate = now;
                    s_rate = step;
                    let u_fix = led.q[ark_engine::sim::Q_U];
                    let ub_fix = led.u_booked_fix(sim.u0_fix);
                    let u = unfix(u_fix);
                    let ub = unfix(ub_fix);
                    let err = unfix(u_fix.wrapping_sub(ub_fix)).abs();
                    let tol = m.physics.ledger_rtol * u.abs().max(1.0);
                    let q_hot: f64 = (1..MAX_CLASSES).map(|c| led.q_class(c)).sum();
                    let mut row: Vec<(String, Cell)> = vec![
                        ("step".into(), Cell::I(step as i64)),
                        ("time".into(), Cell::F(step as f64 * dt)),
                        ("U".into(), Cell::F(u)),
                        ("U_booked".into(), Cell::F(ub)),
                        ("Q_cold".into(), Cell::F(led.q_class(0))),
                        ("Q_hot".into(), Cell::F(q_hot)),
                    ];
                    if names.len() > 2 {
                        for (c, nm) in names.iter().enumerate().skip(1) {
                            row.push((format!("Q_{nm}"), Cell::F(led.q_class(c))));
                        }
                    }
                    let mld = match (&pos, a.no_density) {
                        (Some(p), false) => max_local_density(&to_f64(p), m.l, 1.0) as i64,
                        _ => -1,
                    };
                    row.extend([
                        ("R_integrator".into(), Cell::F(led.r())),
                        ("ledger_error".into(), Cell::F(err)),
                        ("entropy_prod".into(), Cell::F(led.s())),
                        ("n_bonds".into(), Cell::I(m.observables.n_bonds)),
                        ("n_molecules".into(), Cell::I(m.observables.n_molecules)),
                        ("n_distinct".into(), Cell::I(m.observables.n_distinct)),
                        ("largest_molecule".into(), Cell::I(m.observables.largest_molecule)),
                        ("max_local_density".into(), Cell::I(mld)),
                        ("form_events".into(), Cell::I(0)),
                        ("break_events".into(), Cell::I(0)),
                        ("swap_events".into(), Cell::I(0)),
                        ("steps_per_sec".into(), Cell::F((sps * 100.0).round() / 100.0)),
                    ]);
                    if a.cpu_check {
                        let p = pos.as_ref().unwrap();
                        row.push(("U_cpu_f64".into(), Cell::F(total_energy_f64(&st, &to_f64(p)))));
                    }
                    rd.append_metrics(&row)?;
                    let ok = err <= tol;
                    ledger_rows.push(vec![
                        Cell::I(step as i64),
                        Cell::F(u),
                        Cell::F(ub),
                        Cell::F(err),
                        Cell::F(tol),
                        Cell::I(ok as i64),
                        Cell::I(1),
                        Cell::I(1),
                    ]);
                    latest = row;
                    if !ok {
                        bail!("§8.3 ledger identity violated at step {step}: |U - U_booked| = {err}");
                    }
                }
            }
            if last_progress.elapsed().as_secs_f64() > 2.0 {
                rd.write_progress("running", sim.step, total, m.n, sps, &latest, None)?;
                println!("[{run_id}] step {}/{total}  {sps:.0} steps/s", sim.step);
                last_progress = Instant::now();
            }
            if sim.step >= total {
                break;
            }
            let mut target = total.min(next_mult(sim.step, a.n_obs));
            if a.snapshot_every > 0 {
                target = target.min(s0 + next_mult(sim.step - s0, a.snapshot_every));
            }
            sim.advance(target - sim.step);
        }
        let pos = sim.read_positions();
        st.write_with(&rd.dir.join("final_state"), &pos, sim.step)?;
        rd.write_ledger(&ledger_rows)?;
        Ok(())
    })();
    match result {
        Ok(()) => {
            rd.write_progress("done", sim.step, total, m.n, sps, &latest, None)?;
            println!("{}", rd.dir.display());
            Ok(())
        }
        Err(e) => {
            let _ = rd.write_ledger(&ledger_rows);
            rd.write_progress("failed", sim.step, total, m.n, sps, &latest, Some(&format!("{e}")))?;
            Err(e)
        }
    }
}

fn cmd_bench(states: &[PathBuf], steps: u64, warm: u64, wgs: &[u32], sps_override: Option<u32>) -> Result<()> {
    let gpu = Arc::new(Gpu::new()?);
    println!("adapter: {}", gpu.describe());
    println!("| N | L | wg | steps/s | atom-steps/s | ms/step |");
    println!("|---|---|---|---|---|---|");
    for dir in states {
        let st = State::load(dir)?;
        for &wg in wgs {
            let mut sim = GpuSim::new(gpu.clone(), &st, Some(wg))?;
            if let Some(k) = sps_override {
                sim.steps_per_submit = k;
            }
            sim.advance(warm);
            sim.sync();
            sim.read_ledger()?;
            let t = Instant::now();
            sim.advance(steps);
            sim.sync();
            let led = sim.read_ledger()?;
            let el = t.elapsed().as_secs_f64();
            if led.bad() != 0 {
                bail!("blow-up during benchmark ({} bad values)", led.bad());
            }
            let r = steps as f64 / el;
            println!(
                "| {} | {:.1} | {} | {:.0} | {:.3e} | {:.3} |",
                st.meta.n,
                st.meta.l,
                wg,
                r,
                r * st.meta.n as f64,
                1e3 / r
            );
            eprintln!(
                "{}",
                json!({"N": st.meta.n, "wg": wg, "steps": steps, "steps_per_sec": r, "steps_per_submit": sim.steps_per_submit})
            );
        }
    }
    Ok(())
}
