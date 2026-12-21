//! ark-engine CLI.
//!
//!   ark-engine info
//!   ark-engine validate --state engine/testdata/n4000
//!   ark-engine run --state DIR --steps 20000 [--n-obs 100] [--render-every 1000] [--run-id ID]
//!   ark-engine sample --state DIR --seeds 1,2,3 --burn 20000 --steps 100000 --every 100 --out stats.json
//!   ark-engine bench --state DIR [--state DIR ...] --steps 1000 --wg 64,128,256

// the run's config.json is one serde_json::json! literal, deeper than the default macro recursion limit
#![recursion_limit = "256"]

use anyhow::{bail, Result};
use ark_engine::gpu::Gpu;
use ark_engine::observe::{max_local_density, molecule_stats, pair_bond_histogram, to_f64, total_energy_f64};
use ark_engine::philox::{derive_key, PURPOSE_MOVE};
use ark_engine::render;
use ark_engine::rundir::{git_commit, timestamp_id, Cell, RunDir};
use ark_engine::observe::RadialProfile;
use ark_engine::observe::excited_energy_f64;
use ark_engine::sim::{
    unfix128, Events, GpuSim, HistSpec, RxnHist, SimOptions, XEvents, XHist, MAX_CLASSES, Q_U, TOTAL_NAMES,
    XTOTAL_NAMES,
};
use ark_engine::state::State;
use ark_engine::validate;
use clap::{Parser, Subcommand};
use serde_json::json;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

#[derive(Parser)]
#[command(name = "ark-engine", about = "ARK GPU engine (spec v0.2.3): motion and reactions")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(clap::Args, Clone)]
struct SimArgs {
    #[arg(long)]
    wg: Option<u32>,
    #[arg(long)]
    steps_per_submit: Option<u32>,
    /// Turn the §6 reaction sweep off (bonds static, as in phase 1).
    #[arg(long)]
    no_reactions: bool,
    /// Colours per axis of the reaction grid (§10.3): 2 (default) or 3.
    #[arg(long, default_value_t = 2)]
    colours: u32,
    /// §6.2 attempt rate k_att per τ (default: the export's, 100); p_att = k_att·Δt ≤ 0.2.
    #[arg(long)]
    k_att: Option<f64>,
    /// Override the export's run seed (MOVE and reaction keys re-derived, §10.1).
    #[arg(long)]
    run_seed: Option<u64>,
    /// Switch on the ADR-0022 excitation law (PROPOSED, spec v0.3-draft) although the export
    /// does not; the export must carry E*_t. An export made with the law on always runs with it.
    #[arg(long)]
    law_excitation: bool,
    /// Switch on the ADR-0023 kinetic-lock law (PROPOSED, spec v0.4-draft) although the export does
    /// not; the export must carry χ or the ΔG table (any Track B export works: χ is re-derived).
    /// An export made with the law on always runs with it.
    #[arg(long)]
    law_kinetic_lock: bool,
    /// ADR-0023 §6.3 arm: A = Λ sum (default), F = each Λ capped at κ0 (ADR-0025, spec v0.6; needs the law on).
    #[arg(long, value_parser = ["A", "F"])]
    kinetic_lock_arm: Option<String>,
    /// Switch on the ADR-0024 light law (spec v0.6 with arm F; needs the excitation law): the §6.7
    /// Flip is accepted at the uniform T_L (physics "T_L", default 3) and booked to the light line.
    /// An export made with the law on always runs with it.
    #[arg(long)]
    law_light: bool,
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
        /// Write positions (raw f32 [N,2]) and bonds (i32 [N,4]) to snapshots/ every k steps (0 = off).
        #[arg(long, default_value_t = 0)]
        snapshot_every: u64,
        /// Write a PNG frame every k steps to frames/ (0 = off); media/run.mp4 via ffmpeg at the end.
        #[arg(long, default_value_t = 0)]
        render_every: u64,
        #[arg(long, default_value_t = 640)]
        render_size: usize,
        #[arg(long)]
        run_id: Option<String>,
        #[arg(long, default_value = "")]
        experiment: String,
        /// Runs root (default: <repo>/runs).
        #[arg(long)]
        out: Option<PathBuf>,
        /// Also recompute U in float64 on the CPU at every metrics row (column U_cpu_f64).
        #[arg(long)]
        cpu_check: bool,
        /// Skip max_local_density (avoids a position readback per row).
        #[arg(long)]
        no_density: bool,
        /// Skip the molecule observables (avoids a bond readback per row; columns = -1).
        #[arg(long)]
        no_molecules: bool,
        /// Also write molecules.jsonl: per metrics row, the component count, the molecule
        /// size histogram (size -> count, monomers included) and bonds by type pair.
        #[arg(long)]
        molecules_log: bool,
        /// Keep only the last PNG frame after the mp4 has been written.
        #[arg(long)]
        prune_frames: bool,
        /// exp-010b reaction-event histogram: bin width (σ) in distance to the nearest vent
        /// centre (0 = off, the default). Observation only; the trajectory is unchanged.
        #[arg(long, default_value_t = 0.0)]
        rxn_hist_width: f64,
        /// Number of histogram bins (0 = enough to cover the box: ceil(L/√2 / width) + 1).
        #[arg(long, default_value_t = 0)]
        rxn_hist_bins: u32,
        /// Append the cumulative histogram (and the radial profile sums of the window) to
        /// rxn_hist.jsonl every k steps (0 = only at the start and the end).
        #[arg(long, default_value_t = 0)]
        hist_every: u64,
        /// Sample the radially binned atom count, bond count and bond energy every k steps
        /// (host side, needs the histogram; 0 = off).
        #[arg(long, default_value_t = 0)]
        profile_every: u64,
        #[command(flatten)]
        sim: SimArgs,
    },
    /// Equilibrium sampling over several run seeds (engine side of tools/compare_rxn.py).
    Sample {
        #[arg(long)]
        state: PathBuf,
        #[arg(long, value_delimiter = ',', required = true)]
        seeds: Vec<u64>,
        #[arg(long, default_value_t = 0)]
        burn: u64,
        #[arg(long)]
        steps: u64,
        #[arg(long, default_value_t = 100)]
        every: u64,
        /// Also accumulate the exp-001 P(bonded | r) pair histogram (needs positions).
        #[arg(long)]
        pair_hist: bool,
        #[arg(long)]
        out: PathBuf,
        #[command(flatten)]
        sim: SimArgs,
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
    /// Steps/s benchmark (full steps: motion + reactions unless --no-reactions).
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
        #[arg(long)]
        no_reactions: bool,
        /// Reaction sweeps only, positions frozen (diagnostic).
        #[arg(long)]
        frozen: bool,
        /// ADR-0022 excitation law on (the export must carry E*_t).
        #[arg(long)]
        law_excitation: bool,
        /// ADR-0023 kinetic-lock law on (the export must carry χ or ΔG).
        #[arg(long)]
        law_kinetic_lock: bool,
        /// ADR-0023 §6.3 arm (A default, F = Λ capped at κ0).
        #[arg(long, value_parser = ["A", "F"])]
        kinetic_lock_arm: Option<String>,
        /// ADR-0024 light law on (needs the excitation law).
        #[arg(long)]
        law_light: bool,
    },
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().unwrap_or_else(|_| PathBuf::from("."))
}

fn load_state(dir: &Path, seed: Option<u64>) -> Result<State> {
    let mut st = State::load(dir)?;
    if let Some(seed) = seed {
        st.meta.run_seed = seed;
        st.meta.move_key = derive_key(seed, PURPOSE_MOVE);
    }
    Ok(st)
}

fn make_sim(gpu: &Arc<Gpu>, st: &State, a: &SimArgs) -> Result<GpuSim> {
    make_sim_hist(gpu, st, a, None)
}

fn make_sim_hist(gpu: &Arc<Gpu>, st: &State, a: &SimArgs, hist: Option<HistSpec>) -> Result<GpuSim> {
    let opts = SimOptions {
        wg: a.wg,
        reactions: if a.no_reactions { Some(false) } else { None },
        colours: a.colours,
        k_att: a.k_att,
        hist,
        law_excitation: a.law_excitation,
        law_kinetic_lock: a.law_kinetic_lock,
        kinetic_lock_arm: a.kinetic_lock_arm.clone(),
        law_light: a.law_light,
        ..Default::default()
    };
    let mut sim = GpuSim::new_opts(gpu.clone(), st, opts)?;
    if let Some(k) = a.steps_per_submit {
        sim.steps_per_submit = k;
    }
    Ok(sim)
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Info => {
            let g = Gpu::new()?;
            println!("adapter: {}", g.describe());
            println!("device: {}", g.device_string());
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
            render_every,
            render_size,
            run_id,
            experiment,
            out,
            cpu_check,
            no_density,
            no_molecules,
            molecules_log,
            prune_frames,
            rxn_hist_width,
            rxn_hist_bins,
            hist_every,
            profile_every,
            sim,
        } => cmd_run(RunArgs {
            state,
            steps,
            n_obs,
            snapshot_every,
            render_every,
            render_size,
            run_id,
            experiment,
            out,
            cpu_check,
            no_density,
            no_molecules,
            molecules_log,
            prune_frames,
            rxn_hist_width,
            rxn_hist_bins,
            hist_every,
            profile_every,
            sim,
        }),
        Cmd::Sample { state, seeds, burn, steps, every, pair_hist, out, sim } => {
            cmd_sample(&state, &seeds, burn, steps, every, pair_hist, &out, &sim)
        }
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
        Cmd::Bench {
            state,
            steps,
            warm,
            wg,
            steps_per_submit,
            no_reactions,
            frozen,
            law_excitation,
            law_kinetic_lock,
            kinetic_lock_arm,
            law_light,
        } => cmd_bench(
            &state,
            steps,
            warm,
            &wg,
            steps_per_submit,
            no_reactions,
            frozen,
            law_excitation,
            law_kinetic_lock,
            kinetic_lock_arm,
            law_light,
        ),
    }
}

fn cmd_validate(dir: &Path, wg: Option<u32>) -> Result<()> {
    let st = State::load(dir)?;
    let gpu = Arc::new(Gpu::new()?);
    println!("adapter: {}", gpu.describe());
    let mut sim = GpuSim::new_opts(gpu, &st, SimOptions { wg, reactions: Some(false), ..Default::default() })?;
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
    render_every: u64,
    render_size: usize,
    run_id: Option<String>,
    experiment: String,
    out: Option<PathBuf>,
    cpu_check: bool,
    no_density: bool,
    no_molecules: bool,
    molecules_log: bool,
    prune_frames: bool,
    rxn_hist_width: f64,
    rxn_hist_bins: u32,
    hist_every: u64,
    profile_every: u64,
    sim: SimArgs,
}

fn next_mult(s: u64, k: u64) -> u64 {
    (s / k + 1) * k
}

fn events_json(ev: &Events) -> serde_json::Value {
    let totals: serde_json::Map<String, serde_json::Value> =
        TOTAL_NAMES.iter().zip(ev.totals.iter()).map(|(k, v)| (k.to_string(), json!(v))).collect();
    json!({
        "K": ev.k, "nbins": ev.nbins, "bin_width": 0.1, "totals": totals,
        "form_cnt": ev.form, "break_cnt": ev.brk, "swap_cnt": ev.swap,
        "layout": "form_cnt/break_cnt [ta][tb][bin] with ta <= tb; swap_cnt [ta][tb][tc][bin(r_ab)][bin(r_bc)] (row-major, oracle reactions.py)",
    })
}

fn xevents_json(x: &XEvents) -> serde_json::Value {
    let totals: serde_json::Map<String, serde_json::Value> =
        XTOTAL_NAMES.iter().zip(x.totals.iter()).map(|(k, v)| (k.to_string(), json!(v))).collect();
    json!({
        "K": x.k, "nbins": x.nbins, "bin_width": 0.1, "totals": totals,
        "xflip_cnt": x.flip, "xform_cnt": x.form, "xbreak_cnt": x.brk,
        "layout": "xflip_cnt [t][0 up, 1 down]; xform_cnt/xbreak_cnt [t_b][t_j][bin(r)], first index the atom whose state changed (oracle excitation.py)",
    })
}

fn hist_line(step: u64, dt: f64, h: &RxnHist, xh: Option<&XHist>, prof: Option<&RadialProfile>) -> serde_json::Value {
    let mut v = json!({"step": step, "time": step as f64 * dt, "cnt": h.cnt, "du": h.du, "pair": h.pair});
    if let Some(x) = xh {
        v["xcnt"] = json!(x.cnt);
        v["xes"] = json!(x.es);
        v["xdu"] = json!(x.du);
        v["xpair"] = json!(x.pair);
    }
    if let Some(p) = prof {
        v["profile"] = json!({"samples": p.samples, "atoms": p.atoms, "deg": p.deg, "ebond": p.ebond});
        if xh.is_some() {
            v["profile"]["exc"] = json!(p.exc);
        }
    }
    v
}

fn cmd_run(a: RunArgs) -> Result<()> {
    let st = load_state(&a.state, a.sim.run_seed)?;
    let m = &st.meta;
    let gpu = Arc::new(Gpu::new()?);
    let hist_spec = if a.rxn_hist_width > 0.0 {
        let nb = if a.rxn_hist_bins > 0 {
            a.rxn_hist_bins
        } else {
            (m.l / std::f64::consts::SQRT_2 / a.rxn_hist_width).ceil() as u32 + 1
        };
        Some(HistSpec { width: a.rxn_hist_width, nbins: nb })
    } else {
        if a.hist_every > 0 || a.profile_every > 0 {
            bail!("--hist-every / --profile-every need --rxn-hist-width > 0");
        }
        None
    };
    let mut sim = make_sim_hist(&gpu, &st, &a.sim, hist_spec)?;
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
    let (nc_r, ncol) = sim.reaction_grid();
    // physics overrides: the export's (designed/test runs), --k-att, and p_att = 0 for --no-reactions
    let mut overrides = m.physics_overrides();
    if a.sim.k_att.is_some() {
        overrides.insert("k_att".into(), json!(sim.attempt.k_att));
    }
    if !sim.reactions {
        overrides.insert("p_att".into(), json!(0.0));
    }
    let rxn_hist_cfg = match sim.hist {
            Some(h) => json!({"on": true, "file": "rxn_hist.jsonl", "width": h.width, "nbins": h.nd, "nvents": h.nv, "K": h.k,
                "hist_every": a.hist_every, "profile_every": a.profile_every, "du_quantum": 1.0 / 4294967296.0,
                "binning": "torus distance of the reaction point (pair midpoint; Swap centroid of a, b, c) / atom position to the nearest vent centre; bin = floor(r/width), last bin open",
                "layout": "cnt[kind][vent][bin], du[kind][vent][bin] (signed int64, quantum du_quantum kT; > 0 = heat absorbed by chemistry), pair[pk][K*K][bin] (pk 0 Form, 1 Break, 2 Swap bond lost a-b, 3 Swap bond gained b-c; pair lo*K+hi); kind 0 Form, 1 Break, 2 Swap; cumulative since the start of this run",
                "profile": "sums over the samples taken in (previous line, this line]: atoms/deg/ebond [vent][type][bin] (observe.rs RadialProfile)"}),
            None => json!({"on": false}),
        };
    let mut rxn_hist_cfg = rxn_hist_cfg;
    if sim.hist.is_some() && sim.xlaw.on {
        rxn_hist_cfg["excitation"] = json!({
            "fields": "xcnt, xes, xdu, xpair in each rxn_hist.jsonl line; profile.exc",
            "layout": "xcnt[kind][vent][bin], xes[kind][vent][bin] (signed int64: Δ(Σ e·E*) of the events, quantum du_quantum kT), xdu[kind][vent][bin] (signed int64: ΔU_total booked, > 0 = heat absorbed); kind 0 flip up, 1 flip down, 2 coupled Form, 3 coupled Break; xpair[ck][K*K][bin] (ck 0 coupled Form, 1 coupled Break; bonded pair (b, j) types lo*K+hi; summed over vents); profile.exc[vent][type][bin] excited atoms summed over the profile samples (like atoms)",
            "binning": "flip at the atom position x_b, coupled move at the b–j midpoint (the points whose T §6.7 uses); same width, bins and vents as the reaction histogram",
        });
    }
    let x = &sim.xlaw;
    let kl = &sim.lock;
    let li = &sim.light;
    let spec_version = ark_engine::spec_version(x.on, kl.on, &kl.arm, li.on);
    let excitation_cfg = if x.on {
        json!({"on": true, "Estar": x.estar, "G_x": x.g_x, "p_x_effective": x.p_x,
               "p_x_source": if x.test_override { "explicit override (tests only)" } else { "k_att*dt (§6.7, the §6.2 rate)" },
               "source": if m.law_excitation { "export (law_excitation)" } else { "--law-excitation" },
               "engine_support": true,
               "scheme": "§6.7 after the §6.2 sweep, same spatial colouring (§10.3); within a cell (XORDER, id) order"})
    } else {
        json!({"on": false})
    };
    let mut candidate_laws: Vec<String> = if x.on {
        vec!["ADR-0022 (proposed): excited-state carrier, §6.7 excitation channel (spec v0.3-draft)".into()]
    } else {
        vec![]
    };
    // ADR-0023 (spec v0.4; arm F: spec v0.6): the same block as the oracle's config.json "kinetic_lock"
    let kinetic_lock_cfg = if kl.on {
        candidate_laws.push(format!(
            "ADR-0023 (accepted, spec v0.4): kinetic locks, §3.7 + §6.3 arm {}{}", kl.arm,
            if kl.arm_f() { " (the cap of ADR-0025, accepted with light in spec v0.6)" } else { "" }));
        json!({"G1": kl.g1, "arm": kl.arm, "chi": kl.chi, "dG": kl.dg,
               "dG_source": kl.dg_source, "kappa0_cap": if kl.arm_f() { json!(kl.kappa0) } else { json!(null) },
               "law_excitation": x.on, "engine_support": true,
               "source": if m.law_kinetic_lock { "export (law_kinetic_lock)" } else { "--law-kinetic-lock" },
               "dG_f32": "the kernels use ΔG rounded to f32 (tables[736..800])"})
    } else {
        json!(null)
    };
    // ADR-0024 (spec v0.6): the same block as the oracle's config.json "light"
    let light_cfg = if li.on {
        candidate_laws.push("ADR-0024 (accepted with ADR-0025 arm F, spec v0.6): light, §6.7 Flip at the uniform T_L on its own ledger line".into());
        json!({"T_L": li.t_l, "ledger_slot": sim.light_slot(), "engine_support": true,
               "source": if m.law_light { "export (law_light)" } else { "--law-light" },
               "T_L_f32": "the kernels accept the Flip at T_L rounded to f32"})
    } else {
        json!(null)
    };
    rd.write_config(&json!({
        "run_id": run_id, "experiment": a.experiment, "engine": "ark-engine (phase 2: motion + reactions)",
        "spec_version": spec_version, "export_spec_version": m.spec_version,
        "law_excitation": x.on, "excitation": excitation_cfg, "candidate_laws": candidate_laws,
        "law_kinetic_lock": kl.on, "kinetic_lock": kinetic_lock_cfg,
        "law_light": li.on, "light": light_cfg,
        "git_commit": git_commit(&repo_root()),
        "device": gpu.device_string(), "gpu": gpu.describe(),
        "state_dir": a.state.canonicalize().unwrap_or(a.state.clone()),
        "N": m.n, "L": m.l, "density": m.n as f64 / (m.l * m.l), "start_step": s0, "steps": a.steps,
        "run_seed": m.run_seed, "chemistry": m.chemistry, "chemistry_resolved": m.chemistry,
        "vents": m.vents_cfg, "dt": dt, "integrator": m.integrator, "n_obs": a.n_obs, "n_check": a.n_obs,
        "physics": m.physics, "physics_overrides": overrides, "type_counts": m.type_counts,
        "bath_classes": {"names": m.class_names, "T": m.class_t},
        "reactions": {"on": sim.reactions, "k_att": sim.attempt.k_att,
                      "p_att": if sim.reactions { sim.attempt.p_att } else { 0.0 },
                      "p_att_source": if !sim.reactions { "off (--no-reactions)" }
                                      else if sim.attempt.test_override { "explicit override (tests only)" }
                                      else { "k_att*dt (spec v0.2.3 §6.2)" },
                      "grid_cells_per_axis": nc_r, "colours_per_axis": ncol,
                      "cell_side": m.l / nc_r as f64, "colour_sequence": (0..ncol * ncol).collect::<Vec<u32>>(),
                      "scheme": "spatial colouring (spec §10.3); within a cell §6.2 order, sequential"},
        "workgroup_size": sim.wg, "steps_per_submit": sim.steps_per_submit, "reorder_every": sim.reorder_every,
        "subgroups": sim.subgroups,
        "render_every": a.render_every, "render_size": a.render_size,
        "rxn_hist": rxn_hist_cfg,
        "precision": "f32 physics, int64 fixed-point ledger (quantum 2^-32 kT, re-based into i128 host totals)",
        "reproducibility": "bit-exact per (engine build, backend, device) (ADR-0014)",
        "created": rd.started,
    }))?;
    rd.write_progress("running", s0, total, m.n, 0.0, &[], None)?;
    if a.snapshot_every > 0 {
        std::fs::create_dir_all(rd.dir.join("snapshots"))?;
    }
    let frames_dir = rd.dir.join("frames");
    if a.render_every > 0 {
        std::fs::create_dir_all(&frames_dir)?;
    }
    let mut nframe = 0usize;
    let names = &m.class_names;
    let mut ledger_rows: Vec<Vec<Cell>> = vec![];
    let ledger_extra: Vec<&str> = if sim.light.on { vec!["Q_light"] } else { vec![] };
    let mut sps = 0.0;
    let mut latest: Vec<(String, Cell)> = vec![];
    let mut t_rate = Instant::now();
    let mut s_rate = s0;
    let mut last_progress = Instant::now();
    let mut prof = sim.hist.map(|h| RadialProfile::new(h.nv as usize, m.k, h.nd as usize, h.width));
    let hist_path = rd.dir.join("rxn_hist.jsonl");
    let write_hist = |line: serde_json::Value| -> Result<()> {
        use std::io::Write;
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&hist_path)?;
        writeln!(f, "{line}")?;
        Ok(())
    };

    let result: Result<()> = (|| {
        loop {
            let step = sim.step;
            if let Some(p) = prof.as_mut() {
                let is_prof = a.profile_every > 0 && step > s0 && (step - s0) % a.profile_every == 0;
                if is_prof {
                    let pos = sim.read_positions();
                    p.add(&pos, &st.types, &sim.read_bonds(), &m.b, &m.vents, m.l);
                    if sim.xlaw.on {
                        p.add_excited(&pos, &st.types, &sim.read_excited(), &m.vents, m.l);
                    }
                }
                let is_hist = step == s0 || step == total || (a.hist_every > 0 && (step - s0) % a.hist_every == 0);
                if is_hist {
                    let h = sim.read_hist().expect("histogram on");
                    let xh = sim.read_xhist();
                    write_hist(hist_line(step, dt, &h, xh.as_ref(), if a.profile_every > 0 { Some(p) } else { None }))?;
                    p.clear();
                }
            }
            let is_row = step == s0 || step % a.n_obs == 0 || step == total;
            let is_snap = a.snapshot_every > 0 && (step - s0) % a.snapshot_every == 0;
            let is_frame = a.render_every > 0 && (step - s0) % a.render_every == 0;
            if is_row || is_snap || is_frame {
                let led = sim.read_ledger()?;
                if led.bad() != 0 {
                    bail!("numerical blow-up or capacity overflow: {} bad values by step {step}", led.bad());
                }
                let need_pos = is_snap || is_frame || (is_row && (!a.no_density || a.cpu_check));
                // bonds are read at every row for the §2.3 consistency check (bonds_ok)
                let need_bonds = is_snap || is_frame || is_row;
                let pos = if need_pos { Some(sim.read_positions()) } else { None };
                let bonds = if need_bonds { Some(sim.read_bonds()) } else { None };
                if is_snap {
                    std::fs::write(
                        rd.dir.join(format!("snapshots/pos_{step}.f32")),
                        bytemuck::cast_slice(pos.as_ref().unwrap()),
                    )?;
                    std::fs::write(
                        rd.dir.join(format!("snapshots/bonds_{step}.i32")),
                        bytemuck::cast_slice(bonds.as_ref().unwrap()),
                    )?;
                }
                if is_frame {
                    let cv = render::draw_frame(
                        pos.as_ref().unwrap(),
                        &st.types,
                        bonds.as_ref().unwrap(),
                        m.l,
                        &m.vents,
                        a.render_size,
                    );
                    cv.write_png(&render::frame_path(&frames_dir, nframe))?;
                    nframe += 1;
                }
                if is_row {
                    let now = Instant::now();
                    if step > s_rate {
                        sps = (step - s_rate) as f64 / now.duration_since(t_rate).as_secs_f64();
                    }
                    t_rate = now;
                    s_rate = step;
                    let u_fix = led.q[Q_U];
                    let ub_fix = led.u_booked_fix(sim.u0_fix);
                    let u = unfix128(u_fix);
                    let ub = unfix128(ub_fix);
                    let err = unfix128(u_fix - ub_fix).abs();
                    let tol = m.physics.ledger_rtol * u.abs().max(1.0);
                    // vent classes only: the ADR-0024 light line (slot m.class_t.len()) is reported apart
                    let q_hot: f64 = (1..m.class_t.len().min(MAX_CLASSES)).map(|c| led.q_class(c)).sum();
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
                    let q_light = sim.light_slot().map(|c| led.q_class(c));
                    if let Some(ql) = q_light {
                        // ADR-0024 light line (> 0 = absorbed) and its entropy term −Q_L/T_L (§8.4)
                        row.push(("Q_light".into(), Cell::F(ql)));
                        row.push(("entropy_prod_light".into(), Cell::F(-ql / sim.light.t_l)));
                    }
                    let mld = match (&pos, a.no_density) {
                        (Some(p), false) => max_local_density(&to_f64(p), m.l, 1.0) as i64,
                        _ => -1,
                    };
                    let ms = match (&bonds, a.no_molecules) {
                        (Some(b), false) => Some(molecule_stats(&st.types, b, m.k)),
                        _ => None,
                    };
                    let obs = |f: &dyn Fn(&ark_engine::observe::MolStats) -> u64| ms.as_ref().map(|s| f(s) as i64).unwrap_or(-1);
                    let ev = sim.read_events();
                    row.extend([
                        ("R_integrator".into(), Cell::F(led.r())),
                        ("ledger_error".into(), Cell::F(err)),
                        ("entropy_prod".into(), Cell::F(led.s())),
                        ("n_bonds".into(), Cell::I(obs(&|s| s.n_bonds))),
                        ("n_molecules".into(), Cell::I(obs(&|s| s.n_molecules))),
                        ("n_distinct".into(), Cell::I(obs(&|s| s.n_distinct))),
                        ("largest_molecule".into(), Cell::I(obs(&|s| s.largest))),
                        ("max_local_density".into(), Cell::I(mld)),
                        ("form_events".into(), Cell::I(ev.form_events() as i64)),
                        ("break_events".into(), Cell::I(ev.break_events() as i64)),
                        ("swap_events".into(), Cell::I(ev.swap_events() as i64)),
                        ("steps_per_sec".into(), Cell::F((sps * 100.0).round() / 100.0)),
                    ]);
                    if sim.xlaw.on {
                        // ADR-0022 observables (read-only): U and U_booked above are U_total (§4.4)
                        let exc = sim.read_excited();
                        row.push(("U_excited".into(), Cell::F(excited_energy_f64(&st.types, &exc, &sim.xlaw.estar))));
                        let mut nex = vec![0i64; m.k];
                        for (i, &e) in exc.iter().enumerate() {
                            nex[st.types[i] as usize] += e as i64;
                        }
                        for (t, c) in nex.iter().enumerate() {
                            row.push((format!("n_excited_t{t}"), Cell::I(*c)));
                        }
                        let xe = sim.read_xevents().unwrap();
                        row.extend([
                            ("flip_up_events".into(), Cell::I(xe.flip_up() as i64)),
                            ("flip_down_events".into(), Cell::I(xe.flip_down() as i64)),
                            ("xform_events".into(), Cell::I(xe.xform() as i64)),
                            ("xbreak_events".into(), Cell::I(xe.xbreak() as i64)),
                        ]);
                    }
                    if a.cpu_check {
                        let p = pos.as_ref().unwrap();
                        let b = bonds.as_ref().unwrap();
                        let ux = if sim.xlaw.on {
                            excited_energy_f64(&st.types, &sim.read_excited(), &sim.xlaw.estar)
                        } else {
                            0.0
                        };
                        row.push(("U_cpu_f64".into(), Cell::F(total_energy_f64(&st, &to_f64(p), b) + ux)));
                    }
                    rd.append_metrics(&row)?;
                    if a.molecules_log {
                        if let Some(s) = &ms {
                            let hist: serde_json::Map<String, serde_json::Value> = s
                                .size_hist
                                .iter()
                                .enumerate()
                                .filter(|(_, &c)| c > 0)
                                .map(|(k, &c)| (k.to_string(), json!(c)))
                                .collect();
                            let n_comp: u64 = s.size_hist.iter().sum();
                            let line = json!({"step": step, "n_comp": n_comp, "size_hist": hist,
                                              "bonds_by_pair": s.bonds_by_pair});
                            use std::io::Write;
                            let mut f = std::fs::OpenOptions::new()
                                .create(true)
                                .append(true)
                                .open(rd.dir.join("molecules.jsonl"))?;
                            writeln!(f, "{line}")?;
                        }
                    }
                    let atoms = sim.check_atoms(&st.types);
                    let bcons = ark_engine::observe::bonds_consistent(bonds.as_ref().unwrap(), &st.types, &m.valence);
                    let ok = err <= tol;
                    let mut lrow = vec![
                        Cell::I(step as i64),
                        Cell::F(u),
                        Cell::F(ub),
                        Cell::F(err),
                        Cell::F(tol),
                        Cell::I(ok as i64),
                        Cell::I(atoms.is_ok() as i64),
                        Cell::I(bcons.is_ok() as i64),
                    ];
                    if let Some(ql) = q_light {
                        lrow.push(Cell::F(ql)); // ADR-0024: included in U_booked (§8.3)
                    }
                    ledger_rows.push(lrow);
                    latest = row;
                    if !ok {
                        rd.write_ledger(&ledger_rows, &ledger_extra)?;
                        bail!("§8.3 ledger identity violated at step {step}: |U - U_booked| = {err}");
                    }
                    if let Err(e) = atoms {
                        rd.write_ledger(&ledger_rows, &ledger_extra)?;
                        bail!("§2.2 atom conservation violated at step {step}: {e}");
                    }
                    if let Err(e) = bcons {
                        rd.write_ledger(&ledger_rows, &ledger_extra)?;
                        bail!("§2.3 bond table inconsistent at step {step}: {e}");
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
            if a.render_every > 0 {
                target = target.min(s0 + next_mult(sim.step - s0, a.render_every));
            }
            if sim.hist.is_some() {
                for k in [a.hist_every, a.profile_every] {
                    if k > 0 {
                        target = target.min(s0 + next_mult(sim.step - s0, k));
                    }
                }
            }
            sim.advance(target - sim.step);
        }
        let pos = sim.read_positions();
        let bonds = sim.read_bonds();
        let fs = rd.dir.join("final_state");
        // the final state carries the run's k_att (and the matching derived p_att, v0.2.2 readers)
        let mut stf = st.clone();
        stf.meta.physics.k_att = sim.attempt.k_att;
        if !sim.attempt.test_override {
            stf.meta.physics.p_att = Some(sim.attempt.p_att);
        }
        let exc = if sim.xlaw.on {
            // ADR-0022: the final state carries e and the law flag (a --law-excitation run resumes with it)
            stf.meta.law_excitation = true;
            stf.meta.spec_version = ark_engine::SPEC_VERSION_EXCITATION.into();
            Some(sim.read_excited())
        } else {
            None
        };
        if sim.lock.on {
            // ADR-0023: the final state carries the law, its arm and the ΔG table actually used
            stf.meta.law_kinetic_lock = true;
            stf.meta.kinetic_lock_arm = Some(sim.lock.arm.clone());
            stf.meta.dg = sim.lock.dg.clone();
            if let Some(c) = &sim.lock.chi {
                stf.meta.chi = c.clone();
            }
            stf.meta.spec_version = ark_engine::spec_version(sim.xlaw.on, true, &sim.lock.arm, false).into();
        }
        if sim.light.on {
            // ADR-0024: the final state carries the light flag (a --law-light run resumes with it)
            stf.meta.law_light = true;
            stf.meta.spec_version = ark_engine::spec_version(sim.xlaw.on, sim.lock.on, &sim.lock.arm, true).into();
        }
        stf.write_with(&fs, &pos, &bonds, exc.as_deref(), sim.step)?;
        let mut evj = events_json(&sim.read_events());
        if let Some(xe) = sim.read_xevents() {
            evj["excitation"] = xevents_json(&xe);
        }
        std::fs::write(fs.join("events.json"), serde_json::to_string(&evj)?)?;
        rd.write_ledger(&ledger_rows, &ledger_extra)?;
        if nframe > 1 {
            let media = rd.dir.join("media");
            std::fs::create_dir_all(&media)?;
            match render::write_mp4(&frames_dir, &media.join("run.mp4"), 12) {
                Some(p) => {
                    println!("mp4: {}", p.display());
                    if a.prune_frames {
                        for k in 0..nframe - 1 {
                            let _ = std::fs::remove_file(render::frame_path(&frames_dir, k));
                        }
                    }
                }
                None => println!("mp4: ffmpeg not available or failed; frames in {}", frames_dir.display()),
            }
        }
        Ok(())
    })();
    match result {
        Ok(()) => {
            rd.write_progress("done", sim.step, total, m.n, sps, &latest, None)?;
            println!("{}", rd.dir.display());
            Ok(())
        }
        Err(e) => {
            let _ = rd.write_ledger(&ledger_rows, &ledger_extra);
            rd.write_progress("failed", sim.step, total, m.n, sps, &latest, Some(&format!("{e}")))?;
            Err(e)
        }
    }
}

/// Equilibrium sampling for the oracle comparison (tools/compare_rxn.py): for each run
/// seed, burn in, then every `every` steps record n_bonds, bonds by type pair, the
/// molecule-size histogram, molecule counts and (optionally) the P(bonded | r) pair
/// histogram; plus the event counters over the sampling window.
#[allow(clippy::too_many_arguments)]
fn cmd_sample(
    dir: &Path,
    seeds: &[u64],
    burn: u64,
    steps: u64,
    every: u64,
    pair_hist: bool,
    out: &Path,
    a: &SimArgs,
) -> Result<()> {
    let gpu = Arc::new(Gpu::new()?);
    let mut runs = vec![];
    for &seed in seeds {
        let t0 = Instant::now();
        let st = load_state(dir, Some(seed))?;
        let m = &st.meta;
        let mut sim = make_sim(&gpu, &st, a)?;
        sim.advance(burn);
        let ev0 = sim.read_events();
        let nb = sim.params.nbins as usize;
        let mut n_bonds = vec![];
        let mut n_mol = vec![];
        let mut largest = vec![];
        let mut n_distinct = vec![];
        let mut u = vec![];
        let mut pairs: Vec<Vec<u64>> = vec![];
        let mut size_hist: Vec<u64> = vec![];
        let mut n_exc: Vec<Vec<u64>> = vec![];
        let xev0 = sim.read_xevents();
        // pair histogram per block (10 blocks over the window) for block-bootstrap errors
        let nsamp = steps / every;
        let nblk = 10usize;
        let mut ph = vec![[vec![0.0; nb], vec![0.0; nb], vec![0.0; nb]]; nblk];
        for si in 0..nsamp {
            sim.advance(every);
            let bonds = sim.read_bonds();
            let ms = molecule_stats(&st.types, &bonds, m.k);
            n_bonds.push(ms.n_bonds);
            n_mol.push(ms.n_molecules);
            largest.push(ms.largest);
            n_distinct.push(ms.n_distinct);
            pairs.push(ms.bonds_by_pair.clone());
            if size_hist.len() < ms.size_hist.len() {
                size_hist.resize(ms.size_hist.len(), 0);
            }
            for (s, c) in ms.size_hist.iter().enumerate() {
                size_hist[s] += c;
            }
            let led = sim.read_ledger()?;
            if led.bad() != 0 {
                bail!("bad values ({}) in seed {seed}", led.bad());
            }
            u.push(led.u());
            if sim.xlaw.on {
                n_exc.push(sim.excited_by_type(&st.types));
            }
            if pair_hist {
                let pos = to_f64(&sim.read_positions());
                let h = pair_bond_histogram(&st, &pos, &bonds, nb);
                let blk = (si as usize * nblk / nsamp as usize).min(nblk - 1);
                for q in 0..3 {
                    for b in 0..nb {
                        ph[blk][q][b] += h[q][b];
                    }
                }
            }
        }
        let ev1 = sim.read_events();
        let diff = |x: &[u64], y: &[u64]| x.iter().zip(y).map(|(a, b)| a - b).collect::<Vec<u64>>();
        let xwin = match (sim.read_xevents(), &xev0) {
            (Some(x1), Some(x0)) => json!({"totals": diff(&x1.totals, &x0.totals), "xflip": diff(&x1.flip, &x0.flip),
                                           "xform": diff(&x1.form, &x0.form), "xbreak": diff(&x1.brk, &x0.brk)}),
            _ => json!(null),
        };
        let el = t0.elapsed().as_secs_f64();
        println!(
            "seed {seed}: {} samples, mean bonded fraction {:.4}, {:.1}s",
            nsamp,
            2.0 * n_bonds.iter().sum::<u64>() as f64 / (n_bonds.len().max(1) * m.n) as f64,
            el
        );
        runs.push(json!({
            "seed": seed, "start_step": m.step, "burn": burn, "steps": steps, "every": every,
            "n_bonds": n_bonds, "n_molecules": n_mol, "largest_molecule": largest, "n_distinct": n_distinct,
            "U": u, "bonds_by_pair": pairs, "size_hist": size_hist,
            "pair_hist_blocks": if pair_hist {
                json!(ph.iter().map(|b| json!({"n_bonded": b[0], "n_unbonded": b[1], "p_sum": b[2]})).collect::<Vec<_>>())
            } else {
                json!(null)
            },
            "events_window": {"totals": diff(&ev1.totals, &ev0.totals), "form": diff(&ev1.form, &ev0.form),
                               "break": diff(&ev1.brk, &ev0.brk), "swap_total": ev1.swap_events() - ev0.swap_events()},
            "n_excited_by_type": if sim.xlaw.on { json!(n_exc) } else { json!(null) },
            "xevents_window": xwin,
            "seconds": el,
        }));
    }
    let st = State::load(dir)?;
    let doc = json!({
        "engine": "ark-engine", "device": gpu.device_string(), "git_commit": git_commit(&repo_root()),
        "state": dir, "N": st.meta.n, "L": st.meta.l, "K": st.meta.k, "colours": a.colours,
        "reactions": !a.no_reactions,
        "spec_version": ark_engine::spec_version(st.meta.excitation(a.law_excitation, a.k_att)?.on,
                                                 st.meta.kinetic_lock(a.law_kinetic_lock, a.kinetic_lock_arm.as_deref())?.on,
                                                 &st.meta.kinetic_lock(a.law_kinetic_lock, a.kinetic_lock_arm.as_deref())?.arm,
                                                 st.meta.light(a.law_light, st.meta.excitation(a.law_excitation, a.k_att)?.on)?.on),
        "kinetic_lock_arm": st.meta.kinetic_lock(a.law_kinetic_lock, a.kinetic_lock_arm.as_deref())?.arm,
        "k_att": st.meta.attempt(a.k_att, None)?.k_att, "p_att": st.meta.attempt(a.k_att, None)?.p_att,
        "runs": runs,
    });
    std::fs::write(out, serde_json::to_string(&doc)?)?;
    println!("{}", out.display());
    Ok(())
}

fn cmd_bench(
    states: &[PathBuf],
    steps: u64,
    warm: u64,
    wgs: &[u32],
    sps_override: Option<u32>,
    no_reactions: bool,
    frozen: bool,
    law_excitation: bool,
    law_kinetic_lock: bool,
    kinetic_lock_arm: Option<String>,
    law_light: bool,
) -> Result<()> {
    let gpu = Arc::new(Gpu::new()?);
    println!("adapter: {}", gpu.describe());
    println!("| N | L | wg | reactions | excitation | kinetic lock | light | steps/s | atom-steps/s | ms/step |");
    println!("|---|---|---|---|---|---|---|---|---|---|");
    for dir in states {
        let st = State::load(dir)?;
        for &wg in wgs {
            let opts = SimOptions {
                wg: Some(wg),
                reactions: if no_reactions { Some(false) } else { None },
                law_excitation,
                law_kinetic_lock,
                kinetic_lock_arm: kinetic_lock_arm.clone(),
                law_light,
                ..Default::default()
            };
            let mut sim = GpuSim::new_opts(gpu.clone(), &st, opts)?;
            if let Some(k) = sps_override {
                sim.steps_per_submit = k;
            }
            sim.advance(warm);
            sim.sync();
            sim.read_ledger()?;
            let ev0 = sim.read_events();
            let t = Instant::now();
            if frozen {
                sim.advance_frozen(steps);
            } else {
                sim.advance(steps);
            }
            sim.sync();
            let led = sim.read_ledger()?;
            let el = t.elapsed().as_secs_f64();
            if led.bad() != 0 {
                bail!("blow-up during benchmark ({} bad values)", led.bad());
            }
            let ev = sim.read_events();
            let r = steps as f64 / el;
            println!(
                "| {} | {:.1} | {} | {} | {} | {} | {} | {:.0} | {:.3e} | {:.3} |",
                st.meta.n,
                st.meta.l,
                wg,
                sim.reactions,
                sim.x_run,
                if sim.lock.on { format!("arm {}", sim.lock.arm) } else { "off".into() },
                if sim.light.on { format!("T_L {}", sim.light.t_l) } else { "off".into() },
                r,
                r * st.meta.n as f64,
                1e3 / r
            );
            eprintln!(
                "{}",
                json!({"N": st.meta.n, "wg": wg, "steps": steps, "steps_per_sec": r, "steps_per_submit": sim.steps_per_submit,
                       "reactions": sim.reactions, "attempts": ev.totals[0] - ev0.totals[0],
                       "accepted": (ev.totals[1] + ev.totals[2] + ev.totals[3]) - (ev0.totals[1] + ev0.totals[2] + ev0.totals[3])})
            );
        }
    }
    Ok(())
}
