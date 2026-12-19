//! GPU validation against the oracle (fixtures in engine/testdata, made by
//! engine/tools/export_oracle_state.py). Needs a GPU adapter; set
//! ARK_SKIP_GPU_TESTS=1 to skip on machines without one.

use ark_engine::gpu::Gpu;
use ark_engine::observe::{to_f64, total_energy_f64};
use ark_engine::philox::{fix, philox4x32_10};
use ark_engine::sim::{GpuSim, Q_U};
use ark_engine::state::State;
use ark_engine::validate;
use std::path::PathBuf;
use std::sync::{Arc, OnceLock};

fn fixture(name: &str) -> State {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata").join(name);
    State::load(&p).unwrap_or_else(|e| panic!("fixture {name}: {e:#} (run engine/tools/export_oracle_state.py)"))
}

fn gpu() -> Option<Arc<Gpu>> {
    static G: OnceLock<Option<Arc<Gpu>>> = OnceLock::new();
    G.get_or_init(|| {
        if std::env::var("ARK_SKIP_GPU_TESTS").is_ok() {
            return None;
        }
        Some(Arc::new(Gpu::new().expect("no GPU adapter (set ARK_SKIP_GPU_TESTS=1 to skip)")))
    })
    .clone()
}

macro_rules! need_gpu {
    () => {
        match gpu() {
            Some(g) => g,
            None => return,
        }
    };
}

/// Validation 1: Philox words bit-identical to the oracle and to Random123.
#[test]
fn philox_bit_exact() {
    let g = need_gpu!();
    let st = fixture("n4000");
    let sim = GpuSim::new(g.clone(), &st, None).unwrap();
    let r = validate::philox(&sim, &st).unwrap();
    assert_eq!(r.word_mismatches, 0, "{r:?}");
    assert_eq!(r.u24_mismatches, 0, "{r:?}");
    assert!(r.normal_max_abs_err < 1e-5, "{r:?}");
    // and a large random sweep against the CPU implementation
    let items: Vec<([u32; 2], [u32; 4])> = (0..4000u32)
        .map(|i| {
            let w = philox4x32_10([i, 0xA5A5, 7, 0], [1, 2]);
            ([w[0], w[1]], [w[2], w[3], i, i.wrapping_mul(2654435761)])
        })
        .collect();
    for (k, (words, _, _)) in sim.gpu_philox(&items).iter().enumerate() {
        assert_eq!(*words, philox4x32_10(items[k].1, items[k].0), "item {k}");
    }
}

/// §10.4 fixed-point conversion is bit-identical on GPU and CPU.
#[test]
fn fixed_point_conversion() {
    let g = need_gpu!();
    let st = fixture("n4000");
    let sim = GpuSim::new(g, &st, None).unwrap();
    let mut xs: Vec<f32> = vec![0.0, -0.0, 1.0, -1.0, 0.5, -2.25, 1e-12, -1e-12, 2.3283064e-10, -2.3283064e-10,
                                3.0e9, -3.0e9, f32::INFINITY, f32::NAN, 2147483520.0, -2147483520.0, 1.0e-40];
    for i in 0..3000u32 {
        let w = philox4x32_10([i, 1, 2, 3], [9, 9]);
        let mant = (w[0] >> 8) as f32 / 16_777_216.0 - 0.5;
        let e = (w[1] % 60) as i32 - 40;
        xs.push(mant * 2f32.powi(e));
    }
    for (k, (q, bad)) in sim.gpu_fix(&xs).iter().enumerate() {
        match fix(xs[k]) {
            Some(v) => {
                assert!(!bad, "x = {:e} flagged", xs[k]);
                assert_eq!(*q, v, "x = {:e}", xs[k]);
            }
            None => assert!(*bad, "x = {:e} not flagged", xs[k]),
        }
    }
}

/// Validation 2: forces and U vs the oracle (f64) at the same state.
#[test]
fn forces_match_oracle() {
    let g = need_gpu!();
    for name in ["n4000", "n4000v"] {
        let st = fixture(name);
        for wg in [64, 256] {
            let sim = GpuSim::new(g.clone(), &st, Some(wg)).unwrap();
            let r = validate::forces(&sim, &st).unwrap();
            println!("{name} wg{wg}: {r:?}");
            assert!(r.force_rel_rms < 1e-5, "{name}: {r:?}");
            assert!(r.force_rel_max < 1e-3, "{name}: {r:?}");
            assert!(r.u_rel_err < 1e-6, "{name}: {r:?}");
        }
    }
}

/// Short trajectories (same Philox counters) stay close to the oracle; ledger agrees.
#[test]
fn trajectory_tracks_oracle() {
    let g = need_gpu!();
    for name in ["n4000", "n4000v"] {
        let st = fixture(name);
        let mut sim = GpuSim::new(g.clone(), &st, None).unwrap();
        let reps = validate::trajectory(&mut sim, &st).unwrap();
        assert_eq!(reps.len(), 3);
        for r in &reps {
            println!("{name}: {r:?}");
            let tol = match r.steps {
                1 => 2e-5,
                10 => 5e-5,
                _ => 2e-4,
            };
            assert!(r.rms_dx < tol, "{name}: {r:?}");
            assert!((r.u_gpu - r.u_oracle).abs() < 1e-5 * r.u_oracle.abs() + 0.05, "{name}: {r:?}");
            for (o, gq) in &r.q_classes {
                assert!((o - gq).abs() < 0.05, "{name}: {r:?}");
            }
            assert!((r.r.0 - r.r.1).abs() < 0.05, "{name}: {r:?}");
        }
    }
}

/// §8.3 ledger identity holds exactly in fixed point, and U agrees with a float64 recompute.
#[test]
fn ledger_closes() {
    let g = need_gpu!();
    let st = fixture("n4000v");
    let mut sim = GpuSim::new(g, &st, None).unwrap();
    for _ in 0..4 {
        sim.advance(250);
        let led = sim.read_ledger().unwrap();
        assert_eq!(led.bad(), 0);
        assert_eq!(led.q[Q_U], led.u_booked_fix(sim.u0_fix), "fixed-point identity broken");
        let u64 = total_energy_f64(&st, &to_f64(&sim.read_positions()));
        assert!((led.u() - u64).abs() < 1e-5 * u64.abs(), "U fixed {} vs f64 {}", led.u(), u64);
    }
}

/// Validation 4: two runs with the same seed are bit-identical — and also across workgroup
/// sizes, submit chunking, storage-reorder schedules and subgroup vs workgroup reductions.
#[test]
fn determinism() {
    let g = need_gpu!();
    let st = fixture("n4000v");
    let run = |wg: u32, chunk: u32, reorder: u32, sg: bool| {
        let mut sim = GpuSim::new_with(g.clone(), &st, Some(wg), sg).unwrap();
        sim.steps_per_submit = chunk;
        sim.reorder_every = reorder;
        if wg == 32 {
            sim.max_wg_dim = 7; // force 2-D dispatch splitting (used for N > 65535·wg)
        }
        sim.advance(600);
        let pos = sim.read_positions();
        let (f, e) = sim.read_forces();
        (pos, f, e, sim.read_ledger().unwrap())
    };
    let bits = |v: &[[f32; 2]]| v.iter().flat_map(|p| [p[0].to_bits(), p[1].to_bits()]).collect::<Vec<_>>();
    let a = run(64, 250, 200, true);
    let b = run(64, 250, 200, true);
    assert_eq!(bits(&a.0), bits(&b.0), "positions differ between identical runs");
    assert_eq!(bits(&a.1), bits(&b.1));
    assert_eq!(a.3, b.3, "ledger differs between identical runs");
    for (wg, chunk, reorder, sg) in [(256, 37, 7, false), (128, 600, 0, true), (64, 1, 1, false), (32, 50, 13, true)] {
        let c = run(wg, chunk, reorder, sg);
        let tag = format!("wg {wg}, chunk {chunk}, reorder {reorder}, subgroups {sg}");
        assert_eq!(bits(&a.0), bits(&c.0), "positions differ: {tag}");
        assert_eq!(bits(&a.1), bits(&c.1), "forces differ: {tag}");
        assert!(a.2.iter().zip(c.2.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "energies differ: {tag}");
        assert_eq!(a.3, c.3, "ledger differs: {tag}");
    }
}
