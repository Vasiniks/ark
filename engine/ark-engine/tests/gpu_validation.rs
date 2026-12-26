//! GPU validation against the oracle (fixtures in engine/testdata, made by
//! engine/tools/export_oracle_state.py). Needs a GPU adapter; set
//! ARK_SKIP_GPU_TESTS=1 to skip on machines without one.

use ark_engine::gpu::Gpu;
use ark_engine::observe::{excited_energy_f64, to_f64, total_energy_f64};
use ark_engine::philox::{fix, philox4x32_10};
use ark_engine::observe::molecule_stats;
use ark_engine::observe::RadialProfile;
use ark_engine::sim::{BarrierQuery, Events, GpuSim, HistSpec, SimOptions, Q_U};
use std::collections::HashMap;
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
        // the oracle trajectories were made with p_att = 0 (bonds frozen)
        let opts = SimOptions { reactions: Some(false), ..Default::default() };
        let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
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

/// §8.3 ledger identity holds exactly in fixed point with reactions on (vents: three bath
/// classes), U agrees with a float64 recompute from the current bonds, and the int64
/// accumulators survive re-basing.
#[test]
fn ledger_closes() {
    let g = need_gpu!();
    let st = fixture("n4000v");
    let mut sim = GpuSim::new(g, &st, None).unwrap();
    assert!(sim.reactions);
    sim.rebase_every = 300; // exercise re-basing between reads
    let b0 = molecule_stats(&st.types, &sim.read_bonds(), st.meta.k).n_bonds;
    for _ in 0..4 {
        sim.advance(250);
        let led = sim.read_ledger().unwrap();
        assert_eq!(led.bad(), 0);
        assert_eq!(led.q[Q_U], led.u_booked_fix(sim.u0_fix), "fixed-point identity broken");
        let bonds = sim.read_bonds();
        let u64 = total_energy_f64(&st, &to_f64(&sim.read_positions()), &bonds);
        assert!((led.u() - u64).abs() < 1e-5 * u64.abs(), "U fixed {} vs f64 {}", led.u(), u64);
    }
    let ev = sim.read_events();
    assert!(ev.totals[1] > 0 && ev.totals[2] > 0 && ev.totals[3] > 0, "no reactions: {:?}", ev.totals);
    let b1 = molecule_stats(&st.types, &sim.read_bonds(), st.meta.k).n_bonds;
    assert_eq!(b1 as i64 - b0 as i64, ev.totals[1] as i64 - ev.totals[2] as i64, "bond count vs form - break");
}

/// Bond table invariants after many reaction sweeps: symmetric rows, ascending ids, no
/// duplicates, degree ≤ valence, partner slots consistent; event bookkeeping consistent.
#[test]
fn reactions_consistent() {
    let g = need_gpu!();
    for name in ["n4000", "n4000v"] {
        let st = fixture(name);
        let mut sim = GpuSim::new(g.clone(), &st, None).unwrap();
        sim.advance(1500);
        let bonds = sim.read_bonds();
        let n = bonds.len();
        for i in 0..n {
            let row = bonds[i];
            let deg = row.iter().take_while(|&&j| j >= 0).count();
            assert!(row[deg..].iter().all(|&j| j == -1), "{name}: row {i} not -1 padded: {row:?}");
            assert!(deg as i64 <= st.meta.valence[st.types[i] as usize], "{name}: atom {i} over valence");
            for q in 0..deg {
                let j = row[q];
                assert!(j as usize != i, "{name}: self bond {i}");
                if q > 0 {
                    assert!(row[q - 1] < j, "{name}: row {i} not ascending: {row:?}");
                }
                assert!(bonds[j as usize].contains(&(i as i32)), "{name}: bond {i}-{j} not symmetric");
            }
        }
        let (ids, by_slot, bslot) = sim.read_bslots();
        for s in 0..n {
            for q in 0..4 {
                if by_slot[s][q] >= 0 {
                    assert_eq!(ids[bslot[s][q] as usize] as i32, by_slot[s][q], "{name}: partner slot mismatch");
                }
            }
        }
        let ev: Events = sim.read_events();
        let t = ev.totals;
        assert_eq!(t[0], t[4] + t[5], "{name}: attempts != pair + swap proposals");
        assert_eq!(t[0], t[1] + t[2] + t[3] + t[6] + t[7], "{name}: attempts != outcomes");
        assert_eq!(ev.form_events(), t[1]);
        assert_eq!(ev.break_events(), t[2]);
        assert_eq!(ev.swap_events(), t[3]);
        // p_att = 0.1: attempts ≈ 0.1 N per sweep
        let mean = t[0] as f64 / 1500.0 / n as f64;
        assert!((mean - 0.1).abs() < 0.002, "{name}: attempt rate {mean}");
        println!("{name}: {:?}", t);
    }
}

/// Validation (a) + (c): with positions frozen, reaction sweeps alone (coloured scheme)
/// sample bond states with Boltzmann weights (oracle tests/test_detailed_balance.py).
/// The fixtures use p_att = 0.2, the §6.2 maximum (v0.2.3); as in the oracle test, one
/// sample is taken every SWEEPS_PER_SAMPLE = 5 sweeps (5 × 0.2 = the former p_att = 1 per
/// sample), after a 2500-sweep burn-in, so `nsamples` keeps the former statistical power.
fn detailed_balance(name: &str, colours: u32, nsamples: u64, tvd_tol: f64) {
    const SWEEPS_PER_SAMPLE: u64 = 5;
    let g = need_gpu!();
    let st = fixture(name);
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata").join(name);
    let ref_: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(dir.join("boltzmann.json")).unwrap()).unwrap();
    let clusters = ref_["clusters"].as_array().unwrap();
    let opts = SimOptions { colours, ..Default::default() };
    let mut sim = GpuSim::new_opts(g, &st, opts).unwrap();
    assert!(sim.attempt.p_att <= 0.2 && sim.attempt.p_att > 0.0, "{name}: p_att {}", sim.attempt.p_att);
    let (nc_r, ncol) = sim.reaction_grid();
    // local state key: sorted list of bonded local pairs (atom positions within the cluster)
    let atoms: Vec<Vec<i32>> = clusters
        .iter()
        .map(|c| c["atoms"].as_array().unwrap().iter().map(|a| a.as_i64().unwrap() as i32).collect())
        .collect();
    let local = |ids: &[i32], pairs: &[(i32, i32)]| {
        let mut k: Vec<(usize, usize)> = pairs
            .iter()
            .map(|&(i, j)| {
                let a = ids.iter().position(|&x| x == i).unwrap();
                let b = ids.iter().position(|&x| x == j).unwrap();
                (a.min(b), a.max(b))
            })
            .collect();
        k.sort();
        k
    };
    let exact: Vec<HashMap<Vec<(usize, usize)>, f64>> = clusters
        .iter()
        .zip(&atoms)
        .map(|(c, ids)| {
            c["states"]
                .as_array()
                .unwrap()
                .iter()
                .map(|s| {
                    let pairs: Vec<(i32, i32)> = s["bonds"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|p| (p[0].as_i64().unwrap() as i32, p[1].as_i64().unwrap() as i32))
                        .collect();
                    (local(ids, &pairs), s["p"].as_f64().unwrap())
                })
                .collect()
        })
        .collect();
    sim.advance_frozen(500 * SWEEPS_PER_SAMPLE);
    let mut counts: Vec<HashMap<Vec<(usize, usize)>, u64>> = vec![HashMap::new(); atoms.len()];
    let mut outside = 0u64;
    sim.frozen_bond_samples(nsamples, SWEEPS_PER_SAMPLE, 500, |bonds| {
        for (c, ids) in atoms.iter().enumerate() {
            let mut pairs = vec![];
            for &i in ids {
                for &j in &bonds[i as usize] {
                    if j < 0 {
                        break;
                    }
                    if !ids.contains(&j) {
                        outside += 1;
                    } else if i < j {
                        pairs.push((i, j));
                    }
                }
            }
            *counts[c].entry(local(ids, &pairs)).or_insert(0) += 1;
        }
    });
    assert_eq!(outside, 0, "bonds between clusters");
    let led = sim.read_ledger().unwrap();
    assert_eq!(led.bad(), 0);
    let ev = sim.read_events();
    assert!(ev.totals[3] > 0, "no Swaps accepted");
    // per cluster and pooled total variation distance
    let nc = atoms.len();
    let mut pooled: HashMap<Vec<(usize, usize)>, (f64, f64)> = HashMap::new();
    let mut worst = 0.0f64;
    for c in 0..nc {
        let mut tvd = 0.0;
        for (k, p) in &exact[c] {
            let f = *counts[c].get(k).unwrap_or(&0) as f64 / nsamples as f64;
            tvd += 0.5 * (f - p).abs();
            let e = pooled.entry(k.clone()).or_insert((0.0, 0.0));
            e.0 += f / nc as f64;
            e.1 += p / nc as f64;
        }
        for k in counts[c].keys() {
            assert!(exact[c].contains_key(k), "cluster {c}: state {k:?} violates valence or r_react");
        }
        worst = worst.max(tvd);
    }
    let tvd: f64 = pooled.values().map(|(f, p)| 0.5 * (f - p).abs()).sum();
    let ntot = (nsamples * nc as u64) as f64;
    let mut top: Vec<_> = pooled.iter().collect();
    top.sort_by(|a, b| b.1 .1.partial_cmp(&a.1 .1).unwrap());
    println!(
        "{name} (grid {nc_r}x{nc_r}, {ncol} colours/axis, p_att {}): {nc} clusters x {nsamples} samples \
         (every {SWEEPS_PER_SAMPLE} sweeps), pooled TVD {tvd:.4}, \
         worst cluster TVD {worst:.4}, events {:?}",
        sim.attempt.p_att,
        ev.totals
    );
    for (k, (f, p)) in top.iter().take(6) {
        let se = (p * (1.0 - p) / ntot).sqrt();
        println!("  state {k:?}: f = {f:.5}, p = {p:.5}, z = {:.2}", (f - p) / se);
        assert!((f - p).abs() < 5.0 * 3.0 * se + 1e-3, "{name}: state {k:?} f {f} vs p {p}");
    }
    assert!(tvd < tvd_tol, "{name}: pooled TVD {tvd}");
}

#[test]
fn detailed_balance_t1() {
    detailed_balance("db_t1", 2, 30_000, 0.012);
}

#[test]
fn detailed_balance_t1_three_colours() {
    detailed_balance("db_t1", 3, 30_000, 0.012);
}

#[test]
fn detailed_balance_t25() {
    detailed_balance("db_t25", 2, 30_000, 0.012);
}

/// The oracle's own geometry (one cluster, L = 12, a single reaction cell = sequential).
#[test]
fn detailed_balance_single_cluster() {
    detailed_balance("db1_t1", 2, 120_000, 0.02);
}

/// Validation 4 / phase 2 (d): two runs with the same seed are bit-identical (positions,
/// forces, energies, ledger, bond table, event counters) — also across workgroup sizes,
/// submit chunking, storage-reorder schedules and subgroup vs workgroup reductions.
/// Reactions are on (p_att = 0.1, vents).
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
        (pos, f, e, sim.read_ledger().unwrap(), sim.read_bonds(), sim.read_events())
    };
    let bits = |v: &[[f32; 2]]| v.iter().flat_map(|p| [p[0].to_bits(), p[1].to_bits()]).collect::<Vec<_>>();
    let a = run(64, 250, 200, true);
    let b = run(64, 250, 200, true);
    assert_eq!(bits(&a.0), bits(&b.0), "positions differ between identical runs");
    assert_eq!(bits(&a.1), bits(&b.1));
    assert_eq!(a.3, b.3, "ledger differs between identical runs");
    assert_eq!(a.4, b.4, "bonds differ between identical runs");
    assert_eq!(a.5, b.5, "events differ between identical runs");
    assert!(a.5.totals[1] > 0 && a.5.totals[3] > 0, "reactions inactive: {:?}", a.5.totals);
    for (wg, chunk, reorder, sg) in [(256, 37, 7, false), (128, 600, 0, true), (64, 1, 1, false), (32, 50, 13, true)] {
        let c = run(wg, chunk, reorder, sg);
        let tag = format!("wg {wg}, chunk {chunk}, reorder {reorder}, subgroups {sg}");
        assert_eq!(bits(&a.0), bits(&c.0), "positions differ: {tag}");
        assert_eq!(bits(&a.1), bits(&c.1), "forces differ: {tag}");
        assert!(a.2.iter().zip(c.2.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "energies differ: {tag}");
        assert_eq!(a.3, c.3, "ledger differs: {tag}");
        assert_eq!(a.4, c.4, "bonds differ: {tag}");
        assert_eq!(a.5, c.5, "events differ: {tag}");
    }
}

/// exp-010b reaction-event histogram (sim.rs HistSpec) is observation only (law 6) and
/// deterministic (§10.5):
/// (a) with it on, positions, forces, energies, ledger, bonds and event counters are
///     bit-identical to a run with it off;
/// (b) its counts add up to the event counters (per kind, and per type pair);
/// (c) it is identical across workgroup size, chunking, reorder schedule and subgroups;
/// (d) with positions frozen, Σ ΔU over all bins equals the ledger's reaction heat exactly
///     (fixed point), so the ΔU columns are the booked reaction heat;
/// (e) the host radial profile counts every atom once and every bond twice.
#[test]
fn rxn_hist_observation_only() {
    let g = need_gpu!();
    let st = fixture("n4000v");
    assert!(st.meta.vents.len() >= 2);
    let spec = HistSpec { width: 0.4, nbins: 160 };
    let run = |hist: Option<HistSpec>, wg: u32, chunk: u32, reorder: u32, sg: bool| {
        let opts = SimOptions { wg: Some(wg), subgroups: Some(sg), hist, ..Default::default() };
        let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
        sim.steps_per_submit = chunk;
        sim.reorder_every = reorder;
        sim.advance(600);
        let pos = sim.read_positions();
        let (f, e) = sim.read_forces();
        (pos, f, e, sim.read_ledger().unwrap(), sim.read_bonds(), sim.read_events(), sim.read_hist(), sim.hist)
    };
    let bits = |v: &[[f32; 2]]| v.iter().flat_map(|p| [p[0].to_bits(), p[1].to_bits()]).collect::<Vec<_>>();
    let off = run(None, 64, 250, 200, true);
    let on = run(Some(spec), 64, 250, 200, true);
    assert!(off.6.is_none());
    assert_eq!(bits(&off.0), bits(&on.0), "positions changed by the histogram");
    assert_eq!(bits(&off.1), bits(&on.1), "forces changed by the histogram");
    assert!(off.2.iter().zip(on.2.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "energies changed");
    assert_eq!(off.3, on.3, "ledger changed by the histogram");
    assert_eq!(off.4, on.4, "bonds changed by the histogram");
    assert_eq!(off.5, on.5, "event counters changed by the histogram");
    // (b) totals
    let h = on.6.clone().unwrap();
    let lay = on.7.unwrap();
    let (nv, nd, kk) = (lay.nv as usize, lay.nd as usize, (lay.k * lay.k) as usize);
    assert_eq!((nv, nd), (st.meta.vents.len(), 160));
    let kind_sum = |k: usize| h.cnt[k * nv * nd..(k + 1) * nv * nd].iter().sum::<u64>();
    let pair_sum = |pk: usize| h.pair[pk * kk * nd..(pk + 1) * kk * nd].iter().sum::<u64>();
    let t = on.5.totals;
    assert!(t[1] > 0 && t[2] > 0 && t[3] > 0, "reactions inactive: {t:?}");
    assert_eq!((kind_sum(0), kind_sum(1), kind_sum(2)), (t[1], t[2], t[3]), "histogram counts vs event totals");
    assert_eq!((pair_sum(0), pair_sum(1), pair_sum(2), pair_sum(3)), (t[1], t[2], t[3], t[3]), "pair counts");
    // Form/Break pair histograms summed over bins = the existing per-pair event counters
    let k = st.meta.k;
    for a in 0..k {
        for b in a..k {
            let pi = a * k + b;
            let ev_f: u64 = on.5.form[pi * on.5.nbins..(pi + 1) * on.5.nbins].iter().sum();
            let h_f: u64 = h.pair[pi * nd..(pi + 1) * nd].iter().sum();
            assert_eq!(ev_f, h_f, "form pair ({a},{b})");
        }
    }
    // events happen at several distances from the vents (the binning is not degenerate)
    let used = (0..nd).filter(|&b| (0..nv).any(|v| h.cnt[v * nd + b] > 0)).count();
    assert!(used > 20, "only {used} distance bins used");
    // (c) deterministic across launch settings
    for (wg, chunk, reorder, sg) in [(128, 37, 7, false), (256, 1, 0, true)] {
        let c = run(Some(spec), wg, chunk, reorder, sg);
        assert_eq!(bits(&on.0), bits(&c.0), "positions differ: wg {wg}");
        assert_eq!(on.6, c.6, "histogram differs: wg {wg}, chunk {chunk}, reorder {reorder}, subgroups {sg}");
    }
    // (d) frozen sweeps: Σ ΔU = reaction heat booked in the ledger, exactly
    let mut sim = GpuSim::new_opts(g.clone(), &st, SimOptions { hist: Some(spec), ..Default::default() }).unwrap();
    sim.advance(200);
    let l0 = sim.read_ledger().unwrap();
    let h0 = sim.read_hist().unwrap();
    sim.advance_frozen(400);
    let l1 = sim.read_ledger().unwrap();
    let h1 = sim.read_hist().unwrap();
    let du: i128 = h1.du.iter().zip(&h0.du).map(|(a, b)| (*a as i128) - (*b as i128)).sum();
    assert_ne!(du, 0);
    assert_eq!(du, l1.q_total_fix() - l0.q_total_fix(), "Σ histogram ΔU != booked reaction heat");
    // (e) host radial profile
    let mut prof = RadialProfile::new(nv, k, nd, spec.width);
    prof.add(&on.0, &st.types, &on.4, &st.meta.b, &st.meta.vents, st.meta.l);
    assert_eq!(prof.atoms.iter().sum::<u64>(), st.meta.n as u64);
    let nb = molecule_stats(&st.types, &on.4, k).n_bonds;
    assert_eq!(prof.deg.iter().sum::<u64>(), 2 * nb);
}

/// §11 molecule observables (components, WL hashes) match the oracle's observe.summary,
/// which wrote meta.observables at export time (CPU only).
#[test]
fn molecule_observables_match_oracle() {
    for name in ["n4000", "n4000v"] {
        let st = fixture(name);
        let ms = molecule_stats(&st.types, &st.bonds, st.meta.k);
        let o = &st.meta.observables;
        let got = ms.observables();
        assert_eq!(
            (got.n_bonds, got.n_molecules, got.n_distinct, got.largest_molecule, got.n_free_atoms),
            (o.n_bonds, o.n_molecules, o.n_distinct, o.largest_molecule, o.n_free_atoms),
            "{name}"
        );
    }
}

/// Spec v0.2.3 §6.2 (ADR-0015): p_att = k_att·Δt, k_att default 100/τ, p_att ≤ 0.2;
/// an explicit p_att (test override) must obey the same bound (CPU only).
#[test]
fn attempt_probability_v023() {
    let st = fixture("n4000");
    let a = st.meta.attempt(None, None).unwrap();
    assert_eq!((a.k_att, a.p_att, a.test_override), (100.0, 0.1, false));
    assert_eq!(a.p_att, 100.0 * st.meta.physics.dt);
    let a = st.meta.attempt(Some(200.0), None).unwrap();
    assert!((a.p_att - 0.2).abs() < 1e-15 && !a.test_override);
    assert!(st.meta.attempt(Some(300.0), None).is_err(), "p_att = 0.3 > 0.2 must be refused");
    // a v0.2.2 export whose stored p_att disagrees with k_att·Δt is refused
    let mut m = st.meta.clone();
    m.physics.p_att = Some(0.05);
    assert!(m.attempt(None, None).is_err());
    // a v0.2.3 export without the derived field
    m.physics.p_att = None;
    assert_eq!(m.attempt(None, None).unwrap().p_att, 0.1);
    // test override recorded in the export (detailed-balance fixture: p_att = 0.2, the maximum)
    let db = fixture("db_t1");
    let a = db.meta.attempt(None, None).unwrap();
    assert_eq!((a.p_att, a.test_override), (0.2, true));
    assert_eq!(st.meta.attempt(None, Some(0.2)).unwrap().p_att, 0.2);
    assert_eq!(st.meta.attempt(None, Some(0.0)).unwrap().p_att, 0.0);
    // explicit overrides obey the same bound as k_att·Δt (as in the oracle): no exemption
    for p in [0.2000001, 0.5, 1.0, 1.5, -0.1] {
        assert!(st.meta.attempt(None, Some(p)).is_err(), "explicit p_att = {p} must be refused");
    }
    let mut m = db.meta.clone();
    m.other.get_mut("physics_overrides").unwrap()["p_att"] = serde_json::json!(1.0);
    assert!(m.attempt(None, None).is_err(), "an export override p_att = 1 must be refused");
}

// ------------------------------------------------------------------ ADR-0022 (spec v0.3-draft)

fn fnv(h: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *h ^= *b as u64;
        *h = h.wrapping_mul(0x100000001b3);
    }
}

/// FNV-1a hashes of the full dynamical state (positions, forces, energies, ledger, bonds, events).
fn state_hashes(sim: &GpuSim) -> serde_json::Value {
    let hx = |f: &dyn Fn(&mut u64)| {
        let mut h = 0xcbf29ce484222325u64;
        f(&mut h);
        format!("{h:016x}")
    };
    let pos = sim.read_positions();
    let (f, e) = sim.read_forces();
    let led = sim.read_ledger().unwrap();
    let bonds = sim.read_bonds();
    let ev = sim.read_events();
    serde_json::json!({
        "pos": hx(&|h| fnv(h, bytemuck::cast_slice(&pos))),
        "forces": hx(&|h| fnv(h, bytemuck::cast_slice(&f))),
        "energies": hx(&|h| fnv(h, bytemuck::cast_slice(&e))),
        "ledger": hx(&|h| for q in led.q { fnv(h, &q.to_le_bytes()) }),
        "bonds": hx(&|h| fnv(h, bytemuck::cast_slice(&bonds))),
        "events": hx(&|h| {
            for v in ev.totals.iter().chain(&ev.form).chain(&ev.brk).chain(&ev.swap) {
                fnv(h, &v.to_le_bytes())
            }
        }),
    })
}

/// Nesting reference run: n4000v (vents, reactions on), wg 128, 600 steps, then 100 frozen sweeps.
fn nesting_run(g: &Arc<Gpu>, st: &State) -> serde_json::Value {
    let mut sim = GpuSim::new_opts(g.clone(), st, SimOptions { wg: Some(128), ..Default::default() }).unwrap();
    sim.advance(600);
    let a = state_hashes(&sim);
    sim.advance_frozen(100);
    let b = state_hashes(&sim);
    serde_json::json!({"after_600_steps": a, "after_100_frozen": b})
}

fn nesting_ref_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata/nesting_v023.json")
}

/// Writes testdata/nesting_v023.json from the current build (run once on the pre-port engine).
#[test]
#[ignore]
fn write_nesting_reference() {
    let g = need_gpu!();
    let st = fixture("n4000v");
    let doc = serde_json::json!({
        "device": g.device_string(),
        "note": "v0.2.3 engine (before the ADR-0022 port, git 8a53b81), n4000v, wg 128, 600 steps + 100 frozen sweeps",
        "hashes": nesting_run(&g, &st),
    });
    std::fs::write(nesting_ref_path(), serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    println!("{doc}");
}

/// ADR-0022 §6.8 nesting: with the law off the engine is the v0.2.3 engine bit for bit
/// (hashes recorded from the pre-port build on this device, testdata/nesting_v023.json; ADR-0014:
/// bit-exactness holds per build, backend and device, so another device only runs part (b)),
/// and (b) the law on with p_x = 0 (all atoms ground) gives the same state as the law off.
#[test]
fn excitation_nesting() {
    let g = need_gpu!();
    let st = fixture("n4000v");
    let off = nesting_run(&g, &st);
    let reff: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(nesting_ref_path()).unwrap()).unwrap();
    if reff["device"].as_str() == Some(g.device_string().as_str()) {
        assert_eq!(off, reff["hashes"], "law off: state differs from the pre-port v0.2.3 engine");
        println!("law off == pre-port v0.2.3 hashes ({})", reff["device"]);
    } else {
        println!("device differs from the reference ({}); skipping the cross-build comparison", reff["device"]);
    }
    let mut st0 = st.clone();
    st0.meta.law_excitation = true;
    st0.meta.estar = ark_engine::philox::estar_track_b(st.meta.chemistry["seed"].as_u64().unwrap(), st.meta.k, 3.0, 7.0);
    st0.meta.other.entry("physics_overrides").or_insert(serde_json::json!({}))["p_x"] = serde_json::json!(0.0);
    let mut sim = GpuSim::new_opts(g.clone(), &st0, SimOptions { wg: Some(128), ..Default::default() }).unwrap();
    assert!(sim.xlaw.on && !sim.x_run);
    sim.advance(600);
    let a = state_hashes(&sim);
    sim.advance_frozen(100);
    let b = state_hashes(&sim);
    assert_eq!(serde_json::json!({"after_600_steps": a, "after_100_frozen": b}), off, "law on with p_x = 0 differs");
    assert_eq!(sim.read_xevents().unwrap().totals, [0; 9]);
}

fn excited_counts(sim: &GpuSim, st: &State) -> Vec<u64> {
    sim.excited_by_type(&st.types)
}

fn type_counts(st: &State) -> Vec<u64> {
    let mut c = vec![0u64; st.meta.k];
    for &t in &st.types {
        c[t as usize] += 1;
    }
    c
}

/// §8.3 on U_total (§4.4): the fixed-point identity holds exactly, and U_total agrees with a
/// float64 recompute (U from positions and bonds + Σ e·E* in f64) to ≤ 1e-6 relative.
fn check_ledger_x(sim: &GpuSim, st: &State) -> f64 {
    let led = sim.read_ledger().unwrap();
    assert_eq!(led.bad(), 0, "bad values / capacity overflow");
    assert_eq!(led.q[Q_U], led.u_booked_fix(sim.u0_fix), "fixed-point identity on U_total broken");
    let u = total_energy_f64(st, &to_f64(&sim.read_positions()), &sim.read_bonds())
        + excited_energy_f64(&st.types, &sim.read_excited(), &st.meta.estar);
    let rel = (led.u() - u).abs() / u.abs().max(1.0);
    assert!(rel <= 1e-6, "U_total fixed {} vs f64 {} (rel {rel:e})", led.u(), u);
    rel
}

/// ADR-0022 validation 3 (dead universe, uniform T = 2.5, spec G_x and p_x): the excited fraction
/// of every type relaxes to 1/(1 + e^{E*_t/T}); flips and coupled moves carry no net flux; the
/// ledger on U_total closes (exact fixed point, and ≤ 1e-6 against a float64 recompute).
#[test]
fn excitation_dead_universe() {
    let g = need_gpu!();
    let st = fixture("x_dead");
    let mut sim = GpuSim::new(g, &st, None).unwrap();
    assert!(sim.xlaw.on && sim.x_run && sim.reactions);
    assert_eq!((sim.xlaw.p_x, sim.xlaw.g_x), (0.1, 8.0));
    let t = st.meta.vents[0][3];
    assert!(st.meta.vents.len() == 1 && st.meta.vents[0][2] > st.meta.l, "fixture must be uniform T");
    let nt = type_counts(&st);
    let k = st.meta.k;
    sim.advance(2000);
    check_ledger_x(&sim, &st);
    let x0 = sim.read_xevents().unwrap();
    let (nblk, per_blk, every) = (10usize, 20usize, 50u64);
    let mut blocks = vec![vec![0.0f64; k]; nblk];
    let mut worst_rel = 0.0f64;
    for b in 0..nblk {
        for _ in 0..per_blk {
            sim.advance(every);
            for (tt, c) in excited_counts(&sim, &st).iter().enumerate() {
                blocks[b][tt] += *c as f64 / nt[tt] as f64 / per_blk as f64;
            }
        }
        worst_rel = worst_rel.max(check_ledger_x(&sim, &st));
    }
    let x1 = sim.read_xevents().unwrap();
    for tt in 0..k {
        let v: Vec<f64> = blocks.iter().map(|b| b[tt]).collect();
        let m = v.iter().sum::<f64>() / nblk as f64;
        let sd = (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (nblk - 1) as f64).sqrt();
        let se = sd / (nblk as f64).sqrt();
        let p = 1.0 / (1.0 + (st.meta.estar[tt] / t).exp());
        let z = (m - p) / se.max(1e-9);
        println!("type {tt}: E* {:.3}, n {}, excited fraction {m:.4} ± {se:.4}, Boltzmann {p:.4}, z {z:.2}",
                 st.meta.estar[tt], nt[tt]);
        assert!(z.abs() < 5.0 && (m - p).abs() < 0.02, "type {tt}: fraction {m} vs 1/(1+e^(E*/T)) = {p}");
    }
    let d = |i: usize| (x1.totals[i] - x0.totals[i]) as f64;
    let (up, down, cf, cb) = (d(5), d(6), d(7), d(8));
    println!("window: flip up {up}, down {down}, coupled Form {cf}, Break {cb}; ledger worst rel {worst_rel:.2e}");
    assert!(up > 1000.0 && cf > 50.0, "channel inactive");
    assert!((up - down).abs() < 5.0 * (up + down).sqrt(), "net flip flux: up {up} down {down}");
    assert!((cf - cb).abs() < 5.0 * (cf + cb).sqrt(), "net coupled flux: Form {cf} Break {cb}");
    let ev = sim.read_events();
    assert!(ev.totals[1] > 0 && ev.totals[2] > 0, "reactions inactive");
}

/// ADR-0022 validation 4a: the flip decay rate per excited atom at T0 is k_att·½·e^{−G_x}
/// (uncatalysed), the same with no catalysis (λ = 0) and with every catalyst at the maximum
/// λ = κ0 = 3 everywhere; the coupled channel does feel the catalysts.
#[test]
fn excitation_flip_decay_rate() {
    let g = need_gpu!();
    let base = fixture("x_decay");
    assert!(base.exc.iter().all(|&x| x == 1) && base.meta.vents.is_empty());
    let k = base.meta.k;
    let expect = base.meta.physics.k_att * 0.5 * (-8.0f64).exp(); // per τ
    let (steps, chunk) = (30_000u64, 250u64);
    let mut rates = vec![];
    for (label, lam) in [("export λ", None), ("λ = 0", Some(0.0)), ("λ = κ0 = 3 for all", Some(3.0))] {
        let mut st = base.clone();
        if let Some(v) = lam {
            st.meta.lam = vec![vec![vec![v; k]; k]; k];
        }
        let mut sim = GpuSim::new(g.clone(), &st, None).unwrap();
        let mut n_prev = sim.read_excited().iter().map(|&x| x as f64).sum::<f64>();
        let mut exc_steps = 0.0;
        for _ in 0..steps / chunk {
            sim.advance(chunk);
            let n = sim.read_excited().iter().map(|&x| x as f64).sum::<f64>();
            exc_steps += 0.5 * (n_prev + n) * chunk as f64;
            n_prev = n;
        }
        check_ledger_x(&sim, &st);
        let x = sim.read_xevents().unwrap();
        let down = x.totals[6] as f64;
        let rate = down / exc_steps / st.meta.physics.dt;
        let se = rate / down.sqrt();
        println!("{label}: flip down {down}, rate {rate:.5} ± {se:.5} /τ (k_att·½·e^-G_x = {expect:.5}), \
                  coupled Form {} Break {}, excited left {n_prev}", x.totals[7], x.totals[8]);
        assert!((rate - expect).abs() < 4.0 * se, "{label}: flip decay rate {rate} vs {expect}");
        rates.push((rate, se, x.totals[7]));
    }
    let (r0, s0, cf0) = rates[1];
    let (r3, s3, cf3) = rates[2];
    assert!((r0 - r3).abs() < 4.0 * (s0 * s0 + s3 * s3).sqrt(), "catalysts changed the flip rate: {r0} vs {r3}");
    assert!(cf3 > 3 * cf0.max(1), "catalysts did not speed up coupled Forms: {cf0} vs {cf3}");
}

/// ADR-0022 validation 5 (engine port): statistical agreement with the oracle on a small driven
/// system (x_cmp: N = 1000, a hot vent). Both codes run the same 12 run seeds for 3000 steps from
/// the same state (oracle: sequential order, engine: coloured); per-seed means of the excited
/// count per type and of the window's §6.7 and §6.2 event counts must agree within the combined
/// statistical error (seed-to-seed spread).
#[test]
fn excitation_matches_oracle() {
    let g = need_gpu!();
    let base = fixture("x_cmp");
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata/x_cmp");
    let rf: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(dir.join("xref.json")).unwrap()).unwrap();
    let (steps, every) = (rf["steps"].as_u64().unwrap(), rf["every"].as_u64().unwrap());
    let k = base.meta.k;
    let names: Vec<String> = (0..k)
        .map(|t| format!("excited t{t}"))
        .chain(["flip up", "flip down", "coupled Form", "coupled Break", "§6.2 Form", "§6.2 Break", "§6.2 Swap"]
            .iter().map(|s| s.to_string()))
        .collect();
    let mut eng: Vec<Vec<f64>> = vec![];
    let mut ora: Vec<Vec<f64>> = vec![];
    for r in rf["runs"].as_array().unwrap() {
        let seed = r["seed"].as_u64().unwrap();
        let f = |key: &str, i: usize| r[key][i].as_f64().unwrap();
        let mut o: Vec<f64> = (0..k).map(|t| f("excited_mean", t)).collect();
        o.extend([f("xtotals", 5), f("xtotals", 6), f("xtotals", 7), f("xtotals", 8)]);
        o.extend([f("totals", 1), f("totals", 2), f("totals", 3)]);
        ora.push(o);
        let mut st = base.clone();
        st.meta.run_seed = seed;
        st.meta.move_key = ark_engine::philox::derive_key(seed, ark_engine::philox::PURPOSE_MOVE);
        let mut sim = GpuSim::new(g.clone(), &st, None).unwrap();
        let mut acc = vec![0.0; k];
        for _ in 0..steps / every {
            sim.advance(every);
            for (t, c) in excited_counts(&sim, &st).iter().enumerate() {
                acc[t] += *c as f64 / (steps / every) as f64;
            }
        }
        check_ledger_x(&sim, &st);
        let x = sim.read_xevents().unwrap().totals;
        let ev = sim.read_events().totals;
        acc.extend([x[5], x[6], x[7], x[8], ev[1], ev[2], ev[3]].map(|v| v as f64));
        eng.push(acc);
    }
    let stats = |v: &Vec<Vec<f64>>, i: usize| {
        let n = v.len() as f64;
        let m = v.iter().map(|r| r[i]).sum::<f64>() / n;
        let sd = (v.iter().map(|r| (r[i] - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
        (m, sd / n.sqrt())
    };
    let mut worst = 0.0f64;
    for (i, nm) in names.iter().enumerate() {
        let (me, se) = stats(&eng, i);
        let (mo, so) = stats(&ora, i);
        let z = (me - mo) / (se * se + so * so).sqrt().max(1e-9);
        worst = worst.max(z.abs());
        println!("{nm:>14}: engine {me:9.2} ± {se:6.2}   oracle {mo:9.2} ± {so:6.2}   z {z:+.2}");
    }
    assert!(worst < 4.0, "engine and oracle disagree (worst |z| = {worst:.2})");
}

/// ADR-0022 observation: the excitation histogram is observation only (law 6) and deterministic
/// (§10.5), and the law-on engine is deterministic across launch settings:
/// (a) histogram on vs off: positions, forces, energies, ledger, bonds, §6.2 and §6.7 counters and
///     the excited state are bit-identical;
/// (b) its counts per kind equal the §6.7 event totals;
/// (c) identical across workgroup size, chunking, reorder schedule and subgroups;
/// (d) channel alone (p_att = 0, frozen positions): Σ xdu = booked heat exactly and
///     Σ xes = Δ Σ e·fix(E*) exactly;
/// (e) the excited state survives a final-state write and reload;
/// (f) exp-012b fields: Σ xpair per kind equals the coupled Form/Break counters exactly, and per
///     unordered type pair equals the §6.7 xform/xbreak counters; the host profile's exc equals
///     the excited state per type; the profile readbacks every 100 steps (positions, bonds, e)
///     leave the trajectory bit-identical.
#[test]
fn excitation_hist_observation_only() {
    let g = need_gpu!();
    let st = fixture("x_cmp");
    let spec = HistSpec { width: 0.5, nbins: 80 };
    let run = |hist: Option<HistSpec>, wg: u32, chunk: u32, reorder: u32, sg: bool| {
        let opts = SimOptions { wg: Some(wg), subgroups: Some(sg), hist, ..Default::default() };
        let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
        sim.steps_per_submit = chunk;
        sim.reorder_every = reorder;
        sim.advance(1500);
        let (f, e) = sim.read_forces();
        (sim.read_positions(), f, e, sim.read_ledger().unwrap(), sim.read_bonds(), sim.read_events(),
         sim.read_xevents().unwrap(), sim.read_excited(), sim.read_xhist(), sim.read_hist())
    };
    let bits = |v: &[[f32; 2]]| v.iter().flat_map(|p| [p[0].to_bits(), p[1].to_bits()]).collect::<Vec<_>>();
    let off = run(None, 64, 250, 200, true);
    let on = run(Some(spec), 64, 250, 200, true);
    assert!(off.8.is_none() && on.8.is_some());
    assert_eq!(bits(&off.0), bits(&on.0), "positions changed by the histogram");
    assert_eq!(bits(&off.1), bits(&on.1), "forces changed by the histogram");
    assert!(off.2.iter().zip(on.2.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "energies changed");
    assert_eq!(off.3, on.3, "ledger changed by the histogram");
    assert_eq!(off.4, on.4, "bonds changed by the histogram");
    assert_eq!(off.5, on.5, "§6.2 counters changed by the histogram");
    assert_eq!(off.6, on.6, "§6.7 counters changed by the histogram");
    assert_eq!(off.7, on.7, "excited state changed by the histogram");
    // (b)
    let xh = on.8.clone().unwrap();
    let (nv, nd) = (st.meta.vents.len().max(1), 80usize);
    let ksum = |v: &[u64], kind: usize| v[kind * nv * nd..(kind + 1) * nv * nd].iter().sum::<u64>();
    let t = on.6.totals;
    assert!(t[5] > 0 && t[6] > 0 && t[7] > 0 && t[8] > 0, "channel inactive: {t:?}");
    assert_eq!((ksum(&xh.cnt, 0), ksum(&xh.cnt, 1), ksum(&xh.cnt, 2), ksum(&xh.cnt, 3)), (t[5], t[6], t[7], t[8]));
    assert_eq!(on.6.flip_up(), t[5]);
    assert_eq!(on.6.xform(), t[7]);
    assert_eq!(t[0], t[1] + t[2], "attempts != flip + coupled proposals");
    assert_eq!(t[0], t[3] + t[4] + t[5] + t[6] + t[7] + t[8], "attempts != outcomes");
    let used = (0..nd).filter(|&b| (0..4).any(|kd| xh.cnt[kd * nv * nd + b] > 0)).count();
    assert!(used > 5, "only {used} distance bins used");
    // (f) xpair: totals per kind and per unordered pair against the §6.7 counters
    let k = st.meta.k;
    assert_eq!(xh.pair.len(), 2 * k * k * nd);
    let xpk = |kind: usize| xh.pair[kind * k * k * nd..(kind + 1) * k * k * nd].iter().sum::<u64>();
    assert_eq!((xpk(0), xpk(1)), (t[7], t[8]), "Σ xpair != coupled Form/Break counters");
    let nbx = on.6.nbins;
    for (ck, ev) in [(0usize, &on.6.form), (1usize, &on.6.brk)] {
        for a in 0..k {
            for b in a..k {
                let hist: u64 = (0..nd).map(|bin| xh.pair[(ck * k * k + a * k + b) * nd + bin]).sum();
                let cnt = |x: usize, y: usize| (0..nbx).map(|r| ev[(x * k + y) * nbx + r]).sum::<u64>();
                let evs = if a == b { cnt(a, a) } else { cnt(a, b) + cnt(b, a) };
                assert_eq!(hist, evs, "xpair kind {ck} pair ({a},{b})");
            }
            for b in 0..a {
                let lower: u64 = (0..nd).map(|bin| xh.pair[(ck * k * k + a * k + b) * nd + bin]).sum();
                assert_eq!(lower, 0, "xpair uses lo*K+hi only");
            }
        }
    }
    // (f) host profile exc = the excited state, per type
    let mut prof = RadialProfile::new(nv, k, nd, spec.width);
    prof.add(&on.0, &st.types, &on.4, &st.meta.b, &st.meta.vents, st.meta.l);
    prof.add_excited(&on.0, &st.types, &on.7, &st.meta.vents, st.meta.l);
    assert_eq!(prof.samples, 1);
    for ty in 0..k {
        let want = on.7.iter().zip(&st.types).filter(|(e, t)| **e != 0 && **t as usize == ty).count() as u64;
        let got: u64 = (0..nv).map(|v| prof.exc[(v * k + ty) * nd..(v * k + ty + 1) * nd].iter().sum::<u64>()).sum();
        assert_eq!(got, want, "profile exc, type {ty}");
    }
    assert!(prof.exc.iter().sum::<u64>() > 0, "no excited atoms to check");
    // (f) the profile's readbacks every 100 steps leave the trajectory bit-identical
    {
        let opts = SimOptions { wg: Some(64), subgroups: Some(true), hist: Some(spec), ..Default::default() };
        let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
        sim.steps_per_submit = 250;
        sim.reorder_every = 200;
        for _ in 0..15 {
            sim.advance(100);
            let (_p, _b, _e) = (sim.read_positions(), sim.read_bonds(), sim.read_excited());
        }
        assert_eq!(bits(&on.0), bits(&sim.read_positions()), "positions changed by the profile readbacks");
        assert_eq!(on.3, sim.read_ledger().unwrap(), "ledger changed by the profile readbacks");
        assert_eq!(on.4, sim.read_bonds(), "bonds changed by the profile readbacks");
        assert_eq!(on.7, sim.read_excited(), "excited state changed by the profile readbacks");
        assert_eq!(on.8, sim.read_xhist(), "excitation histogram changed by the profile readbacks");
    }
    // (c)
    for (wg, chunk, reorder, sg) in [(128, 37, 7, false), (256, 1, 0, true), (32, 50, 13, true)] {
        let c = run(Some(spec), wg, chunk, reorder, sg);
        let tag = format!("wg {wg}, chunk {chunk}, reorder {reorder}, subgroups {sg}");
        assert_eq!(bits(&on.0), bits(&c.0), "positions differ: {tag}");
        assert_eq!(on.3, c.3, "ledger differs: {tag}");
        assert_eq!(on.4, c.4, "bonds differ: {tag}");
        assert_eq!(on.6, c.6, "§6.7 counters differ: {tag}");
        assert_eq!(on.7, c.7, "excited state differs: {tag}");
        assert_eq!(on.8, c.8, "excitation histogram differs: {tag}");
        assert_eq!(on.9, c.9, "reaction histogram differs: {tag}");
    }
    // (d) the channel alone with frozen positions
    let opts = SimOptions { hist: Some(spec), p_att_override: Some(0.0), ..Default::default() };
    let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
    assert!(!sim.reactions && sim.x_run);
    sim.advance(300);
    let fixe = |e: &[u8]| -> i128 {
        e.iter()
            .zip(&st.types)
            .filter(|(x, _)| **x != 0)
            .map(|(_, &t)| ark_engine::philox::fix(st.meta.estar[t as usize] as f32).unwrap() as i128)
            .sum()
    };
    let (l0, h0, e0) = (sim.read_ledger().unwrap(), sim.read_xhist().unwrap(), sim.read_excited());
    sim.advance_frozen(2000);
    let (l1, h1, e1) = (sim.read_ledger().unwrap(), sim.read_xhist().unwrap(), sim.read_excited());
    let du: i128 = h1.du.iter().zip(&h0.du).map(|(a, b)| (*a as i128) - (*b as i128)).sum();
    let des: i128 = h1.es.iter().zip(&h0.es).map(|(a, b)| (*a as i128) - (*b as i128)).sum();
    assert_ne!(du, 0);
    assert_eq!(du, l1.q_total_fix() - l0.q_total_fix(), "Σ xdu != booked heat of the channel");
    assert_eq!(des, fixe(&e1) - fixe(&e0), "Σ xes != Δ Σ e·E*");
    assert_eq!(l1.q[Q_U], l1.u_booked_fix(sim.u0_fix));
    // (e) final-state round trip of e
    let tmp = std::env::temp_dir().join(format!("ark_x_rt_{}", std::process::id()));
    st.write_with(&tmp, &sim.read_positions(), &sim.read_bonds(), Some(&e1), sim.step).unwrap();
    let back = State::load(&tmp).unwrap();
    assert_eq!(back.exc, e1);
    assert!(back.meta.law_excitation);
    assert_eq!(back.meta.estar, st.meta.estar);
    let sim2 = GpuSim::new(g.clone(), &back, None).unwrap();
    assert_eq!(sim2.read_excited(), e1);
    check_ledger_x(&sim2, &back);
    let _ = std::fs::remove_dir_all(&tmp);
}

/// ADR-0022 §3.6 (review R2) and the export bridge (CPU only): Track B E*_t in the exports equals
/// the engine's own CHEM group-4 draw (= the oracle's); exports without the law carry E* but stay
/// off; p_x = k_att·Δt (or a bounded test override, refused with the law off); G_x from physics.
#[test]
fn excitation_export_contract() {
    for name in ["x_dead", "x_decay", "x_cmp"] {
        let st = fixture(name);
        assert!(st.meta.law_excitation && st.meta.spec_version == "v0.3-draft", "{name}");
        let draw = ark_engine::philox::estar_track_b(3, st.meta.k, 3.0, 7.0);
        for (a, b) in draw.iter().zip(&st.meta.estar) {
            // ≤ 1 ulp: serde_json's float parsing is not guaranteed round-trip exact
            assert!((a - b).abs() <= 2.0 * f64::EPSILON * a, "{name}: E* {b} vs CHEM group-4 draw {a}");
        }
        let x = st.meta.excitation(false, None).unwrap();
        assert!(x.on && !x.test_override);
        assert_eq!((x.p_x, x.g_x), (0.1, 8.0));
        assert_eq!(st.meta.excitation(false, Some(150.0)).unwrap().p_x, 0.15);
        assert!(st.meta.excitation(false, Some(300.0)).is_err(), "p_x = 0.3 > 0.2 must be refused");
    }
    // a v0.2.3 export: law off unless forced; with no E* it cannot be forced on
    let st = fixture("n4000");
    let x = st.meta.excitation(false, None).unwrap();
    assert!(!x.on && x.p_x == 0.0);
    assert!(st.meta.excitation(true, None).is_err());
    let mut m = st.meta.clone();
    m.other.entry("physics_overrides").or_insert(serde_json::json!({}))["p_x"] = serde_json::json!(0.05);
    assert!(m.excitation(false, None).is_err(), "a p_x override with the law off must be refused");
    // a tampered Track B E* is refused
    let mut m = fixture("x_cmp").meta;
    m.estar[0] += 1e-6;
    assert!(m.excitation(false, None).is_err());
}

// ------------------------------------------------------------------ ADR-0023 (spec v0.4-draft)

/// `state_hashes` plus, with the excitation law on, the §2.5 excited state and the §6.7 counters.
fn state_hashes_x(sim: &GpuSim) -> serde_json::Value {
    let mut v = state_hashes(sim);
    if let Some(x) = sim.read_xevents() {
        let mut h = 0xcbf29ce484222325u64;
        for c in x.totals.iter().chain(&x.flip).chain(&x.form).chain(&x.brk) {
            fnv(&mut h, &c.to_le_bytes());
        }
        v["xevents"] = serde_json::json!(format!("{h:016x}"));
        let mut h = 0xcbf29ce484222325u64;
        fnv(&mut h, &sim.read_excited());
        v["excited"] = serde_json::json!(format!("{h:016x}"));
    }
    v
}

/// ADR-0023 nesting reference runs (wg 128): `steps` full steps, then `frozen` frozen sweeps.
fn lock_nesting_run(g: &Arc<Gpu>, st: &State, opts: SimOptions, steps: u64, frozen: u64) -> serde_json::Value {
    let mut sim = GpuSim::new_opts(g.clone(), st, SimOptions { wg: Some(128), ..opts }).unwrap();
    sim.advance(steps);
    let a = state_hashes_x(&sim);
    sim.advance_frozen(frozen);
    let b = state_hashes_x(&sim);
    serde_json::json!({"after_steps": a, "after_frozen": b})
}

/// The ADR-0023 nesting cases: (name, fixture, steps, frozen sweeps). x_off: v0.3 engine with the
/// excitation law off (n4000v: vents, reactions); x_on: the law on (x_cmp: hot vent, channel active).
const LOCK_NEST_CASES: [(&str, &str, u64, u64); 3] =
    [("x_off", "n4000v", 600, 100), ("x_on", "x_cmp", 1500, 200), ("x_on_dead", "x_dead", 600, 100)];

fn lock_nesting_ref_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata/nesting_v03.json")
}

/// Writes testdata/nesting_v03.json from the current build (run once on the pre-port engine).
#[test]
#[ignore]
fn write_lock_nesting_reference() {
    let g = need_gpu!();
    let mut hashes = serde_json::Map::new();
    for (name, fx, steps, frozen) in LOCK_NEST_CASES {
        let st = fixture(fx);
        hashes.insert(name.into(), lock_nesting_run(&g, &st, SimOptions::default(), steps, frozen));
    }
    let doc = serde_json::json!({
        "device": g.device_string(),
        "note": "v0.3 engine before the ADR-0023 port (git 62d9d04, unmodified src), wg 128; \
                 x_off = n4000v 600 steps + 100 frozen sweeps, x_on = x_cmp 1500 + 200, x_on_dead = x_dead 600 + 100",
        "hashes": hashes,
    });
    std::fs::write(lock_nesting_ref_path(), serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    println!("{doc}");
}

/// ADR-0023 §6.9 nesting (tests (a) and (b) of the engine port). Reference hashes were recorded from the
/// unmodified v0.3 build (git 62d9d04) on this device (testdata/nesting_v03.json; ADR-0014: bit-exactness
/// holds per build, backend and device, so another device skips the cross-build comparison), with the
/// excitation law off (n4000v) and on (x_cmp, x_dead):
/// (b) law off: hash-identical to the pre-port build;
/// (a) law on with G1 = 0 and arm A: hash-identical too, both with the export's flag (ΔG computed here from
///     the Track B χ draw) and with SimOptions (an explicit all-zero ΔG table in the export);
/// and, as a control that the comparison has power, the law on at the default G1 = 9 changes the state.
#[test]
fn kinetic_lock_nesting() {
    let g = need_gpu!();
    let reff: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(lock_nesting_ref_path()).unwrap()).unwrap();
    let same_device = reff["device"].as_str() == Some(g.device_string().as_str());
    if !same_device {
        println!("device differs from the reference ({}); skipping the cross-build comparison", reff["device"]);
    }
    for (name, fx, steps, frozen) in LOCK_NEST_CASES {
        let st = fixture(fx);
        // (b) law off
        let off = lock_nesting_run(&g, &st, SimOptions::default(), steps, frozen);
        if same_device {
            assert_eq!(off, reff["hashes"][name], "{name}: law off differs from the pre-port v0.3 build");
        }
        // (a1) export flag, G1 = 0 override, ΔG from χ (Track B CHEM group-5 draw)
        let mut st1 = st.clone();
        st1.meta.law_kinetic_lock = true;
        st1.meta.kinetic_lock_arm = Some("A".into());
        st1.meta.other.entry("physics_overrides").or_insert(serde_json::json!({}))["G1"] = serde_json::json!(0.0);
        {
            let sim = GpuSim::new(g.clone(), &st1, Some(128)).unwrap();
            assert!(sim.lock.on && !sim.lock.arm_f() && sim.lock.dg_source == "chi" && sim.lock.g1 == 0.0);
            assert!(sim.lock.dg.iter().flatten().all(|&v| v == 0.0));
            assert_eq!((sim.params.lock_on, sim.params.lock_armf, sim.params.kappa0), (1, 0, 0.0));
            let chi = sim.lock.chi.clone().unwrap();
            let seed = st.meta.chemistry["seed"].as_u64().unwrap();
            assert_eq!(chi, ark_engine::philox::chi_track_b(seed, st.meta.k));
        }
        let on1 = lock_nesting_run(&g, &st1, SimOptions::default(), steps, frozen);
        assert_eq!(on1, off, "{name}: law on (G1 = 0, arm A, export flag) differs from law off");
        // (a2) SimOptions (CLI --law-kinetic-lock --kinetic-lock-arm A), explicit zero table
        let mut st2 = st.clone();
        st2.meta.dg = vec![vec![0.0; st.meta.k]; st.meta.k];
        st2.meta.other.entry("physics_overrides").or_insert(serde_json::json!({}))["G1"] = serde_json::json!(0.0);
        let o2 = SimOptions { law_kinetic_lock: true, kinetic_lock_arm: Some("A".into()), ..Default::default() };
        assert_eq!(GpuSim::new_opts(g.clone(), &st2, o2.clone()).unwrap().lock.dg_source, "export");
        let on2 = lock_nesting_run(&g, &st2, o2, steps, frozen);
        assert_eq!(on2, off, "{name}: law on (G1 = 0, arm A, SimOptions) differs from law off");
        if same_device {
            assert_eq!(on1, reff["hashes"][name], "{name}: law on (G1 = 0, arm A) differs from the pre-port build");
        }
        // control: the default G1 = 9 does change the dynamics (every case has a locked pair)
        {
            let o9 = SimOptions { law_kinetic_lock: true, ..Default::default() };
            let sim = GpuSim::new_opts(g.clone(), &st, o9.clone()).unwrap();
            let maxdg = sim.lock.dg.iter().flatten().cloned().fold(0.0, f64::max);
            assert!(maxdg > 1.0, "{name}: no locked pair to test with (max ΔG {maxdg})");
            drop(sim);
            let on9 = lock_nesting_run(&g, &st, o9, steps, frozen);
            assert_ne!(on9["after_steps"]["bonds"], off["after_steps"]["bonds"], "{name}: G1 = 9 had no effect");
        }
        println!("{name}: law off == law on (G1 = 0, arm A) == pre-port v0.3 build: {}", same_device);
    }
}

/// ADR-0023 §6.3 barrier values (test (c) of the engine port), evaluated by the kernels' own
/// pair_barrier / swap_barrier (test kernel k_test_barrier), at the ADR's §9 numbers: G0 = 4, G0s = 3,
/// a fully locked pair ΔG = G1 = 9, κ0 = 3.
///   Form/Break of the locked pair: Λ = 0 -> 13, Λ = κ0 -> 10, Λ = 8 -> 5 (arm A) vs 10 (arm F);
///   Swap breaking (or forming) it:   Λ̄ = 0 -> 12, Λ̄ = κ0 -> 9, Λ̄ = 8 -> 4 (arm A) vs 9 (arm F);
/// plus unlocked pairs, the per-term cap with unequal Λs, Swap reversal symmetry (bit for bit), the
/// clamp at 0, and with ΔG = 0 and arm A the v0.3 expressions bit for bit on random Λ.
#[test]
fn kinetic_lock_barrier_values() {
    let g = need_gpu!();
    let base = fixture("k_swap_locked"); // Track A, K = 3
    assert_eq!(base.meta.k, 3);
    let mut st = base.clone();
    st.meta.physics.other.insert("G0".into(), serde_json::json!(4.0));
    st.meta.physics.other.insert("G0s".into(), serde_json::json!(3.0));
    st.meta.physics.other.insert("kappa0".into(), serde_json::json!(3.0));
    st.meta.other.insert("physics_overrides".into(), serde_json::json!({"p_att": 0.2}));
    st.meta.dg = vec![vec![0.0, 9.0, 0.0], vec![9.0, 0.0, 0.0], vec![0.0, 0.0, 0.0]];
    let pair = |lam: f32, ti: u32, tj: u32| BarrierQuery::Pair { lam, ti, tj };
    let swap = |lab: f32, lbc: f32, ta: u32, tb: u32, tc: u32| BarrierQuery::Swap { lab, lbc, ta, tb, tc };
    // (query, arm A, arm F)
    let cases: Vec<(BarrierQuery, f32, f32)> = vec![
        (pair(0.0, 0, 1), 13.0, 13.0),
        (pair(3.0, 0, 1), 10.0, 10.0),
        (pair(8.0, 0, 1), 5.0, 10.0),
        (pair(8.0, 1, 0), 5.0, 10.0),
        (pair(20.0, 0, 1), 0.0, 10.0),
        (pair(0.0, 1, 2), 4.0, 4.0),
        (pair(3.0, 2, 2), 1.0, 1.0),
        (pair(8.0, 0, 0), 0.0, 1.0),
        (swap(0.0, 0.0, 0, 1, 2), 12.0, 12.0), // breaks the locked 0–1
        (swap(0.0, 0.0, 2, 1, 0), 12.0, 12.0), // forms it (the reverse Swap)
        (swap(3.0, 3.0, 0, 1, 2), 9.0, 9.0),
        (swap(8.0, 8.0, 0, 1, 2), 4.0, 9.0),
        (swap(8.0, 8.0, 2, 1, 0), 4.0, 9.0),
        (swap(8.0, 0.0, 0, 1, 2), 8.0, 10.5), // per-term cap: F = 12 − (3 + 0)/2
        (swap(0.0, 8.0, 2, 1, 0), 8.0, 10.5),
        (swap(30.0, 0.0, 0, 1, 2), 0.0, 10.5),
        (swap(1.0, 3.0, 1, 2, 2), 1.0, 1.0),   // unlocked: 3 − 2
        (swap(8.0, 8.0, 2, 2, 1), 0.0, 0.0),   // unlocked, F: 3 − 3
    ];
    for arm in ["A", "F"] {
        let opts = SimOptions { law_kinetic_lock: true, kinetic_lock_arm: Some(arm.into()), ..Default::default() };
        let sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
        assert_eq!(sim.lock.arm, arm);
        assert_eq!((sim.params.g0, sim.params.g0s), (4.0, 3.0));
        let qs: Vec<BarrierQuery> = cases.iter().map(|c| c.0).collect();
        let got = sim.gpu_barriers(&qs);
        for (c, gv) in cases.iter().zip(&got) {
            let want = if arm == "A" { c.1 } else { c.2 };
            println!("arm {arm}: {:?} -> {gv} (want {want})", c.0);
            assert_eq!(gv.to_bits(), want.to_bits(), "arm {arm}: {:?} gave {gv}, want {want}", c.0);
        }
        // Swap reversal symmetry, bit for bit, on random Λ (a <-> c exchanges Λab and Λbc)
        let mut fwd = vec![];
        let mut rev = vec![];
        for i in 0..2000u32 {
            let w = ark_engine::philox::philox4x32_10([i, 7, 0, 0], [3, 4]);
            let lab = (w[0] >> 8) as f32 / 16_777_216.0 * 12.0;
            let lbc = (w[1] >> 8) as f32 / 16_777_216.0 * 12.0;
            let (ta, tb, tc) = (w[2] % 3, w[3] % 3, (w[2] >> 8) % 3);
            fwd.push(swap(lab, lbc, ta, tb, tc));
            rev.push(swap(lbc, lab, tc, tb, ta));
        }
        let (gf, gr) = (sim.gpu_barriers(&fwd), sim.gpu_barriers(&rev));
        assert!(gf.iter().zip(&gr).all(|(a, b)| a.to_bits() == b.to_bits()), "arm {arm}: Swap barrier not reversal-symmetric");
    }
    // ΔG = 0, arm A: the v0.3 expressions, bit for bit (the §6.9 nesting at the level of the formula)
    let mut st0 = st.clone();
    st0.meta.dg = vec![vec![0.0; 3]; 3];
    let sim = GpuSim::new_opts(g.clone(), &st0, SimOptions { law_kinetic_lock: true, ..Default::default() }).unwrap();
    let (g0, g0s) = (sim.params.g0, sim.params.g0s);
    let mut qs = vec![];
    let mut want = vec![];
    for i in 0..3000u32 {
        let w = ark_engine::philox::philox4x32_10([i, 9, 0, 0], [5, 6]);
        let lab = (w[0] >> 8) as f32 / 16_777_216.0 * 2f32.powi((w[2] % 5) as i32);
        let lbc = (w[1] >> 8) as f32 / 16_777_216.0 * 2f32.powi((w[3] % 5) as i32);
        qs.push(pair(lab, w[2] % 3, w[3] % 3));
        want.push((g0 - lab).max(0.0));
        qs.push(swap(lab, lbc, w[2] % 3, w[3] % 3, (w[2] >> 4) % 3));
        want.push((g0s - 0.5 * (lab + lbc)).max(0.0));
    }
    let got = sim.gpu_barriers(&qs);
    for (k, (a, b)) in got.iter().zip(&want).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "ΔG = 0 arm A: {:?} gave {a}, v0.3 expression {b}", qs[k]);
    }
}

/// Frozen sweeps from the fixture state; `expo` receives the bond table (by atom id) at the START of
/// every sweep and returns that sweep's exposure counts; returns the summed exposures and the sim.
fn lock_hazard_run(
    g: &Arc<Gpu>,
    st: &State,
    opts: SimOptions,
    nsweeps: u64,
    expo: impl Fn(&[[i32; 4]]) -> Vec<u64>,
) -> (Vec<u64>, GpuSim) {
    let mut sim = GpuSim::new_opts(g.clone(), st, opts).unwrap();
    let mut prev = st.bonds.clone();
    let mut tot: Vec<u64> = vec![];
    sim.frozen_bond_samples(nsweeps, 1, 500, |bonds| {
        let e = expo(&prev);
        if tot.is_empty() {
            tot = vec![0; e.len()];
        }
        for (t, x) in tot.iter_mut().zip(e) {
            *t += x;
        }
        prev.copy_from_slice(bonds);
    });
    (tot, sim)
}

fn motif_index(st: &State) -> Vec<Vec<usize>> {
    st.meta.other["motif_index"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r.as_array().unwrap().iter().map(|x| x.as_u64().unwrap() as usize).collect())
        .collect()
}

/// Poisson agreement within k standard deviations.
fn poisson_ok(n: u64, lam: f64, k: f64) -> bool {
    (n as f64 - lam).abs() < k * lam.sqrt()
}

/// ADR-0023 M8 on the GPU (test (d) of the engine port): measured Break, Form and Swap hazards of a
/// locked bond against the barrier prediction, arms A and F, from exact exposures (the bond table at the
/// start of every frozen sweep). Fixtures from tools/make_lock_fixture.py (the oracle's M8 motifs).
///   Break/Form (X–A, |N| = 1, ΔE_Break = +1): Break p_att·e^{−(1 + G‡)}, Form p_att·e^{−G‡},
///     G‡ = max(0, G0 + ΔG − Λ_eff): bare 1 + 3 − 0 = 4; crowd (Λ = 5) arm A 3 + 3 − 5 = 1, arm F 3 + 3 − 3 = 3.
///   Swap (a–b + c <-> a + b–c, ΔE = 0, only b's visit can Swap): p_att·¼·e^{−G‡} both ways,
///     G‡ = max(0, G0s + max(ΔG_ab, ΔG_bc) − ½(Λab_eff + Λbc_eff)): locked 1 + 3 = 4, unlocked twin 1;
///     crowd (Λab = Λbc = 5) arm A 3 + 3 − 5 = 1, arm F 3 + 3 − 3 = 3.
#[test]
fn kinetic_lock_hazards() {
    let g = need_gpu!();
    // ---- Break / Form
    for (fx, arm, gs, nsweeps) in
        [("k_break_bare", "A", 4.0f64, 5000u64), ("k_break_crowd", "A", 1.0, 2500), ("k_break_crowd", "F", 3.0, 2500)]
    {
        let st = fixture(fx);
        let idx = motif_index(&st);
        let m = idx.len() as u64;
        let opts = SimOptions { kinetic_lock_arm: Some(arm.into()), ..Default::default() };
        let (ex, sim) = lock_hazard_run(&g, &st, opts, nsweeps, |b| {
            vec![idx.iter().filter(|r| b[r[0]][0] == r[1] as i32).count() as u64]
        });
        assert!(sim.lock.on && sim.lock.arm == arm && sim.lock.dg[0][1] == 3.0);
        let (expo_b, expo_f) = (ex[0], m * nsweeps - ex[0]);
        let ev = sim.read_events();
        let k = st.meta.k;
        let nb = ev.nbins;
        let pair = |v: &Vec<u64>| v[(0 * k + 1) * nb..(0 * k + 1) * nb + nb].iter().sum::<u64>();
        let (n_b, n_f) = (pair(&ev.brk), pair(&ev.form));
        let pa = sim.attempt.p_att;
        let (lam_b, lam_f) = (pa * (-(1.0 + gs)).exp() * expo_b as f64, pa * (-gs).exp() * expo_f as f64);
        let dt = st.meta.physics.dt;
        println!(
            "{fx} arm {arm}: G‡ {gs}; breaks {n_b} vs {lam_b:.0}, forms {n_f} vs {lam_f:.0}; lifetime {:.3} τ \
             (measured {:.3} τ)",
            dt / (pa * (-(1.0 + gs)).exp()),
            dt * expo_b as f64 / n_b.max(1) as f64
        );
        assert!(n_b > 300 && n_f > 300, "{fx} arm {arm}: too few events");
        assert!(poisson_ok(n_b, lam_b, 4.0), "{fx} arm {arm}: breaks {n_b} vs {lam_b}");
        assert!(poisson_ok(n_f, lam_f, 4.0), "{fx} arm {arm}: forms {n_f} vs {lam_f}");
        assert_eq!(ev.totals[3], 0, "{fx}: unexpected Swaps");
        let led = sim.read_ledger().unwrap();
        assert_eq!(led.bad(), 0);
        assert_eq!(led.q[Q_U], led.u_booked_fix(sim.u0_fix));
    }
    // ---- Swap
    for (fx, arm, locked, gs, nsweeps) in [
        ("k_swap_locked", "A", true, 4.0f64, 4500u64),
        ("k_swap_locked", "A", false, 1.0, 1000),
        ("k_swap_crowd", "A", true, 1.0, 1000),
        ("k_swap_crowd", "F", true, 3.0, 2500),
    ] {
        let mut st = fixture(fx);
        if !locked {
            st.meta.dg = vec![vec![0.0; st.meta.k]; st.meta.k]; // unlocked twin (Track A table)
        }
        let idx = motif_index(&st);
        let opts = SimOptions { kinetic_lock_arm: Some(arm.into()), ..Default::default() };
        let (ex, sim) = lock_hazard_run(&g, &st, opts, nsweeps, |bd| {
            let f = idx.iter().filter(|r| bd[r[1]][0] == r[0] as i32 && bd[r[2]][0] < 0).count() as u64;
            let rv = idx.iter().filter(|r| bd[r[1]][0] == r[2] as i32 && bd[r[0]][0] < 0).count() as u64;
            vec![f, rv]
        });
        let lock = sim.lock.dg[0][1].max(sim.lock.dg[1][2]);
        assert_eq!(lock, if locked { 3.0 } else { 0.0 });
        let ev = sim.read_events();
        let k = st.meta.k;
        let nb = ev.nbins;
        let sw = |a: usize, b: usize, c: usize| {
            let o = ((a * k + b) * k + c) * nb * nb;
            ev.swap[o..o + nb * nb].iter().sum::<u64>()
        };
        let (n_f, n_r) = (sw(0, 1, 2), sw(2, 1, 0));
        let h = sim.attempt.p_att * 0.25 * (-gs).exp();
        println!(
            "{fx} arm {arm} locked={locked}: G‡ {gs}; forward {n_f} vs {:.0}, reverse {n_r} vs {:.0}",
            h * ex[0] as f64,
            h * ex[1] as f64
        );
        assert!(n_f > 300 && n_r > 300, "{fx} arm {arm}: too few Swaps");
        assert!(poisson_ok(n_f, h * ex[0] as f64, 4.0), "{fx} arm {arm} locked={locked}: forward {n_f}");
        assert!(poisson_ok(n_r, h * ex[1] as f64, 4.0), "{fx} arm {arm} locked={locked}: reverse {n_r}");
        assert_eq!(ev.totals[3], n_f + n_r);
        let led = sim.read_ledger().unwrap();
        assert_eq!(led.bad(), 0);
        assert_eq!(led.q[Q_U], led.u_booked_fix(sim.u0_fix));
    }
}

/// Bond count per unordered type pair (lo, hi), flattened lo·K + hi.
fn pair_bond_counts(types: &[u32], bonds: &[[i32; 4]], k: usize) -> Vec<u64> {
    let mut c = vec![0u64; k * k];
    for (i, row) in bonds.iter().enumerate() {
        for &j in row.iter().take_while(|&&j| j >= 0) {
            if (i as i32) < j {
                let (a, b) = (types[i] as usize, types[j as usize] as usize);
                c[a.min(b) * k + a.max(b)] += 1;
            }
        }
    }
    c
}

/// ADR-0023 engine port test (e): statistical agreement with the oracle with the kinetic lock on (and the
/// excitation law on), small driven systems (N = 1000, one hot vent), 12 run seeds × 3000 steps from the
/// same state (oracle sequential order, engine coloured), references in testdata/<fx>/kref.json
/// (tools/make_lock_fixture.py):
///   k_cmp        Track B chemistry 6 (drawn χ; locked pairs (2,2), (2,3), (3,3)), G1 = 3, arm A;
///   k_cmp_crowd  Track A X, A, catalyst C (λ_C(X,A) = κ0, Λ > κ0 common), G1 = 3, arms A and F.
/// Compared per seed: §6.2 Form/Break/Swap totals, §6.7 flip up/down and coupled Form/Break, the mean
/// excited count per type, and for every locked pair (ΔG ≥ 1) its mean bond count and Form / Break
/// counts. Power check (oracle reference only): each locked pair's Form count moves by > 5 SE between
/// G1 = 3 and the G1 = 0 twin, and the crowd's Form total by > 5 SE between arms A and F.
#[test]
fn kinetic_lock_matches_oracle() {
    let g = need_gpu!();
    let mut worst = 0.0f64;
    for (fx, arms) in [("k_cmp", vec!["A"]), ("k_cmp_crowd", vec!["A", "F"])] {
        let base = fixture(fx);
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata").join(fx);
        let rf: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(dir.join("kref.json")).unwrap()).unwrap();
        let (steps, every) = (rf["steps"].as_u64().unwrap(), rf["every"].as_u64().unwrap());
        let k = base.meta.k;
        assert!(base.meta.law_kinetic_lock && base.meta.law_excitation && base.meta.spec_version.starts_with("v0.4"));
        let locked: Vec<(usize, usize)> =
            (0..k).flat_map(|a| (a..k).map(move |b| (a, b))).filter(|&(a, b)| base.meta.dg[a][b] >= 1.0).collect();
        assert!(!locked.is_empty());
        let mut names: Vec<String> = ["§6.2 Form", "§6.2 Break", "§6.2 Swap", "flip up", "flip down", "coupled Form",
                                      "coupled Break"].iter().map(|s| s.to_string()).collect();
        names.extend((0..k).map(|t| format!("excited t{t}")));
        for &(a, b) in &locked {
            names.extend([format!("bonds ({a},{b})"), format!("Form ({a},{b})"), format!("Break ({a},{b})")]);
        }
        let cfg_of = |arm: &str, g1: f64| {
            rf["configs"].as_array().unwrap().iter().find(|c| c["arm"] == arm && c["G1"].as_f64() == Some(g1)).unwrap()
        };
        let oracle_rows = |c: &serde_json::Value| -> Vec<Vec<f64>> {
            c["runs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| {
                    let f = |key: &str, i: usize| r[key][i].as_f64().unwrap();
                    let mut o = vec![f("totals", 1), f("totals", 2), f("totals", 3)];
                    o.extend([f("xtotals", 5), f("xtotals", 6), f("xtotals", 7), f("xtotals", 8)]);
                    o.extend((0..k).map(|t| f("excited_mean", t)));
                    for &(a, b) in &locked {
                        o.push(r["pair_bonds_mean"][a][b].as_f64().unwrap());
                        o.push(r["form_pairs"][a][b].as_f64().unwrap());
                        o.push(r["break_pairs"][a][b].as_f64().unwrap());
                    }
                    o
                })
                .collect()
        };
        let stats = |v: &Vec<Vec<f64>>, i: usize| {
            let n = v.len() as f64;
            let m = v.iter().map(|r| r[i]).sum::<f64>() / n;
            let sd = (v.iter().map(|r| (r[i] - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
            (m, sd / n.sqrt())
        };
        let g1 = cfg_of("A", 3.0)["G1"].as_f64().unwrap();
        // power checks on the oracle reference
        {
            let (on, off) = (oracle_rows(cfg_of("A", g1)), oracle_rows(cfg_of("A", 0.0)));
            for (q, &(a, b)) in locked.iter().enumerate() {
                let i = 7 + k + 3 * q + 1;
                let ((m1, s1), (m0, s0)) = (stats(&on, i), stats(&off, i));
                let z = (m1 - m0) / (s1 * s1 + s0 * s0).sqrt();
                println!("{fx}: power, Form ({a},{b}) G1 = {g1}: {m1:.1} vs G1 = 0: {m0:.1} (z {z:+.1})");
                assert!(z.abs() > 5.0, "{fx}: the lock does not move pair ({a},{b}) (z {z})");
            }
            if arms.contains(&"F") {
                let fr = oracle_rows(cfg_of("F", g1));
                let ((ma, sa), (mf, sf)) = (stats(&on, 0), stats(&fr, 0));
                let z = (ma - mf) / (sa * sa + sf * sf).sqrt();
                println!("{fx}: power, Form total arm A {ma:.0} vs arm F {mf:.0} (z {z:+.1})");
                assert!(z.abs() > 5.0, "{fx}: arms A and F do not differ (z {z})");
            }
        }
        for arm in arms {
            let ora = oracle_rows(cfg_of(arm, g1));
            let mut eng: Vec<Vec<f64>> = vec![];
            for r in cfg_of(arm, g1)["runs"].as_array().unwrap() {
                let seed = r["seed"].as_u64().unwrap();
                let mut st = base.clone();
                st.meta.run_seed = seed;
                st.meta.move_key = ark_engine::philox::derive_key(seed, ark_engine::philox::PURPOSE_MOVE);
                let opts = SimOptions { kinetic_lock_arm: Some(arm.into()), ..Default::default() };
                let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
                assert!(sim.lock.on && sim.lock.arm == arm && sim.lock.g1 == g1 && sim.lock.dg_source == "export");
                let nsamp = (steps / every) as f64;
                let mut exc = vec![0.0; k];
                let mut pb = vec![0.0; k * k];
                let ev0 = sim.read_events();
                for _ in 0..steps / every {
                    sim.advance(every);
                    for (t, c) in excited_counts(&sim, &st).iter().enumerate() {
                        exc[t] += *c as f64 / nsamp;
                    }
                    for (q, c) in pair_bond_counts(&st.types, &sim.read_bonds(), k).iter().enumerate() {
                        pb[q] += *c as f64 / nsamp;
                    }
                }
                // §8.3 on U_total: exact fixed-point identity; f32 vs f64 recompute ≤ 1e-6·max(|U|, N) (U ≈ 20 kT
                // here from cancelling terms, so a relative test on U alone would measure f32 rounding of the parts)
                let led = sim.read_ledger().unwrap();
                assert_eq!(led.bad(), 0, "bad values / capacity overflow");
                assert_eq!(led.q[Q_U], led.u_booked_fix(sim.u0_fix), "fixed-point identity on U_total broken");
                let u = total_energy_f64(&st, &to_f64(&sim.read_positions()), &sim.read_bonds())
                    + excited_energy_f64(&st.types, &sim.read_excited(), &st.meta.estar);
                assert!((led.u() - u).abs() <= 1e-6 * u.abs().max(st.meta.n as f64), "U_total {} vs f64 {u}", led.u());
                let x = sim.read_xevents().unwrap().totals;
                let ev = sim.read_events();
                let t = |i: usize| (ev.totals[i] - ev0.totals[i]) as f64;
                let mut row = vec![t(1), t(2), t(3)];
                row.extend([x[5], x[6], x[7], x[8]].map(|v| v as f64));
                row.extend(exc);
                let nb = ev.nbins;
                for &(a, b) in &locked {
                    let o = (a * k + b) * nb;
                    let d = |v: &Vec<u64>, w: &Vec<u64>| (o..o + nb).map(|q| v[q] - w[q]).sum::<u64>() as f64;
                    row.extend([pb[a * k + b], d(&ev.form, &ev0.form), d(&ev.brk, &ev0.brk)]);
                }
                eng.push(row);
            }
            for (i, nm) in names.iter().enumerate() {
                let (me, se) = stats(&eng, i);
                let (mo, so) = stats(&ora, i);
                let z = (me - mo) / (se * se + so * so).sqrt().max(1e-9);
                worst = worst.max(z.abs());
                println!("{fx} arm {arm} {nm:>14}: engine {me:9.2} ± {se:6.2}   oracle {mo:9.2} ± {so:6.2}   z {z:+.2}");
            }
        }
    }
    println!("worst |z| = {worst:.2}");
    assert!(worst < 4.0, "engine and oracle disagree (worst |z| = {worst:.2})");
}

/// ADR-0023 export bridge and flag semantics (CPU only), as the oracle's (simulation.py, run.py):
/// Track B χ in the exports equals the engine's own CHEM group-5 draw; the export's ΔG (the oracle's
/// table) equals G1·max(0, cos(χa + χb))^8 recomputed here (≤ 1e-12, and identical after the f32 cast the
/// kernels use); arm F and a G1 override are refused with the law off; tampered tables are refused; a
/// Track A chemistry without χ or ΔG cannot switch the law on; the flags survive a final-state round trip.
#[test]
fn kinetic_lock_export_contract() {
    let st = fixture("k_cmp");
    let m = &st.meta;
    assert!(m.law_kinetic_lock && m.kinetic_lock_arm.as_deref() == Some("A") && m.spec_version.starts_with("v0.4"));
    let seed = m.chemistry["seed"].as_u64().unwrap();
    let draw = ark_engine::philox::chi_track_b(seed, m.k);
    for (a, b) in draw.iter().zip(&m.chi) {
        assert!((a - b).abs() <= 2.0 * f64::EPSILON * a.abs(), "χ {b} vs CHEM group-5 draw {a}");
    }
    let kl = m.kinetic_lock(false, None).unwrap();
    assert!(kl.on && kl.arm == "A" && kl.g1 == 3.0 && kl.dg_source == "export" && kl.chi.is_some());
    let f = ark_engine::philox::lock_table_from_chi(&m.chi, 3.0, 8);
    let (mut worst, mut exact) = (0.0f64, 0);
    for a in 0..m.k {
        for b in 0..m.k {
            worst = worst.max((f[a][b] - m.dg[a][b]).abs());
            exact += (f[a][b].to_bits() == m.dg[a][b].to_bits()) as usize;
            assert_eq!(f[a][b] as f32, m.dg[a][b] as f32, "ΔG[{a}][{b}] differs after the f32 cast");
        }
    }
    println!("k_cmp: ΔG libm vs oracle (numpy): {exact}/{} entries bit-identical, worst |Δ| {worst:e}", m.k * m.k);
    assert!(worst <= 1e-12);
    assert_eq!(m.kinetic_lock(false, Some("F")).unwrap().arm, "F");
    assert!(m.kinetic_lock(false, Some("B")).is_err());
    // the export's table must follow the formula (Track B) and be symmetric and ≥ 0
    let mut t = m.clone();
    t.dg[2][3] += 1e-6;
    assert!(t.kinetic_lock(false, None).is_err(), "asymmetric / off-formula table accepted");
    let mut t = m.clone();
    t.chi[0] += 1e-6;
    assert!(t.kinetic_lock(false, None).is_err(), "tampered χ accepted");
    let mut t = m.clone();
    t.other.get_mut("physics_overrides").unwrap()["G1"] = serde_json::json!(4.0);
    assert!(t.kinetic_lock(false, None).is_err(), "table at G1 = 3 accepted for G1 = 4");
    t.dg.clear();
    let kl4 = t.kinetic_lock(false, None).unwrap();
    assert!(kl4.dg_source == "chi" && (kl4.dg[2][3] - 4.0 / 3.0 * m.dg[2][3]).abs() < 1e-12);
    // law off: arm F and a G1 override are refused; zeros otherwise
    let n = fixture("n4000").meta;
    let off = n.kinetic_lock(false, None).unwrap();
    assert!(!off.on && !off.arm_f() && off.dg.iter().flatten().all(|&v| v == 0.0));
    assert!(n.kinetic_lock(false, Some("F")).is_err(), "arm F with the law off accepted");
    let mut t = n.clone();
    t.other.entry("physics_overrides").or_insert(serde_json::json!({}))["G1"] = serde_json::json!(0.0);
    assert!(t.kinetic_lock(false, None).is_err(), "G1 override with the law off accepted");
    // an old Track B export (no χ, no ΔG) can be switched on: χ re-derived, ΔG from the formula at G1 = 9
    let on = n.kinetic_lock(true, Some("F")).unwrap();
    assert!(on.on && on.arm_f() && on.g1 == 9.0 && on.kappa0 == 3.0 && on.dg_source == "chi");
    assert_eq!(on.chi.unwrap(), ark_engine::philox::chi_track_b(n.chemistry["seed"].as_u64().unwrap(), n.k));
    // Track A without χ or ΔG cannot switch the law on
    let mut a = fixture("k_break_bare").meta;
    assert_eq!(a.kinetic_lock(false, None).unwrap().dg[0][1], 3.0);
    a.chi.clear();
    a.dg.clear();
    assert!(a.kinetic_lock(false, None).is_err());
    let mut a = fixture("k_break_bare").meta;
    a.dg[0][0] = -1.0;
    assert!(a.kinetic_lock(false, None).is_err(), "negative ΔG accepted");
    // spec labels (oracle run.py)
    assert_eq!(ark_engine::spec_version(false, false, "A", false), "v0.2.3");
    assert_eq!(ark_engine::spec_version(true, false, "A", false), "v0.3-draft");
    assert_eq!(ark_engine::spec_version(false, true, "F", false), "v0.4-draft");
    assert_eq!(ark_engine::spec_version(true, true, "F", false), "v0.4-draft");
    assert_eq!(ark_engine::spec_version(false, true, "A", false), "v0.4");     // spec v0.4 run label (arm A)
    assert_eq!(ark_engine::spec_version(true, true, "A", false), "v0.4");
    // final-state round trip keeps the flags, the arm, χ and ΔG
    let tmp = std::env::temp_dir().join(format!("ark_lock_rt_{}", std::process::id()));
    let pos: Vec<[f32; 2]> = st.pos.iter().map(|p| [p[0] as f32, p[1] as f32]).collect();
    let mut stf = st.clone();
    stf.meta.kinetic_lock_arm = Some("F".into());
    stf.write_with(&tmp, &pos, &st.bonds, Some(&st.exc), 7).unwrap();
    let back = State::load(&tmp).unwrap();
    assert!(back.meta.law_kinetic_lock && back.meta.kinetic_lock_arm.as_deref() == Some("F"));
    assert_eq!((back.meta.chi.clone(), back.meta.dg.clone()), (m.chi.clone(), m.dg.clone()));
    assert!(back.meta.kinetic_lock(false, None).unwrap().arm_f());
    let _ = std::fs::remove_dir_all(&tmp);
}

/// ADR-0023 (§10.5): with the lock on (arm F, excitation on, catalysts that engage the cap), runs are
/// bit-identical across workgroup size, submit chunking, reorder schedule and subgroup vs workgroup
/// reductions, and repeat bit for bit.
#[test]
fn kinetic_lock_determinism() {
    let g = need_gpu!();
    let st = fixture("k_cmp_crowd");
    let run = |wg: u32, chunk: u32, reorder: u32, sg: bool| {
        let opts =
            SimOptions { wg: Some(wg), subgroups: Some(sg), kinetic_lock_arm: Some("F".into()), ..Default::default() };
        let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
        assert!(sim.lock.arm_f() && sim.params.kappa0 == 3.0);
        sim.steps_per_submit = chunk;
        sim.reorder_every = reorder;
        sim.advance(1500);
        state_hashes_x(&sim)
    };
    let a = run(64, 250, 200, true);
    assert_eq!(a, run(64, 250, 200, true), "repeat differs");
    for (wg, chunk, reorder, sg) in [(256, 37, 7, false), (128, 1, 0, true), (32, 50, 13, true)] {
        assert_eq!(a, run(wg, chunk, reorder, sg), "wg {wg}, chunk {chunk}, reorder {reorder}, subgroups {sg}");
    }
}

// ------------------------------------------------------------------ ADR-0024 (spec v0.6, light)

/// The ADR-0024 nesting cases (light off = v0.4): (name, fixture, steps, frozen sweeps), all with the
/// kinetic lock on at the default G1 = 9, arm A. x_off: excitation law off (n4000v: vents, reactions);
/// x_on: the excitation law on (x_cmp: hot vent, channel active); x_on_dead: uniform T = 2.5 (x_dead).
const LIGHT_NEST_CASES: [(&str, &str, u64, u64); 3] =
    [("x_off", "n4000v", 600, 100), ("x_on", "x_cmp", 1500, 200), ("x_on_dead", "x_dead", 600, 100)];

fn light_nesting_ref_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata/nesting_v04.json")
}

/// Writes testdata/nesting_v04.json from the current build (run once on the pre-port engine).
#[test]
#[ignore]
fn write_light_nesting_reference() {
    let g = need_gpu!();
    let mut hashes = serde_json::Map::new();
    for (name, fx, steps, frozen) in LIGHT_NEST_CASES {
        let st = fixture(fx);
        let o = SimOptions { law_kinetic_lock: true, ..Default::default() };
        hashes.insert(name.into(), lock_nesting_run(&g, &st, o, steps, frozen));
    }
    let doc = serde_json::json!({
        "device": g.device_string(),
        "note": "v0.4 engine before the ADR-0024 port (git 8164075, unmodified src), kinetic lock on (G1 = 9, arm A), \
                 wg 128; x_off = n4000v 600 steps + 100 frozen sweeps, x_on = x_cmp 1500 + 200, x_on_dead = x_dead 600 + 100",
        "hashes": hashes,
    });
    std::fs::write(light_nesting_ref_path(), serde_json::to_string_pretty(&doc).unwrap()).unwrap();
    println!("{doc}");
}

/// Light ledger slot as a fixed-point number, and the exact Σ_t (up_t − down_t)·fix(E*_t) that the
/// Flip bookings must add up to (every Flip and only Flips are booked to the light line, §8.2 v0.5).
fn light_books(sim: &GpuSim, st: &State) -> (i128, i128) {
    let led = sim.read_ledger().unwrap();
    let slot = sim.light_slot().expect("light on");
    let x = sim.read_xevents().unwrap();
    let mut want = 0i128;
    for t in 0..st.meta.k {
        let q = fix(st.meta.estar[t] as f32).unwrap() as i128;
        want += (x.flip[2 * t] as i128 - x.flip[2 * t + 1] as i128) * q;
    }
    (led.q[slot], want)
}

/// ADR-0024 nesting (R2) and flag semantics. Reference hashes were recorded from the unmodified v0.4
/// build (git 8164075) on this device (testdata/nesting_v04.json; another device skips the cross-build
/// comparison), with the kinetic lock on (G1 = 9, arm A) and the excitation law off (n4000v) and on
/// (x_cmp, x_dead):
/// (a) light off: hash-identical to the pre-port build, and the two former padding words stay 0;
/// (b) light on at T_L = T(x) everywhere (x_dead: uniform T = 2.5, T_L = 2.5): positions, forces, energies,
///     bonds, events and e are the light-off ones bit for bit; only the Flip heat moves to the light slot
///     (exactly, in fixed point: Q_hot(off) = Q_hot(on) + Q_L(on));
/// (c) control: light on at T_L = 3 changes the x_cmp state;
/// (d) light needs the excitation law; a T_L override needs light; T_L > 0; spec label v0.5-draft (arm A)
///     and v0.6 (arm F, spec v0.6 run label).
#[test]
fn light_nesting() {
    let g = need_gpu!();
    let reff: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(light_nesting_ref_path()).unwrap()).unwrap();
    let same_device = reff["device"].as_str() == Some(g.device_string().as_str());
    if !same_device {
        println!("device differs from the reference ({}); skipping the cross-build comparison", reff["device"]);
    }
    let lock = SimOptions { law_kinetic_lock: true, ..Default::default() };
    for (name, fx, steps, frozen) in LIGHT_NEST_CASES {
        let st = fixture(fx);
        {
            let sim = GpuSim::new_opts(g.clone(), &st, lock.clone()).unwrap();
            assert!(!sim.light.on && sim.params.t_light == 0.0 && sim.params.light_slot == 0 && sim.light_slot().is_none());
        }
        let off = lock_nesting_run(&g, &st, lock.clone(), steps, frozen);
        if same_device {
            assert_eq!(off, reff["hashes"][name], "{name}: light off differs from the pre-port v0.4 build");
        }
        println!("{name}: light off == pre-port v0.4 build: {same_device}");
    }
    // (b) T_L = T everywhere: same trajectory, Flip heat on the light line
    let st = fixture("x_dead");
    let t = st.meta.vents[0][3];
    let mut stl = st.clone();
    stl.meta.law_light = true;
    stl.meta.other.entry("physics_overrides").or_insert(serde_json::json!({}))["T_L"] = serde_json::json!(t);
    let run = |s: &State| {
        let mut sim = GpuSim::new_opts(g.clone(), s, SimOptions { wg: Some(128), ..lock.clone() }).unwrap();
        sim.advance(800);
        sim
    };
    let (a, b) = (run(&st), run(&stl));
    assert!(b.light.on && b.light.t_l == t && b.params.t_light == t as f32 && b.light_slot() == Some(2));
    let (mut ha, mut hb) = (state_hashes_x(&a), state_hashes_x(&b));
    assert_ne!(ha["ledger"], hb["ledger"]);
    ha["ledger"] = serde_json::json!(null);
    hb["ledger"] = serde_json::json!(null);
    assert_eq!(ha, hb, "light at T_L = T changed the trajectory");
    let (la, lb) = (a.read_ledger().unwrap(), b.read_ledger().unwrap());
    assert!(lb.q[2] != 0 && la.q[2] == 0);
    assert_eq!(la.q[1], lb.q[1] + lb.q[2], "Flip heat not moved exactly to the light line");
    assert_eq!(la.q[0], lb.q[0]);
    assert_eq!(&la.q[4..], &lb.q[4..], "R, Σ_env, U differ");
    let (ql, want) = light_books(&b, &stl);
    assert_eq!(ql, want);
    // (c) control
    let stc = fixture("x_cmp");
    let o = SimOptions { law_light: true, ..lock.clone() };
    let on = lock_nesting_run(&g, &stc, o, 1500, 200);
    let off = lock_nesting_run(&g, &stc, lock.clone(), 1500, 200);
    assert_ne!(on["after_steps"]["excited"], off["after_steps"]["excited"], "light T_L = 3 had no effect");
    // (d) flag semantics (as oracle simulation.py) and labels
    let n4 = fixture("n4000v");
    let err = GpuSim::new_opts(g.clone(), &n4, SimOptions { law_light: true, ..Default::default() }).err().unwrap();
    assert!(format!("{err:#}").contains("excitation"), "{err:#}");
    let mut s2 = stc.clone();
    s2.meta.other.entry("physics_overrides").or_insert(serde_json::json!({}))["T_L"] = serde_json::json!(2.0);
    assert!(GpuSim::new_opts(g.clone(), &s2, SimOptions::default()).is_err(), "T_L override with light off accepted");
    s2.meta.other.get_mut("physics_overrides").unwrap()["T_L"] = serde_json::json!(0.0);
    assert!(s2.meta.light(true, true).is_err(), "T_L = 0 accepted");
    assert_eq!(stc.meta.light(true, true).unwrap().t_l, 3.0);
    assert_eq!(ark_engine::spec_version(true, true, "A", true), "v0.5-draft");
    assert_eq!(ark_engine::spec_version(true, false, "A", true), "v0.5-draft");
    // spec v0.6 run label: excitation, lock with arm F, and light, all on; nothing else
    assert_eq!(ark_engine::spec_version(true, true, "F", true), "v0.6");
    assert_eq!(ark_engine::spec_version(true, false, "F", true), "v0.5-draft");
    assert_eq!(ark_engine::spec_version(true, true, "F", false), "v0.4-draft");
}

/// ADR-0024 engine port: statistical agreement with the oracle with light on (T_L = 3) on the x_cmp
/// system (N = 1000, a hot vent T = 4, T0 = 1). Both codes run the same 12 run seeds for 3000 steps from
/// the same state (oracle sequential, engine coloured; reference testdata/x_cmp/lref.json from
/// tools/make_x_fixture.py --only x_cmp_light); per-seed means of the excited count per type, the
/// window's §6.7 and §6.2 event counts, and the light line Q_L must agree within the combined
/// statistical error. Each run also closes the ledger with the light line (exact fixed point, and
/// ≤ 1e-6 against a float64 recompute) and books exactly Σ ±fix(E*) of its Flips to the light slot.
#[test]
fn light_matches_oracle() {
    let g = need_gpu!();
    let base = fixture("x_cmp");
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata/x_cmp");
    let rf: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(dir.join("lref.json")).unwrap()).unwrap();
    assert_eq!(rf["light"]["T_L"].as_f64(), Some(3.0));
    let (steps, every) = (rf["steps"].as_u64().unwrap(), rf["every"].as_u64().unwrap());
    let k = base.meta.k;
    let names: Vec<String> = (0..k)
        .map(|t| format!("excited t{t}"))
        .chain(["flip up", "flip down", "coupled Form", "coupled Break", "§6.2 Form", "§6.2 Break", "§6.2 Swap", "Q_light"]
            .iter().map(|s| s.to_string()))
        .collect();
    let mut eng: Vec<Vec<f64>> = vec![];
    let mut ora: Vec<Vec<f64>> = vec![];
    for r in rf["runs"].as_array().unwrap() {
        let seed = r["seed"].as_u64().unwrap();
        let f = |key: &str, i: usize| r[key][i].as_f64().unwrap();
        let mut o: Vec<f64> = (0..k).map(|t| f("excited_mean", t)).collect();
        o.extend([f("xtotals", 5), f("xtotals", 6), f("xtotals", 7), f("xtotals", 8)]);
        o.extend([f("totals", 1), f("totals", 2), f("totals", 3), r["q_light"].as_f64().unwrap()]);
        ora.push(o);
        let mut st = base.clone();
        st.meta.run_seed = seed;
        st.meta.move_key = ark_engine::philox::derive_key(seed, ark_engine::philox::PURPOSE_MOVE);
        let mut sim = GpuSim::new_opts(g.clone(), &st, SimOptions { law_light: true, ..Default::default() }).unwrap();
        assert!(sim.light.on && sim.light_slot() == Some(2) && sim.params.t_light == 3.0);
        let mut acc = vec![0.0; k];
        for _ in 0..steps / every {
            sim.advance(every);
            for (t, c) in excited_counts(&sim, &st).iter().enumerate() {
                acc[t] += *c as f64 / (steps / every) as f64;
            }
        }
        check_ledger_x(&sim, &st);
        let (ql, want) = light_books(&sim, &st);
        assert_eq!(ql, want, "seed {seed}: light slot is not exactly the Flip bookings");
        let x = sim.read_xevents().unwrap().totals;
        let ev = sim.read_events().totals;
        acc.extend([x[5], x[6], x[7], x[8], ev[1], ev[2], ev[3]].map(|v| v as f64));
        acc.push(ark_engine::sim::unfix128(ql));
        eng.push(acc);
    }
    let stats = |v: &Vec<Vec<f64>>, i: usize| {
        let n = v.len() as f64;
        let m = v.iter().map(|r| r[i]).sum::<f64>() / n;
        let sd = (v.iter().map(|r| (r[i] - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
        (m, sd / n.sqrt())
    };
    let mut worst = 0.0f64;
    for (i, nm) in names.iter().enumerate() {
        let (me, se) = stats(&eng, i);
        let (mo, so) = stats(&ora, i);
        let z = (me - mo) / (se * se + so * so).sqrt().max(1e-9);
        worst = worst.max(z.abs());
        println!("{nm:>14}: engine {me:9.2} ± {se:6.2}   oracle {mo:9.2} ± {so:6.2}   z {z:+.2}");
    }
    assert!(worst < 4.0, "engine and oracle disagree with light on (worst |z| = {worst:.2})");
}

/// ADR-0024 ledger (R3, §8.3) and R7 on the GPU. A driven light-on run (x_cmp with the kinetic lock, light
/// T_L = 3 > T0 = 1, hot vent), full steps then frozen sweeps, re-basing every 700 steps:
/// (a) U_total = U(0) + Q_cold + Q_hot + Q_L + R holds exactly in fixed point at every check and agrees
///     with a float64 recompute (≤ 1e-6 relative);
/// (b) the light slot holds exactly Σ_t (up_t − down_t)·fix(E*_t): every Flip, and nothing else (no motion
///     or reaction heat), is booked to the light line, across re-bases;
/// (c) Σ_env grows over the driven run (after a burn-in of 1000 steps) and the light line absorbs (Q_L > 0);
/// (d) R7: no int64 slot (the light one included) comes near 2^62 between re-bases; the worst case per
///     re-base window, N·max E*·rebase_every in fixed point, stays below 2^62 for this run; and the
///     host guard refuses any slot at 2^62, the light slot included (`ledger_overflow`).
#[test]
fn light_ledger_closes_and_no_overflow() {
    let g = need_gpu!();
    let st = fixture("x_cmp");
    let opts = SimOptions { law_light: true, law_kinetic_lock: true, ..Default::default() };
    let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
    sim.rebase_every = 700;
    let slot = sim.light_slot().unwrap();
    let mut s1 = 0.0;
    let mut max_raw = 0u64;
    for i in 0..8 {
        sim.advance(500);
        check_ledger_x(&sim, &st);
        let (ql, want) = light_books(&sim, &st);
        assert_eq!(ql, want, "chunk {i}: light slot is not exactly the Flip bookings");
        let raw = sim.ledger_raw();
        assert!(ark_engine::sim::ledger_overflow(&raw).is_none());
        max_raw = max_raw.max(raw[slot].unsigned_abs());
        if i == 1 {
            s1 = sim.read_ledger().unwrap().s();
        }
    }
    let s8 = sim.read_ledger().unwrap().s();
    assert!(s8 > s1, "Σ_env did not grow over 3000 driven steps ({s1} -> {s8})");
    sim.advance_frozen(500);
    check_ledger_x(&sim, &st);
    let (ql, want) = light_books(&sim, &st);
    assert_eq!(ql, want);
    let led = sim.read_ledger().unwrap();
    println!("Q classes {:?}, Q_L {:.3}, R {:.3}, Σ_env {:.3}, max |raw light| {max_raw:e}",
             (0..3).map(|c| led.q_class(c)).collect::<Vec<_>>(), led.q_class(slot), led.r(), led.s());
    assert!(led.q_class(slot) > 0.0, "the light line did not absorb");
    // (d) R7
    let emax = st.meta.estar.iter().cloned().fold(0.0, f64::max);
    let worst = st.meta.n as f64 * emax * sim.rebase_every as f64 * 4294967296.0;
    assert!(worst < (1u64 << 62) as f64, "worst-case light accumulation per re-base {worst:e} ≥ 2^62");
    assert!((max_raw as f64) < 1e-6 * (1u64 << 62) as f64);
    let mut raw = [0i64; ark_engine::sim::NQ];
    assert_eq!(ark_engine::sim::ledger_overflow(&raw), None);
    raw[slot] = (1i64 << 62) - 1;
    assert_eq!(ark_engine::sim::ledger_overflow(&raw), None);
    raw[slot] = 1i64 << 62;
    assert_eq!(ark_engine::sim::ledger_overflow(&raw), Some(slot));
    raw[slot] = -(1i64 << 62);
    assert_eq!(ark_engine::sim::ledger_overflow(&raw), Some(slot));
}

/// Vent states for the grid test: `per_axis`² vents of radius r on a jittered lattice, T_v alternating between two
/// values, some across the box edge and (with a large r) overlapping.
fn with_vents(st: &State, per_axis: usize, r: f64) -> State {
    let mut s = st.clone();
    let (l, m) = (s.meta.l, &mut s.meta);
    let step = l / per_axis as f64;
    m.vents.clear();
    m.vent_class.clear();
    for i in 0..per_axis * per_axis {
        let (x, y) = ((i % per_axis) as f64, (i / per_axis) as f64);
        let t = if i % 3 == 0 { 0.5 } else { 3.0 };
        m.vents.push([x * step + 0.37 * (i % 5) as f64, y * step - 0.21 * (i % 4) as f64, r, t]);
        m.vent_class.push(if i % 3 == 0 { 2 } else { 1 });
    }
    m.class_t = vec![1.0, 3.0, 0.5];
    s
}

/// §7.1: finding vents through the grid gives the same bits as looping over all of them: positions, bonds, forces,
/// energies and every ledger line (heat per bath class, entropy), for few, many, small and overlapping vents.
#[test]
fn vent_grid_matches_loop() {
    let g = need_gpu!();
    let base = fixture("n4000v");
    let light = fixture("x_cmp");
    let cases = [
        ("n4000v, 2 vents", base.clone(), false),
        ("x_cmp with locks and light, 1 vent", light, true),
        ("16 vents", with_vents(&base, 4, 5.0), false),
        ("36 vents", with_vents(&base, 6, 4.0), false),
        ("36 overlapping vents", with_vents(&base, 6, 9.0), false),
        ("100 vents", with_vents(&base, 10, 2.5), false),
    ];
    for (name, st, laws) in cases {
        let run = |grid: Option<bool>| {
            let opts = SimOptions {
                law_kinetic_lock: laws,
                kinetic_lock_arm: laws.then(|| "F".to_string()),
                law_light: laws,
                vent_grid: grid,
                ..Default::default()
            };
            let mut sim = GpuSim::new_opts(g.clone(), &st, opts).unwrap();
            sim.advance(1500);
            let led = sim.read_ledger().unwrap();
            assert_eq!(led.bad(), 0, "{name}");
            (state_hashes(&sim), led)
        };
        let (a, la) = run(Some(false));
        let (b, lb) = run(Some(true));
        let (c, lc) = run(None);
        assert_eq!(a, b, "{name}: grid differs from loop");
        assert_eq!(la, lb, "{name}: ledger");
        assert_eq!((&a, &la), (&c, &lc), "{name}: default");
        assert!(la.q_class(1).abs() > 0.0, "{name}: no heat from the vents");
        println!("{name}: same bits; heat per class {:?}", (0..st.meta.class_t.len()).map(|q| la.q_class(q)).collect::<Vec<_>>());
    }
}

/// The same in a box as wide as the million-atom worlds, where f32 positions are coarsest (about 1e-4 σ): the fixture
/// repeated 16 x 16 (L = 16 times larger) with 400 vents, grid against loop.
#[test]
fn vent_grid_matches_loop_large_box() {
    let g = need_gpu!();
    let base = fixture("n4000v");
    let (n0, l0, k) = (base.pos.len(), base.meta.l, 16usize);
    let mut st = base.clone();
    st.meta.l = l0 * k as f64;
    st.meta.n = n0 * k * k;
    st.pos.clear();
    st.types.clear();
    st.bonds.clear();
    for t in 0..k * k {
        let (ox, oy) = ((t % k) as f64 * l0, (t / k) as f64 * l0);
        st.pos.extend(base.pos.iter().map(|p| [((p[0] + ox) as f32) as f64, ((p[1] + oy) as f32) as f64]));
        st.types.extend_from_slice(&base.types);
        st.bonds.extend(base.bonds.iter().map(|r| r.map(|j| if j < 0 { j } else { j + (t * n0) as i32 })));
    }
    st.exc = vec![0; st.meta.n];
    let st = with_vents(&st, 20, 8.0);
    let run = |grid: bool| {
        let mut sim = GpuSim::new_opts(g.clone(), &st, SimOptions { vent_grid: Some(grid), ..Default::default() }).unwrap();
        sim.advance(300);
        let led = sim.read_ledger().unwrap();
        assert_eq!(led.bad(), 0);
        (state_hashes(&sim), led)
    };
    let (a, b) = (run(false), run(true));
    assert_eq!(a, b, "grid differs from loop, L = {}", st.meta.l);
    println!("large box: same bits, n = {}, L = {}", st.meta.n, st.meta.l);
}
