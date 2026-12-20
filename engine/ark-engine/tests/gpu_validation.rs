//! GPU validation against the oracle (fixtures in engine/testdata, made by
//! engine/tools/export_oracle_state.py). Needs a GPU adapter; set
//! ARK_SKIP_GPU_TESTS=1 to skip on machines without one.

use ark_engine::gpu::Gpu;
use ark_engine::observe::{excited_energy_f64, to_f64, total_energy_f64};
use ark_engine::philox::{fix, philox4x32_10};
use ark_engine::observe::molecule_stats;
use ark_engine::observe::RadialProfile;
use ark_engine::sim::{Events, GpuSim, HistSpec, SimOptions, Q_U};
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
