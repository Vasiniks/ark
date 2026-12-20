//! GPU validation against the oracle (fixtures in engine/testdata, made by
//! engine/tools/export_oracle_state.py). Needs a GPU adapter; set
//! ARK_SKIP_GPU_TESTS=1 to skip on machines without one.

use ark_engine::gpu::Gpu;
use ark_engine::observe::{to_f64, total_energy_f64};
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
