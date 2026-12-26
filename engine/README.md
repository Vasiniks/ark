# ARK engine (Rust + wgpu): motion and reactions

GPU implementation of spec v0.2.3:
- §4 energy and forces; §5 Leimkuhler–Matthews motion; §7 temperature landscape;
- §6 reactions (Form / Break / Swap, catalysis Λ, transition-state acceptance), as a
  spatially coloured sweep (§10.3);
- §8 Sekimoto heat, integrator line, reaction heat and entropy, with an exact
  fixed-point ledger;
- the §10 determinism rules; ADR-0014 (bit-exact replay per build, backend and device).

The Python oracle in `oracle/` is the reference for every kernel, and the cross-platform
reference for statistics.

Status (2026-12-19):
- Phase 1 (motion) and phase 2 (reactions) are validated against the oracle.
- Philox is bit-exact; forces agree to 1e-6; short trajectories track the oracle.
- The coloured reaction sweep reproduces exact Boltzmann bond distributions.
- Equilibrium bond and molecule statistics agree with the oracle within their errors.
- Runs are bit-identical when repeated on one device.
- Phase 2 design, detailed-balance argument and results: `PHASE2.md`.
- 2026-12-20: the ADR-0022 excitation law (PROPOSED, spec v0.3-draft) is ported; it is off
  unless the export or `--law-excitation` switches it on (see "Excitation law" below).
- 2026-12-20: the ADR-0023 kinetic-lock law (PROPOSED, spec v0.4-draft, arms A and F) is ported; it
  is off unless the export or `--law-kinetic-lock` switches it on (see "Kinetic-lock law" below).
- 2026-12-21: the ADR-0024 light law (accepted together with arm F, spec v0.6) is ported; it is off unless the
  export or `--law-light` switches it on (see "Light law" below).

## Build, test, run

```sh
cd engine
cargo build --release -j 4
cargo test --release -- --test-threads=2       # needs a GPU adapter (see note); about 2.5 min on the RTX 5070
./target/release/ark-engine info                # adapter, limits, tuning
./target/release/ark-engine validate --state testdata/n4000
./target/release/ark-engine run --state testdata/n4000 --steps 20000 --n-obs 100
./target/release/ark-engine run --state testdata/n4000v --steps 20000 --render-every 200   # PNG frames + mp4
./target/release/ark-engine sample --state DIR --seeds 1,2,3 --burn 10000 --steps 100000 --every 100 \
    [--pair-hist] --out samples.json                       # equilibrium samples (validation (b))
./target/release/ark-engine bench --state DIR [--state DIR ...] --steps 1000 --wg 64,128,256 [--no-reactions]
./target/release/ark-engine profile --state DIR --wg 128     # µs per kernel (diagnostic)
```

Common options:
- `--k-att K`: the §6.2 attempt rate. By default it is the export's k_att, which is
  100/τ, or 100/τ for v0.2.2 exports.
  - p_att = k_att·Δt, and must be ≤ 0.2 (v0.2.3, ADR-0015).
  - An explicit p_att (a test override recorded in the export's `physics_overrides`,
    as in the detailed-balance fixtures) obeys the same bound: like the oracle, the
    engine refuses any p_att > 0.2, with no exemption for tests.
  - config.json records k_att, p_att and where p_att came from.
- `--no-reactions`: p_att = 0, recorded as a physics override.
- `--rxn-hist-width W [--rxn-hist-bins N] [--hist-every K] [--profile-every P]` (exp-010b; `run` only):
  the reaction-event histogram. It is off by default and is observation only: no kernel reads it.
  - Every accepted Form, Break and Swap is binned by the torus distance of its reaction point to the
    nearest vent centre. The reaction point is the pair midpoint, or the Swap centroid.
  - Recorded per bin: the count, Σ ΔU (exact fixed point) and the type pair.
  - Counters are integer atomics (§10.5). Positions, bonds, ledger and events are bit-identical with
    it on or off (test `rxn_hist_observation_only`).
  - Every K steps, `rxn_hist.jsonl` gets the cumulative histogram. With `--profile-every P` it also
    gets the window's host-side radial profile: atoms, bond count and Σ B, sampled every P steps.
  - The layout is in `config.json` under `rxn_hist`.
- `--colours 2|3`: colours per axis of the reaction grid.
- `--run-seed S`.

- The Claude Code sandbox hides the Metal device ("metal found no adapters"). GPU
  commands and tests must run outside it. `ARK_SKIP_GPU_TESTS=1` skips the GPU tests.
- `ARK_BACKEND=metal|vulkan` forces a backend.
- Tuning overrides: `ARK_WG`, `ARK_REORDER_EVERY`, `ARK_NO_SUBGROUPS=1`.

### State files: oracle → engine

`tools/export_oracle_state.py` writes a directory in the format `ark-export-v1`, which is
documented in `tools/ark_export.py`. It holds meta.json, positions, types, bonds,
optionally the oracle's forces and energies and short p_att = 0 trajectories, and
Philox vectors. L is rounded to an f32 value and positions are f32-exact, so both codes
start from bit-identical coordinates.

```sh
oracle/.venv/bin/python engine/tools/export_oracle_state.py --N 4000 --chem-seed 1 --run-seed 1 \
    --pre-steps 3000 --traj 1,10,100 --out engine/testdata/n4000            # oracle reactions → bonds
oracle/.venv/bin/python engine/tools/export_oracle_state.py --N 4000 --chem-seed 2 --run-seed 3 \
    --pre-steps 2000 --vent c,c,15,3 --vent 10,20,8,0.5 --traj 1,10,100 --out engine/testdata/n4000v
oracle/.venv/bin/python engine/tools/export_oracle_state.py --N 1000000 --no-forces --out DIR   # large N
```

- `--pre-steps` runs the full oracle (with reactions) to get a bonded state.
- `tools/export_from_run.py --run runs/<oracle run> --out DIR` exports an oracle run's
  final state, with its RunConfig (designed chemistries and overrides included).
- Exports carry λ and the oracle chemistry config (`tools/add_lam.py` upgrades older
  exports).
- A run's `final_state/` is again an export directory. It can be resumed with
  `ark-engine run --state`, or loaded into the oracle with
  `tools/ark_export.py::sim_from_export`.

### Run directory contract

`ark-engine run` writes `runs/<id>/` (default root `<repo>/runs`, or `--out`) with the
same files as `oracle/ark_oracle/run.py`:

- `config.json`, `progress.json` (rewritten atomically about every 2 s), `metrics.csv`
  and `ledger.csv`.
- `final_state/`.
- `snapshots/pos_<step>.f32` and `bonds_<step>.i32` with `--snapshot-every`.
- `frames/frame_NNNNNN.png` with `--render-every K` (CPU-side, from a readback every K
  steps), and `media/run.mp4` if ffmpeg is on the PATH.
  - Atoms are dots coloured by type, with the palette of `oracle/ark_oracle/render.py`.
  - Bonds are grey lines, and vents are tinted discs.
- `final_state/events.json`: event histograms in the oracle's layout.
- `config.json` records the device string (adapter, backend, driver, wgpu version), the
  reaction grid and colour sequence, and the tuning.

metrics.csv has the oracle's columns, in the oracle's order:

| Column | Phase 1 value |
|---|---|
| step, time | absolute; the step counter continues from the export |
| U, U_booked, Q_cold, Q_hot, Q_<class> (only when there are more than 2 classes), R_integrator, ledger_error, entropy_prod | from the ledger |
| n_bonds, n_molecules, n_distinct, largest_molecule | CPU, from a bond readback at every row: union-find components, WL hash identical to the oracle's (`--no-molecules` skips them) |
| max_local_density | measured on the CPU at every row |
| form_events, break_events, swap_events | cumulative GPU event counters (64-bit) |
| steps_per_sec | measured |
| U_cpu_f64 (extra, with `--cpu-check`) | float64 recompute on the CPU |

`--run-seed S` overrides the export's run seed and re-derives the MOVE key.

### exp-003 runner

`tools/exp003.py` runs the preregistered exp-003 pilot
(`lab/experiments/exp-003-chemistry-map-pilot/README.md`) on the engine. Its commands
are `init`, `throughput`, `run --jobs K` (resumable), `status` and `analyze`; the file's
docstring documents the measurements. Two run options exist for it:
- `--molecules-log`: one JSON line per metrics row with the size histogram and bonds by
  type pair.
- `--prune-frames`: keep only the last PNG once the mp4 is written.

ledger.csv's `atoms_ok` and `bonds_ok` are real checks at every metrics row, the same
ones the oracle makes. `atoms_ok` checks that the slot map is a permutation and every
atom keeps its type. `bonds_ok` checks the §2.3 bond table. A violation stops the run.

## Design

Files:

- `src/gpu.rs` is the backend boundary: adapter selection and `Tuning`. Tuning is the
  only place for device knobs: workgroup size, steps per submit, reorder interval and
  subgroups.
- `src/sim.rs`: buffers, pipelines and the step loop.
- `src/shaders/engine.wgsl`: all kernels.
- `src/philox.rs`: CPU mirror of Philox and the fixed-point conversion.
- `src/validate.rs`: comparisons against the oracle.
- `src/observe.rs`: float64 CPU checks.
- `src/rundir.rs`: output contract.

- `src/observe.rs`: float64 CPU checks and molecule observables.
- `src/render.rs`: PNG frames and the mp4 encoder call.

One step is one compute pass with these dispatches, recorded 250 steps per command
buffer. The GPU owns the step counter, and the host reads back only at metrics rows.

1. `k_move`: the §5 Leimkuhler–Matthews update.
   - Noise is Philox(run_seed, MOVE, (step, id)) and (step+1, id), using Box–Muller on
     u24(w0) and u24(w2).
   - T(x_old) is computed per §7.1, together with the bath class.
   - Wraps positions (§5.1) and bins the atom into its cell. The cell count is a u32
     atomic add.
2. `k_scan_blocks`, `k_scan_top`, `k_scan_add`: exclusive prefix sum of the cell counts.
3. `k_scatter`: atomic slot within the cell. Counts are left at 0 for the next step.
4. `k_sort`: per cell, insertion sort by atom id. This makes the neighbour order
   deterministic (§10.5) and writes a cell-sorted (x, y, type, id) array.
5. `k_forces`: per-atom gather in the oracle's order.
   - Order: 3×3 stencil in order, ascending id within a cell, then bond partners in
     row order.
   - Then §8.1: Q_i = −½(F_old+F_new)·Δx at T(x_old), the residual R_i, and
     S_i = −Q_i/T.
   - Per-atom values are converted to int64 fixed point (quantum 2⁻³² kT) and summed
     per workgroup.
6. Reactions (`PHASE2.md` §2): `k_rxn_mark` (PROPOSE coins, proposer list),
   `k_rxn_prep` (per-proposer static record: picks, Λ, T, ΔE), then `k_react` once per
   colour class. In `k_react`, each cell sorts its proposals into §6.2 order and applies
   them sequentially against the live bond rows.
7. `k_reduce_partials` (large N only) and `k_finish_step`: two-level sum into the
   running ledger, add the reaction heat, then step += 1.

Determinism:

- No float atomics anywhere. The u32 atomics either bin atoms and list proposals (and a
  later sort erases their ordering), or add integers into counters and int64
  accumulators, whose final values do not depend on order (`PHASE2.md` §5).
- Every float sum has a fixed order. The ledger uses exact integer sums, so it does not
  depend on reduction order.
- Tests confirm bit-identical positions, forces, energies and ledger across these
  settings:
  - workgroup size (32, 64, 128 or 256)
  - steps per submit (1 to 600)
  - reorder schedule (never, or every 1, 7 or 200 steps)
  - subgroup vs barrier reductions
  - 1-D vs 2-D dispatch

The §8.3 identity holds exactly in fixed point:

- U_fix = Σ_i trunc(E_i·2³²), and R_i = fix(E_new) − fix(E_old) − fix(Q_i).
- So U_fix(t) − U_fix(0) = ΣQ + R to the last bit, and `ledger_error` is 0.
- An independent float64 recompute of U from the f32 positions (`U_cpu_f64`) agrees to
  about 2e-8 relative at N = 4×10³ to 10⁶.

Performance features:

- **Storage slots vs atom ids.** Every `reorder_every` steps (200), the per-atom arrays
  are permuted into cell order. The physics is keyed by atom id (Philox counter,
  neighbour order, bond rows of partner ids), so the permutation cannot change results.
  This gives 1.6× at N = 10⁶.
- **Subgroup ledger reduction**, if `Features::SUBGROUP` is available. Each int64 is
  split into four 16-bit limbs and summed with `subgroupAdd`, which is exact. This gives
  1.1×. A barrier-tree fallback is used otherwise.
- **Single-step resources.** Positions, forces and energies are ping-ponged with two
  bind groups.

## Excitation law (ADR-0022, spec v0.3-draft; PROPOSED)

Off by default. With it off, the engine is the v0.2.3 engine bit for bit: test
`excitation_nesting` compares against hashes recorded from the pre-port build
(`testdata/nesting_v023.json`, this device only, ADR-0014), and checks that the law on with
p_x = 0 gives the same state.

- **Switching it on.** An export made with the law on (`meta.json` `"law_excitation": true`,
  from `export_oracle_state.py --law-excitation`, `export_from_run.py` of a law-on oracle run,
  or `tools/make_x_fixture.py`) always runs with it. `ark-engine run|sample|bench
  --law-excitation` switches it on for any export that carries E*. config.json then records
  `spec_version` "v0.3-draft", `law_excitation`, and an `excitation` block (E*, G_x, p_x and
  its source).
- **Constants.** E*_t comes from the export's `"Estar"`. Every Track B export carries the
  oracle's own §3.6 CHEM group-4 draw, and the engine re-derives that draw (`philox::
  estar_track_b`) and refuses a mismatch. Track A gives E* in the designed chemistry. G_x comes
  from `physics` (default 8). p_x = k_att·Δt (so `--k-att` changes both channels), or an explicit
  `p_x` in `physics_overrides` (tests only, ≤ 0.2, refused with the law off).
- **State.** e is one u32 per *atom id* in binding 25 (`xs`), so the slot reorder never touches
  it. (Metal allows 29 buffers per stage; the reorder scratch for types and ids now shares one
  buffer to make room.) It is read from and written to `e.i8` (int8 [N]) in export and
  `final_state/` directories. E* sits in `tables[728..736]`.
- **Kernels.** After the §6.2 sweep, every step (and in frozen sweeps): `k_x_mark` (XPROPOSE
  coin), `k_x_prep` (XKIND coin, N_b, XPICK, Λ̂ = max over single catalysts with the participants
  excluded, T at x_b for a flip or at the b–j midpoint for a coupled move), then `k_xreact` once
  per colour class, in the reaction sweep's colouring and sequence. Within a cell, attempts run in
  (XORDER word 0, id) order. Philox purposes are 11 to 15 with counter (step, b, 0, 0), the same
  draws as oracle `excitation.py`.
- **Ledger.** U is U_total = U + Σ e·E*: `k_forces` adds fix(E*_t) for every excited atom.
  An accepted move books, exactly in fixed point, the change Σ fix(E_p') − fix(E_p) from
  `patch_pair` ± fix(E*_t_b), at the bath class of its T, plus its entropy term.
- **Observation (law 6).** Counters are always on: totals (attempts, flip and coupled proposals,
  invalid, rejected, flip up/down, coupled Form/Break), xflip[t][dir], and xform/xbreak[t_b][t_j]
  [bin(r)] in the oracle's layout. They go into `final_state/events.json` under "excitation".
  metrics.csv gains the oracle's columns: U_excited, n_excited_t<k>, flip_up_events,
  flip_down_events, xform_events and xbreak_events. With `--rxn-hist-width`, every rxn_hist.jsonl
  line also carries xcnt, xes and xdu [kind][vent][bin]:
  - kinds: flip up, flip down, coupled Form, coupled Break;
  - binned by distance to the nearest vent, of x_b for a flip and of the b–j midpoint for a
    coupled move;
  - xes is Σ Δ(Σ e·E*); xdu is the booked ΔU_total.
  - xpair [ck][K·K][bin] (exp-012b): coupled Form (ck 0) and coupled Break (ck 1) counts by the
    bonded pair's types (b, j), pair index lo·K + hi, summed over vents. Integer atomics in the
    same buffer; Σ xpair equals the xform / xbreak counters exactly.
  - With `--profile-every`, the radial profile also carries exc [vent][type][bin]: excited atoms,
    summed over the same samples as `atoms` (a host readback of e at each profile step).
- **Cost.** At N = 10⁴ (one vent) the engine runs 3750 steps/s with the law off and 2610 with it
  on. About 80 µs of the extra 117 µs per step is fixed cost from the six extra dispatches.
- **Tests.** In `tests/gpu_validation.rs`, fixtures from `tools/make_x_fixture.py`:
  - `excitation_nesting`;
  - `excitation_export_contract`;
  - `excitation_dead_universe`: Boltzmann excited fractions, no net flux, U_total ledger ≤ 1e-6
    against a float64 recompute;
  - `excitation_flip_decay_rate`: k_att·½·e^{−G_x}, with λ = 0 and with λ = 3;
  - `excitation_matches_oracle`: 12 seeds against `testdata/x_cmp/xref.json`;
  - `excitation_hist_observation_only`: also covers determinism across launch settings, exact
    heat in the histogram, and the e round trip. It also checks xpair against the §6.7 counters
    (totals and per type pair), profile exc against e, and that the profile readbacks leave the
    trajectory bit-identical.

## Kinetic-lock law (ADR-0023, spec v0.4-draft; PROPOSED)

Off by default. With it off, and with it on at G1 = 0 and arm A, the engine is the v0.3 engine bit for
bit: test `kinetic_lock_nesting` compares both against hashes recorded from the pre-port build
(`testdata/nesting_v03.json`, git 62d9d04, this device only, ADR-0014), with the excitation law off
(n4000v) and on (x_cmp, x_dead).

- **Switching it on.** An export made with the law on (`meta.json` `"law_kinetic_lock": true` and
  `"kinetic_lock_arm"`, from `export_oracle_state.py --law-kinetic-lock [--kinetic-lock-arm F]`,
  `export_from_run.py` of a lock-on oracle run, or `tools/make_lock_fixture.py`) always runs with it.
  `ark-engine run|sample|bench --law-kinetic-lock [--kinetic-lock-arm A|F]` switches it on for any
  export that carries χ or ΔG; `--kinetic-lock-arm` also overrides the arm of a lock-on export. As in
  the oracle, arm F and a `G1` override are refused with the law off. config.json then records
  `spec_version` "v0.4-draft" (with or without the excitation law), `law_kinetic_lock`, a
  `kinetic_lock` block (G1, arm, χ, ΔG, dG_source, kappa0_cap, law_excitation, engine_support) and the
  candidate-law line; the final state carries the flags, the arm, χ and ΔG.
- **Constants.** ΔG[K][K] is the export's `"dG"`: the oracle Simulation's own table, written for every
  export that can carry it (Track B: the §3.7 formula on the CHEM group-5 χ draw at the export's G1;
  Track A: the designed angles or table). The engine re-derives the Track B χ (`philox::chi_track_b`)
  and refuses a mismatch, refuses a Track B table that is not G1·max(0, cos(χa + χb))^8 (≤ 1e-12), and
  refuses any table that is not K×K, finite, ≥ 0 and exactly symmetric. Without a table (old exports
  forced on) it computes ΔG from χ with the platform libm (bit-identical to numpy on the fixtures, test
  `kinetic_lock_export_contract`). G1 (default 9) and κ0 (default 3) come from physics /
  physics_overrides. ΔG sits in `tables[736..800]` as f32 (zeros with the law off); arm F and κ0 are
  the former uniform padding words `lock_armf`, `kappa0` (0 with the law off or arm A, so the uniform
  bytes are unchanged).
- **Kernels.** `pair_barrier` (Form/Break, in `k_rxn_prep`) = max(0, G0 + ΔG[ti][tj] − Λ_eff);
  `swap_barrier` (in `k_react`, both the recorded and the recomputed Λ path) = max(0, G0s +
  max(ΔG[ta][tb], ΔG[tb][tc]) − ½(Λab_eff + Λbc_eff)); arm F caps each Λ term at κ0. The operation order
  is the oracle's. Metal compiles with fast math by default (wgpu does not turn it off); nesting still
  holds bit for bit because G0 + (0 − Λ) = G0 − Λ exactly and ½(Λab + Λbc) is an exact halving, so
  neither reassociation nor a fused multiply-add can change the G1 = 0 values (and the hash test
  confirms it). The §6.7 coupled barrier (G_x − Λ̂) is unchanged.
- **Cost.** None measurable per step. At N = 10⁴ (chemistry 1, one vent, `ark-engine bench`, wg 128,
  3000 timed steps, 3 repeats, spread ≤ 0.3%) the engine runs 3555 steps/s with the law off and 3550
  with it on at G1 = 0 (the same trajectory, so the same work); with the excitation law, 2499 vs 2501.
  At G1 = 9 it runs faster: 3768 (arm A) and 3820 (arm F) steps/s, or 2610 and 2637 with excitation,
  because locked pairs accept 3.4× (arm A) to 6.4× (arm F) fewer reactions in this chemistry.
- **Tests.** In `tests/gpu_validation.rs`, fixtures from `tools/make_lock_fixture.py`:
  - `kinetic_lock_nesting`: (a) law on, G1 = 0, arm A and (b) law off, both equal to the pre-port
    hashes, excitation off and on; and G1 = 9 does change the state (power);
  - `kinetic_lock_barrier_values`: the kernels' barrier functions at the §9 numbers (Form/Break 13, 10,
    5 vs 10; Swap 12, 9, 4 vs 9 for arms A vs F), the per-term cap, Swap reversal symmetry bit for bit,
    and at ΔG = 0, arm A the v0.3 expressions bit for bit;
  - `kinetic_lock_hazards` (oracle M8): locked Break, Form and Swap hazards from exact exposures, bare and
    with a catalyst crowd (Λ = 5 > κ0), arms A and F, plus an unlocked Swap twin;
  - `kinetic_lock_matches_oracle`: 12 seeds × 3000 steps against `testdata/k_cmp/kref.json` (Track B
    chemistry 6, arm A) and `testdata/k_cmp_crowd/kref.json` (Track A crowd, arms A and F), excitation on;
    with power checks from the oracle reference (G1 = 3 vs the G1 = 0 twin, arm A vs F);
  - `kinetic_lock_determinism`: arm F, excitation on, bit-identical across launch settings;
  - `kinetic_lock_export_contract` (CPU): χ / ΔG contract, refusals, round trip.

## Light law (ADR-0024; accepted together with arm F, spec v0.6)

Off by default; needs the excitation law. With it off the engine is the v0.4 engine bit for bit: test
`light_nesting` compares against hashes recorded from the pre-port build (`testdata/nesting_v04.json`,
git 8164075, kinetic lock on, this device only, ADR-0014), with the excitation law off (n4000v) and on
(x_cmp, x_dead).

- **Switching it on.** An export made with the law on (`meta.json` `"law_light": true`, from
  `export_oracle_state.py --law-excitation --law-light` or `export_from_run.py` of a light-on oracle run)
  always runs with it; `ark-engine run|sample|bench --law-light` switches it on for any export whose
  excitation law is on. As in the oracle, light without the excitation law and a `T_L` override with
  light off are refused. config.json records `spec_version` "v0.6" (lock with arm F) or "v0.5-draft" (any other light-on run), `law_light` and a `light`
  block (T_L, ledger_slot); the final state carries the flag.
- **Kernel.** Only `k_x_prep` changes: a Flip records T = T_L and the light ledger slot instead of
  T(x_b) and its bath class. T_L (physics / physics_overrides, default 3) and the slot are the former
  uniform padding words `t_light`, `light_slot` (0 with light off, so the uniform bytes are unchanged).
- **Ledger.** The light line Q_L is the slot after the bath classes (ledger slot = number of bath
  classes, as the oracle's `Simulation.light_slot`; at most 3 bath classes with light on). U_booked sums
  every class slot, so §8.3 includes Q_L; Σ_env gets fix(−ΔE/T_L) per Flip. metrics.csv and
  progress.json add `Q_light` and `entropy_prod_light` (= −Q_light/T_L); `Q_hot` stays the vent
  classes only; ledger.csv adds a `Q_light` column. The int64 guard in `read_ledger`
  (`sim::ledger_overflow`) covers the light slot (R7).
- **Cost.** About 2% per step. At N = 10⁴ (chemistry 1, one vent T = 3, excitation and kinetic lock on,
  `ark-engine bench`, wg 128, 3000 timed steps, 3 repeats, spread ≤ 0.3%) the engine runs 2223 steps/s with
  light off and 2184 with T_L = 3: the kernel is the same, but far more Flips are accepted.
- **Tests.** `light_nesting` (light off = pre-port v0.4 hashes; light at T_L = T everywhere gives the
  light-off trajectory with the Flip heat moved exactly to the light slot; T_L = 3 changes the state; flag
  refusals); `light_matches_oracle` (12 seeds × 3000 steps on x_cmp against `testdata/x_cmp/lref.json`
  from `tools/make_x_fixture.py --only x_cmp_light`, including Q_L); `light_ledger_closes_and_no_overflow`
  (exact fixed-point §8.3 with re-bases; the light slot equals Σ_t (up_t − down_t)·fix(E*_t) exactly;
  the R7 overflow bound and guard).

## Validation (essential checks; numbers from 2026-12-19, M2 Pro)

| # | Check | Result |
|---|---|---|
| 1 | Philox words vs oracle and Random123 (both fixtures, 272 counters × 4 words, plus 4000 random counters vs the CPU) | 0 mismatches; u24 bit-exact |
| 1b | GPU normals vs oracle float64 normals | max \|Δz\| 1.4e-6 (f32 Box–Muller) |
| 1c | GPU fixed-point conversion vs CPU (3000 values plus edge cases) | bit-identical |
| 2 | Forces at the same state vs oracle f64, N = 4000 with 1494 bonds | rel RMS 1.27e-6, worst atom 4.9e-5 (relative to max(\|F\|, median \|F\|)) |
| 2 | Same with 2648 bonds and 2 vents | rel RMS 1.22e-6, worst 2.8e-5 |
| 2 | Total U | rel err 1.4e-8 and 1.9e-8 |
| 2b | Trajectory from the same state and Philox counters, rms \|Δx\| after 1 / 10 / 100 steps | 2.9e-6 / 8.7e-6 / 2.6e-5 |
| 2b | Ledger after 100 steps (vent fixture), oracle vs GPU | Q per class: (11.282, −37.408, −10.002) vs (11.278, −37.408, −10.002); R 2.532 vs 2.533 |
| 3 | Statistics, N = 4000, 2×10⁴ steps, p_att = 0, 8 seeds × 2 codes | see below |
| 4 | Determinism | bit-identical (see Design) |
| — | Regression: optimised engine vs first version, 20k-step run | bit-identical |
| 5 | Reactions, frozen positions: bond-state distribution vs exact Boltzmann enumeration (36 tiled oracle clusters straddling colour boundaries; p_att = 0.2, 3×10⁴ samples one every 5 sweeps; 4 and 9 colour classes; T = 1 and 2.5) | pooled TVD 0.0040–0.0046; worst cluster 0.052 |
| 5b | Same with the oracle's own single-cluster geometry (one cell, sequential), p_att = 0.2, 1.2×10⁵ samples one every 5 sweeps | TVD 0.0190 (the oracle test allows 0.02); the oracle itself gives 0.0190 at this seed (run seeds 1–3: engine 0.0190 / 0.0113 / 0.0166, oracle 0.0190 / 0.0113 / 0.0166) |
| 6 | Set A vs oracle: bonded fraction and P(bonded \| r) | 0.3351 ± 0.0004 vs 0.3362 ± 0.0008 (z −1.3), and vs exp-001 0.3347 ± 0.0002 (z +0.9); P(bonded \| r) χ²/dof 0.78 over 9 bins |
| 6b | Set B (chem 1) vs oracle: bonds per type pair, molecule sizes | bonds per pair χ²/dof 1.35 (16 dof, max \|z\| 2.6); size classes χ²/dof 1.13 (max \|z\| 1.7); bonded fraction z −0.3, U z −0.8 (PHASE2.md §4) |
| 9 | k_att / p_att resolution (v0.2.3) | `attempt_probability_v023` |
| 7 | Ledger with reactions: U_fix = U0 + ΣQ + R exactly, U vs f64 recompute, Δbonds = form − break; reaction bookkeeping invariants | exact; < 1e-5 relative |
| 8 | Molecule observables (components, WL hash) vs oracle observe.summary | identical |

Statistics (validation 3) were produced by `tools/compare_stats.py`. Setup:

- Both codes start from the same GPU-pre-equilibrated state: chemistry seed 1,
  1494 frozen bonds, step 203 000.
- Each code ran 2×10⁴ steps for each of run seeds 1 to 8. The first 2000 steps of each
  run were discarded.
- Errors are standard errors over the replicas.

| Observable | Oracle | GPU | z |
|---|---|---|---|
| mean U per atom | −1.69407 ± 0.00220 | −1.69421 ± 0.00258 | −0.04 |
| Q per atom per step | −4.15e-6 ± 0.78e-6 | −4.36e-6 ± 0.49e-6 | −0.23 |
| R (integrator line) per atom per step | 3.65e-6 ± 0.50e-6 | 4.13e-6 ± 0.36e-6 | +0.79 |

g(r) on [0, 4), bins of 0.05 (68 bins with g > 0.05):

- χ²/dof = 0.92, and 4.4% of bins have |z| > 2.
- The first peak is at 0.975 in both codes, with height 2.2648 (oracle) vs 2.2652 (GPU).
- The largest absolute difference in any bin is 0.017.

The same-seed pair alone (block errors) gives U z = −0.41 and g(r) χ²/dof = 1.36.

Reproduce:

```sh
ark-engine run --state S --steps 20000 --n-obs 100 --snapshot-every 500 --run-seed K --run-id stats-sK
oracle/.venv/bin/python engine/tools/compare_stats.py --state S --gpu-runs .../stats-s1 ... --seeds 1 ... --out stats.json
```

## Benchmark (M2 Pro 19-core GPU, Metal, density 0.4)

Measured with `ark-engine bench` on GPU-equilibrated states, after 200 warm-up steps,
with no host readback during the timed steps. There are 1000 timed steps (300 at N = 10⁶).
- N = 10⁴ starts with 3707 oracle bonds. The 10⁵ and 10⁶ states start unbonded and
  form bonds during the run.
- "Full" means motion plus the reaction sweep at p_att = 0.1 (about N/10 proposals per
  step, 4 colour classes). "Motion" is `--no-reactions`.

| N | L | full, wg 64 | full, wg 128 | full, wg 256 | full ms/step | motion (wg 128) | motion ms/step |
|---|---|---|---|---|---|---|---|
| 10⁴ | 158.1 | 3 500 | **3 621** | 3 425 | 0.28 | 12 376 | 0.081 |
| 10⁵ | 500.0 | 1 439 | **1 553** | 1 501 | 0.64 | 3 030 | 0.33 |
| 10⁶ | 1581.1 | 202 | **217** | 209 | 4.6 | 369 | 2.7 |

(steps/s unless stated.)

- The default `wg = 128` is best for both full and motion steps.
- Oracle reference (sequential CPU, numba, with reactions):
  - N = 10⁴: 610 steps/s on 12 threads. The GPU's full step is about 6× faster.
  - N = 4000 (exp-001 set B): about 500 steps/s on 12 threads and 530 steps/s on 1
    thread. The GPU does about 3.9k steps/s.
  - N = 2000 (set A): 1 200 steps/s on 12 threads. The GPU does 5.9k steps/s.

Per-kernel time with reactions (`ark-engine profile`, wg 128):

| Kernel | N = 10⁴ (292 µs/step) | N = 10⁶ (4.4 ms/step) |
|---|---|---|
| forces + ledger | 36 µs | 1.88 ms |
| reaction mark (PROPOSE coins, proposer list) | 10 µs | 0.22 ms |
| reaction prep (N_b, picks, Λ, T, ΔE per proposer) | 84 µs | 0.81 ms |
| reaction sweep (4 colour dispatches) | 110 µs | 0.77 ms |
| move, sort, scans, scatter, reduce, finish | about 60 µs | about 0.7 ms |

- At N ≤ 10⁴ the reaction kernels are latency-bound.
  - Prep runs one thread per proposer, which walks three 3×3 stencils with dependent
    loads.
  - Each colour dispatch is as long as the longest cell's sequential chain.
  - Splitting prep across a subgroup per proposer, and merging the 4 colour dispatches
    into one with workgroup barriers, are the obvious next steps.
- At 10⁶ the reactions add about 1.8 ms to a 2.7 ms motion step.
- Memory use is about 140 B per atom for motion, plus about 30 B per atom for
  reactions: proposer records (20 words × about 0.1·N) and reaction-cell lists. So 10⁷
  atoms need about 1.7 GB.
- Above 65535·wg atoms, dispatches are split 2-D; this path is tested.

## Benchmark (RTX 5070, Vulkan, Windows, 2026-12-25)

Same command. States equilibrated on the GPU: 30,000 steps (8000 at 10⁶). Workgroup 128, steps/s:

| N | before the later laws | all v0.6 laws | against the M2 Pro (first column) |
|---|---|---|---|
| 10⁴ | 6 956 | 4 883 | 1.9× |
| 10⁵ | 4 661 | 3 528 | 3.0× |
| 10⁶ | 1 065 | 834 | 4.9× |

- Workgroup 128 is best or level with the best. Steps per submit (25–500) and the reorder interval (50–1000) change
  speed by at most 3%, so the defaults stay.
- **Run two 10⁴ worlds at a time.** Total steps/s with all laws: one 4 872, two 8 690, four 6 592, eight 4 986.
- 10⁶ atoms run without losing the device at 250 steps per submit.
- Evidence: `docs/research/2026-12-25-pc-port.md`.

## Known limitations and caveats

- **Metal fast math.** wgpu-hal compiles MSL with Metal's default fast-math (FMA
  contraction, approximate log/sin/cos), and wgpu exposes no switch for it.
  - Runs are bit-reproducible on the same device and driver.
  - They are *not* bit-identical across devices: the RTX 5070 under Vulkan gives
    different bits.
  - A future bit-exact "oracle f32 mode" (§10.4, M4) cannot reproduce the GPU's
    instruction-level rounding unless the engine gets precise-math compilation. See the
    spec notes below.
- **Box–Muller in f32** with u24 uniforms truncates normals at |z| ≤ 5.77, and in the
  tails (u1 → 1) it differs from the oracle's u53 normals by more than 1e-6. That is
  why one atom moved 1.4e-4 differently after a single step in the vent fixture. The
  effect on statistics is negligible: the probability of |z| > 5.77 is 8e-9 per draw.
- **f32 positions.** At L = 1581 (N = 10⁶) the position quantum is 1.2e-4 σ. That is
  harmless for dynamics: the rounding noise per step is 10⁻⁶ of the thermal variance.
  The realised Δx is used for Q, so the ledger stays exact.
- **int64 ledger horizon.** Handled by re-basing (§10.6): every 10⁴ steps the host moves
  the GPU's int64 accumulators into i128 totals and zeroes them. A read fails loudly if
  any slot ever reaches 2⁶².
- At most 8 types (§3.5), 4096 vents and 4 bath classes (cold plus 3 vent temperatures).
  Above 16 vents each atom looks up the vents near it in a grid instead of looping over all of them
  (ADR-0030); the bits are the same (test `vent_grid_matches_loop`). The event histogram
  (`--rxn-hist-width`) stays limited to 16 vents.
