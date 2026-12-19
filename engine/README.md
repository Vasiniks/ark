# ARK engine (Rust + wgpu), phase 1: motion only

GPU implementation of spec v0.2.2 §4 (energy and forces), §5 (Leimkuhler–Matthews
motion), §7 (temperature landscape) and §8.1 (Sekimoto heat, integrator line, entropy),
with the §10 determinism rules. In phase 1 there are no reactions: bonds are static input
(p_att = 0). The Python oracle in `oracle/` is the reference for every kernel.

Status (2026-12-19): validated against the oracle. Philox is bit-exact, forces agree to
1e-6, short trajectories track the oracle, and no-reaction statistics agree within their
errors. Runs are bit-identical when repeated. Throughput is about 12k steps/s at N = 10⁴
and about 330 steps/s at N = 10⁶ on the M2 Pro.

## Build, test, run

```sh
cd engine
cargo build --release -j 4
cargo test --release -- --test-threads=2       # needs a GPU adapter (see note)
./target/release/ark-engine info                # adapter, limits, tuning
./target/release/ark-engine validate --state testdata/n4000
./target/release/ark-engine run --state testdata/n4000 --steps 20000 --n-obs 100
./target/release/ark-engine bench --state DIR [--state DIR ...] --steps 1000 --wg 64,128,256
./target/release/ark-engine profile --state DIR --wg 128     # µs per kernel (diagnostic)
```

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

- `--pre-steps` runs the full oracle (with reactions) to get a bonded state. Those bonds
  are then frozen.
- A run's `final_state/` is again an export directory. It can be resumed with
  `ark-engine run --state`, or loaded into the oracle with
  `tools/ark_export.py::sim_from_export`.

### Run directory contract

`ark-engine run` writes `runs/<id>/` (default root `<repo>/runs`, or `--out`) with the
same files as `oracle/ark_oracle/run.py`:

- `config.json`, `progress.json` (rewritten atomically about every 2 s), `metrics.csv`
  and `ledger.csv`.
- `final_state/`.
- `snapshots/pos_<step>.f32` with `--snapshot-every`.

metrics.csv has the oracle's columns, in the oracle's order:

| Column | Phase 1 value |
|---|---|
| step, time | absolute; the step counter continues from the export |
| U, U_booked, Q_cold, Q_hot, Q_<class> (only when there are more than 2 classes), R_integrator, ledger_error, entropy_prod | from the ledger |
| n_bonds, n_molecules, n_distinct, largest_molecule | static (bonds are frozen), taken from the export |
| max_local_density | measured on the CPU at every row |
| form_events, break_events, swap_events | 0 |
| steps_per_sec | measured |
| U_cpu_f64 (extra, with `--cpu-check`) | float64 recompute on the CPU |

`--run-seed S` overrides the export's run seed and re-derives the MOVE key.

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
6. `k_reduce_partials` (large N only) and `k_finish_step`: two-level sum into the
   running ledger, then step += 1.

Determinism:

- No float atomics anywhere. The u32 atomics only bin atoms, and `k_sort` erases their
  ordering.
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

## Benchmark (M2 Pro 19-core GPU, Metal, density 0.4, motion only)

Measured with `ark-engine bench`, 1000 timed steps after 200 warm-up steps, on
GPU-equilibrated states.

- N = 10⁴ has 3707 frozen bonds from the oracle. The 10⁵ and 10⁶ states have none;
  bonded forces are a small part of the cost.
- The host reads nothing back during the timed steps.

| N | L | wg 64 | wg 128 | wg 256 | atom-steps/s (best) | ms/step |
|---|---|---|---|---|---|---|
| 10⁴ | 158.1 | 10 669 | **11 871** | 10 968 | 1.2e8 | 0.084 |
| 10⁵ | 500.0 | 2 543 | **2 949** | 2 869 | 2.9e8 | 0.34 |
| 10⁶ | 1581.1 | 290 | 328 | **331** | 3.3e8 | 3.0 |

- Default `wg = 128` on Metal; wg 256 is within noise of it at N = 10⁶.
- At N = 4000 the engine does 13.9k steps/s, and 10k steps/s with a metrics row every
  100 steps.
- Oracle reference: 610 steps/s at N = 10⁴ on 12 CPU threads, **with reactions**. So
  the GPU is about 19× faster at N = 10⁴, but this is not like-for-like: the GPU does no
  reaction sweep yet, and the oracle's reaction sweep is part of its cost.

Per-kernel time at N = 10⁶, wg 128 (`ark-engine profile`), out of 2.74 ms/step:

| Kernel | Time |
|---|---|
| forces + ledger | 1.88 ms |
| move (2 Philox calls per atom) | 0.41 ms |
| sort | 0.22 ms |
| scans | 0.13 ms |
| scatter | 0.06 ms |
| reduce + finish | 0.06 ms |

- At N = 10⁴ the step is bound by dispatch latency: about 10 dispatches of about 5–8 µs
  each. Fusing the scans and the reduce/finish kernels for small N is the next easy win.
- Memory use is about 140 B per atom, so 10⁷ atoms need about 1.4 GB. Above
  65535·wg atoms, dispatches are split 2-D; this path is tested.

## Known limitations and caveats

- **Metal fast math.** wgpu-hal compiles MSL with Metal's default fast-math (FMA
  contraction, approximate log/sin/cos), and wgpu exposes no switch for it.
  - Runs are bit-reproducible on the same device and driver.
  - They are *not* bit-identical across devices: the RTX 5070 under Vulkan will give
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
- **int64 ledger horizon.**
  - Q and R accumulate about 4e-6 kT per atom per step: about 4 kT per step at
    N = 10⁶, or about 1.9e10 quanta per step.
  - So the int64 accumulators overflow after about 5×10⁸ steps at N = 10⁶, and about
    5×10⁷ steps at N = 10⁷.
  - Long runs need periodic re-basing (read back, then zero) or a wider accumulator.
    This is not done yet.
- Tuning for the RTX 5070 / Vulkan is an untested placeholder in `gpu.rs`.
- At most 8 types (§3.5), 16 vents and 4 bath classes (cold plus 3 vent temperatures).
