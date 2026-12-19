# Engine phase 2: reactions on the GPU

Status (2026-12-19): implemented and validated against spec v0.2.3. The only v0.2.3
change is p_att = k_att·Δt with k_att = 100/τ by default (ADR-0015), which is 0.1 at
Δt = 0.001, so every result below is unchanged.
- p_att ≤ 0.2 is enforced.
- An explicit p_att (a test override) must obey the same bound, as in the oracle:
  `Meta::attempt`, and the test `attempt_probability_v023`. The detailed-balance
  fixtures were regenerated at p_att = 0.2 (formerly 1) on 2026-12-19 (§3). This file records the design as built,
the detailed-balance argument for the coloured sweep (validation (c)), and the results.
The pre-implementation design notes are kept in §6 for reference.

The §6 reaction sweep (Form / Break / Swap, catalysis Λ, transition-state acceptance) runs
on the GPU after every motion step, using spatial colouring (§10.3). The oracle's exact
sweep contract (`oracle/ark_oracle/reactions.py`, module docstring) is followed for every
draw, list, pick, null rule, barrier, temperature point and event bin. The only
difference is the visit order, which §10.3 allows: §6.2 order within each reaction cell,
cells of one colour class in parallel, colour classes in a fixed sequence.

## 1. What a reaction touches (its footprint)

A proposal by atom b reads and writes these:

| Item | Reads | Writes |
|---|---|---|
| Bond rows and degrees | the participants: {b, j} for a pair move, {a, b, c} for Swap | the participants' rows |
| Positions and types | atoms within r_react of b; catalysts within r_cat of a midpoint | none (static during a sweep, §6) |
| F_i, E_i | the participants' | the participants' |
| Ledger and event counters | none | integer adds only, so order does not matter |

All participants lie within r_react of b (pair move: r_bj < r_react; Swap: r_ab < r_react
and r_bc < r_react). Λ and T(x) read only static data. So two proposals can interact only
if their proposers are less than 2·r_react apart, which is the §10.3 bound.

## 2. The sweep as implemented

**Reaction grid** (`sim.rs::reaction_grid`):
- Side ≥ 2·r_react + 0.01. The 0.01 margin covers f32 rounding of the cell assignment
  (the position ulp is 1.2e-4 at L = 1581).
- Default: the largest even number of cells per axis, with 4 colour classes,
  colour = (cx mod 2) + 2·(cy mod 2). For L = 100 that is 32 cells of side 3.125.
- `--colours 3`: 3 colours per axis (9 classes). The count is chosen not ≡ 1 mod 3, so
  equal colours are never adjacent across the periodic boundary. This is the spec's
  option for odd counts.
- Fewer than 2 cells: one cell, one colour, which is the fully sequential sweep.
- Cells of one colour are separated by at least one full cell (≥ 2·r_react), so their
  footprints are disjoint (§1).

**Kernels per step** (after `k_forces`, before `k_finish_step`, all in the same compute
pass):

1. `k_rxn_mark` runs one thread per atom (in cell-sorted order).
   - It flips the PROPOSE coin. u53 < p_att is compared as an exact 53-bit integer
     threshold, so the coin is bit-identical to the oracle's.
   - It appends proposers to a global list, with one global atomic per workgroup.
2. `k_rxn_prep` runs one thread per proposer and computes everything that depends only on
   static data. It writes a record of 20 words:
   - ORDER key; the KIND, PICK1, PICK2 and ACCEPT words; |N_b|;
   - the picked partner (j, or c for Swap) by rank in the ascending-id N_b;
   - r and form_delta(r);
   - for pair moves: G‡ = max(0, G0 − Λ(b, j)) and T and class at the canonical
     midpoint;
   - for Swap: a_pre = D_b[pick] as the row is now, Λ(b, c; excl a_pre),
     Λ(a_pre, b; excl c), and T and class at the centroid.

   It then appends the record index to the proposer's reaction cell list.
3. `k_react`, one dispatch per colour class in the fixed sequence 0, 1, … (one thread per
   cell of that class):
   - Sorts the cell's records by (ORDER word 0, id), which is §6.2 order. This sort also
     erases the order of the atomic list appends.
   - Applies them sequentially with the bond state as it is at that moment: bonded?
     valence? D_b and a = D_b[(w·|D_b|)>>32]; c ≠ a; c not bonded to b; c below valence;
     r_ab < r_react.
   - If b's row changed earlier in the sweep, so that a ≠ a_pre, Λ and T are recomputed
     with the same pure functions. They are functions of static data only, so the value
     is the same either way.
   - Acceptance: u53(ACCEPT) < exp(−(max(0, ΔE) + G‡)/T). P is computed in f32 and
     compared exactly as the integer threshold ceil(P·2⁵³).
4. `k_finish_step` folds the reaction heat into the ledger and advances the step.

**Accepted moves:**
- Update the bond rows: partner ids kept ascending, and the partner-slot rows `bslot` in
  the same positions. This is the oracle's `add_bond_row` / `remove_bond_row`.
- Patch F and E of the changed pairs, as in the oracle's `patch_pair`.
- Book the heat as the exact fixed-point change of the stored energies,
  ΔQ = Σ_p fix(E_p′) − fix(E_p), at the class of T at the reaction point. Book
  ΔS = −ΔE/T.
  - U is Σ fix(E_i), so §8.3 stays exact to the last bit.
  - The next motion step's integrator line uses the patched E.
- Count events in the oracle's layout:
  - form/break [t_a ≤ t_b][bin(r)];
  - swap [t_a][t_b][t_c][bin(r_ab)][bin(r_bc)], with bin = min(⌊r/0.1⌋, nb − 1);
  - the 8 totals (attempts, form, break, swap, pair/swap proposals, invalid, rejected).

**Determinism (§10.5, ADR-0014).**
- All draws are keyed by atom id with counter (step, id, 0, 0). The grid is keyed by
  positions, and the in-cell order by (ORDER key, id).
- Nothing depends on storage slots, workgroup size or scheduling.
- The atomics in the sweep are integer adds:
  - list appends, whose order is erased by the sort;
  - counters and int64 accumulators, whose final value is independent of the order of the
    adds.
  The last kind is the same class as §10.5's cell counts, but the spec text names only
  sorts. See §5, ambiguity 1.

**Ledger re-basing (spec §10.6).** The GPU keeps int64 accumulators.
- Every `rebase_every` steps (default 10⁴), and on demand, the host moves the cumulative
  slots (Q per class, R, S, BAD) into i128 host totals and zeroes them on the GPU.
- `read_ledger` returns base + GPU, and fails if any GPU slot has reached 2⁶².
- The 10⁴-step interval is a deliberate safety margin. At N = 10⁶, Q grows by about
  2⁴⁵ quanta per step even in strongly driven runs, so 2⁶² would take about 10⁵ steps.

**Frozen-position sweeps** (`advance_frozen`, `frozen_bond_samples`) are reaction sweeps
without motion, the oracle's `advance(n, do_move=False)`, for the detailed-balance tests.

## 3. Why the coloured sweep keeps the Boltzmann distribution (validation (c))

Fix the positions and a uniform T. Let π(S) ∝ exp(−E(S)/T) over bond states S. For one
proposer b in one sweep, let K_b be the Markov kernel on S of b's proposal: the coins
PROPOSE and KIND, the picks, the null rule, and Metropolis-type acceptance with the
transition-state barrier.

1. **Each K_b is reversible with respect to π.**
   - The coins do not depend on S.
   - A Form or Break of the pair b–j is proposed with probability 1/|N_b|. N_b is fixed
     because positions are frozen, and contains bonded atoms too.
   - A Swap a–b + c → a + b–c is proposed with probability 1/(|D_b|·|N_b|). Its reverse,
     c–b + a → c + b–a, is proposed by the same b with probability 1/(|D_b′|·|N_b|).
     Swap preserves the degree of b, so |D_b′| = |D_b|. Also a ∈ N_b, because a valid
     Swap requires r_ab < r_react.
   - Invalid picks are rejections (self-loops), which do not affect reversibility.
   - P_acc(S→S′)/P_acc(S′→S) = exp(−ΔE/T), because G‡ is identical for both directions:
     - Λ is a function of the canonical midpoint (lowest id first) and of static data;
     - for Swap, both directions sum Λ(a, b; excl c) and Λ(b, c; excl a);
     - T is taken at the same canonical point (midpoint, or centroid x_b + (Δ_ba + Δ_bc)/3).
   - In the engine these quantities are bit-identical in both directions: the same f32
     operations on the same static coordinates, and minimg(−d) = −minimg(d).
   - ΔE is exactly antisymmetric: ±form_delta(r) for pair moves, and (−x + y) vs
     (−y + x) for Swap.
2. **Composition.** A sweep is the composition K = K_{b_m} ∘ … ∘ K_{b_1} over the
   proposers in visit order. Each factor preserves π, so K preserves π, whatever the order.
   - The order may not depend on S. Here it is a function of positions (reaction cells,
     colour classes) and of the ORDER draws, never of the bond state.
   - The ORDER, PROPOSE, KIND, PICK and ACCEPT streams are independent Philox purposes.
     So conditional on the order, the factors are the K_b above, and the mixture over
     orders also preserves π.
3. **Parallel cells.** Within one colour class, the cells' kernels act on disjoint atom
   sets and read only static data outside them (§1). So they commute, and their parallel
   execution equals any sequential order of them: still a composition as in 2.

Hence equilibrium bond statistics, molecule distributions, U and g(r) are identical in
distribution between the coloured engine and the sequential oracle. This argument covers
stationarity; ergodicity is the same as the oracle's. Only kinetics can differ, and only
when two proposals in one sweep have overlapping footprints. Then the colour sequence,
rather than the ORDER key, decides which goes first. That is an O(p_att²·z) effect per
atom per sweep.

f32 caveat: P_acc is computed in f32, so the forward/reverse ratio equals exp(−ΔE/T) to
about 1e-7 relative. That bias in π is far below statistical resolution.

**Test (validation (a), `tests/gpu_validation.rs::detailed_balance_*`).**
- The oracle's detailed-balance system: 5 frozen atoms; designed chemistry with
  valence (2, 1); non-trivial ε, B and λ; p_att = 0.2 (the §6.2 maximum), G0 = 1.5,
  G0s = 1.
- It is tiled 6 × 6 times (spacing 4, L = 24, `tools/make_db_fixture.py`). The clusters
  are independent: gaps ≥ 2.85 > r_c and r_cat.
- With reaction cells of side 4, every cluster straddles a cell corner, so its atoms are
  in four different colour classes. Cross-colour proposals, Swaps and catalysis are all
  exercised.
- Exact Boltzmann weights over the 95 valence-respecting bond sets per cluster are
  enumerated by the oracle's u_b / u_nb in float64 (`boltzmann.json`).
- As in the oracle test, one sample every 5 sweeps (5 × 0.2 = one proposal per atom per
  sample, as at the former p_att = 1), so the statistical power per sample is unchanged.
- 30 000 samples (1.5 × 10⁵ sweeps) after 2500 burn-in sweeps; pooled over the 36
  clusters (1.08 × 10⁶ samples):

| Case | Pooled TVD | Worst cluster TVD (3×10⁴ samples) | Largest 6 states, \|z\| (naive SE) |
|---|---|---|---|
| T = 1, 4 colours | 0.0040 | 0.052 | ≤ 1.9 |
| T = 1, 9 colours (`--colours 3`) | 0.0042 | 0.048 | ≤ 2.1 |
| T = 2.5 (one large vent) | 0.0046 | 0.035 | ≤ 2.3 |
| Oracle's own geometry (1 cluster, L = 12, single cell), 1.2×10⁵ samples | 0.0190 (the oracle's test threshold is 0.02) | — | ≤ 4.7 (the oracle allows 15) |

At p_att = 1 (before 2026-12-19, every sweep sampled) the same cases gave pooled TVD
0.0037 / 0.0040 / 0.0046, worst cluster 0.039 / 0.039 / 0.030, and 0.0135 for the single
cluster. The single-cluster value is close to the oracle's threshold, but it is the
oracle's own: the whole cluster lies in one reaction cell, so the engine applies its
proposals sequentially in §6.2 order like the oracle, with the same Philox streams, and
the oracle's test sampler (scratch rerun of `test_bond_states_boltzmann`, T = 1) gives
the identical TVD for
run seeds 1, 2, 3 (0.0190, 0.0113, 0.0166 in both codes). Over run seeds 1–7 the engine
gives 0.0190, 0.0113, 0.0166, 0.0153, 0.0182, 0.0114, 0.0164 (mean 0.015; 0.0077 would be
expected from 1.2×10⁵ independent samples, so successive samples are correlated).

Every visited state is valence-respecting, no bond ever links two clusters, and Swaps
are accepted (about 2.8×10⁵ per test). The pooled TVD matches the multinomial
expectation for 1.08×10⁶ mildly correlated samples (about 0.003–0.004).

## 4. Results

### (b) Statistical agreement with the oracle at uniform T

`tools/compare_rxn.py`; both codes continue the same exported equilibrium states (the
oracle's exp-001 A2 final states, `tools/export_from_run.py`) with independent run
seeds. The engine runs are `ark-engine sample`. Errors are between-run standard errors;
for P(bonded | r) they come from a bootstrap over (run, block) units.

**Set A** (one type, valence 1, ε = 0, B = −1.04, N = 2000, density 0.1, Δt = 0.001):
- Starts: the three exp-001 A2 final states (step 4×10⁵).
- Engine: 4 seeds per start (12 runs). Fresh oracle: 2 seeds per start (6 runs, 1
  numba thread each). Each run is 10⁴ burn-in steps plus 10⁵ sampled steps, with a
  sample every 100 steps.
- Also compared with the exp-001 windows themselves (3 runs × 2×10⁵ steps).
- Wall time: engine 22 s per run, oracle 67 s per run. About 5 min in total.

| Observable | Engine | Oracle (fresh) | z | exp-001 windows | z |
|---|---|---|---|---|---|
| bonded fraction | 0.33507 ± 0.00041 | 0.33624 ± 0.00082 | −1.28 | 0.33465 ± 0.00019 | +0.91 |
| U per atom | −0.07621 ± 0.00013 | −0.07658 ± 0.00024 | +1.30 | | |
| form events per atom-step | 1.0918e-4 ± 0.002e-4 | 1.1007e-4 ± 0.0024e-4 | −2.86 | 1.0941e-4 ± 0.0018e-4 | −0.84 |
| swap events per atom-step | 4.226e-5 ± 0.017e-5 | 4.208e-5 ± 0.024e-5 | +0.63 | 4.218e-5 ± 0.019e-5 | +0.34 |

The form-rate z of −2.9 against the 6 fresh oracle runs is a fluctuation of the oracle
sample: those runs differ from the oracle's own exp-001 windows by +2.4σ, while the
engine agrees with the exp-001 windows (z = −0.84). Rates are kinetics anyway, which
§10.3 does not require to match. All static quantities agree.

P(bonded | r), for pairs within r_react where neither atom is bonded to a third atom.
This is the exp-001 check-3 sampler, in 0.1σ bins with ≥ 50 bonded and ≥ 50 unbonded
counts per bin in both codes. Errors come from a bootstrap over (run, 10-block) units.

| r | engine | oracle (fresh) | z | oracle (exp-001) | z | Boltzmann (engine samples) |
|---|---|---|---|---|---|---|
| 0.65 | 0.9873 ± 0.0004 | 0.9869 ± 0.0007 | +0.45 | 0.9869 ± 0.0007 | +0.49 | 0.9872 |
| 0.75 | 0.9382 ± 0.0005 | 0.9392 ± 0.0007 | −1.03 | 0.9394 ± 0.0006 | −1.48 | 0.9386 |
| 0.85 | 0.8401 ± 0.0005 | 0.8404 ± 0.0009 | −0.36 | 0.8397 ± 0.0008 | +0.37 | 0.8400 |
| 0.95 | 0.7562 ± 0.0006 | 0.7563 ± 0.0010 | −0.14 | 0.7549 ± 0.0009 | +1.16 | 0.7556 |
| 1.05 | 0.7244 ± 0.0006 | 0.7248 ± 0.0010 | −0.40 | 0.7233 ± 0.0009 | +1.06 | 0.7259 |
| 1.15 | 0.6412 ± 0.0008 | 0.6423 ± 0.0011 | −0.80 | 0.6405 ± 0.0010 | +0.57 | 0.6421 |
| 1.25 | 0.4513 ± 0.0008 | 0.4529 ± 0.0010 | −1.21 | 0.4497 ± 0.0011 | +1.18 | 0.4523 |
| 1.35 | 0.2036 ± 0.0006 | 0.2042 ± 0.0009 | −0.54 | 0.2031 ± 0.0010 | +0.48 | 0.2050 |
| 1.45 | 0.0513 ± 0.0003 | 0.0523 ± 0.0005 | −1.74 | 0.0512 ± 0.0005 | +0.19 | 0.0520 |

- Against the fresh oracle: χ²/dof = 0.78 over 9 bins, max |z| = 1.74.
- Against exp-001: χ²/dof = 0.78, max |z| = 1.48.
- Bins below r = 0.6 and above 1.5 have too few counts on one side to be compared.


**Set B, chemistry 1** (exp-001: N = 4000, density 0.4, K = 6, Δt = 0.001):
- Starts: the two exp-001 A2 B-c1 final states (step 7×10⁵).
- Engine: 4 seeds per start (8 runs). Fresh oracle: 3 seeds per start (6 runs, 1 numba
  thread each, 2 workers). Each run is 10⁴ burn-in steps plus 10⁵ sampled steps, with a
  sample every 1000 steps.
- Wall time: engine 29 s per run, oracle 210–233 s per run. The oracle part took
  12 min on 2 threads.
- Both codes use the same starts with equal weight, so the comparison is conditional on
  the starts. The molecule-size modes relax over more than 10⁵ steps, so it is not a
  comparison of the full equilibrium.

| Observable | Engine | Oracle (fresh) | z |
|---|---|---|---|
| bonded fraction | 0.91682 ± 0.00050 | 0.91715 ± 0.00100 | −0.28 |
| U per atom | −2.1842 ± 0.0033 | −2.1792 ± 0.0050 | −0.84 |
| n_molecules | 407.0 ± 2.9 | 411.1 ± 2.2 | −1.12 |
| largest molecule | 49.3 ± 1.9 | 48.9 ± 2.3 | +0.15 |
| distinct molecule hashes | 166.1 ± 1.0 | 167.9 ± 1.2 | −1.16 |
| form / break / swap per atom-step (kinetics) | 2.017e-4 / 2.018e-4 / 1.188e-4 | 2.005e-4 / 2.005e-4 / 1.175e-4 | +0.50 / +0.51 / +1.71 |

Bonds per unordered type pair (the 16 pairs with ≥ 1 bond on average):
- χ²/dof = 1.35 (16 dof, p ≈ 0.16), max |z| = 2.61.
- The two largest deviations are 1–5 at 342.5 ± 5.9 vs 361.7 ± 4.5 (z −2.61), and
  5–5 at 4.50 ± 0.14 vs 4.13 ± 0.11 (z +2.13).
- 1–3 moves the other way (+1.64). Type 1 trades partners between types 3 and 5
  slowly, which is the slowest mode in this system.
- All other pairs: |z| ≤ 1.75.

| Pair | Engine | Oracle | z | Pair | Engine | Oracle | z |
|---|---|---|---|---|---|---|---|
| 0–0 | 507.8 ± 1.3 | 509.0 ± 2.3 | −0.47 | 1–3 | 479.6 ± 8.2 | 464.4 ± 4.4 | +1.64 |
| 0–1 | 1.45 ± 0.06 | 1.49 ± 0.08 | −0.35 | 1–4 | 308.5 ± 6.1 | 304.9 ± 6.0 | +0.42 |
| 0–2 | 26.6 ± 0.4 | 26.1 ± 0.6 | +0.74 | 1–5 | 342.5 ± 5.9 | 361.7 ± 4.5 | −2.61 |
| 0–3 | 51.4 ± 0.5 | 50.7 ± 0.6 | +0.94 | 3–3 | 16.4 ± 0.1 | 16.2 ± 0.1 | +1.06 |
| 0–4 | 6.64 ± 0.08 | 6.90 ± 0.13 | −1.75 | 3–4 | 3.97 ± 0.09 | 4.11 ± 0.09 | −1.05 |
| 0–5 | 69.5 ± 0.6 | 70.0 ± 0.9 | −0.45 | 3–5 | 3.34 ± 0.07 | 3.38 ± 0.11 | −0.29 |
| 1–2 | 2.23 ± 0.18 | 2.19 ± 0.19 | +0.16 | 4–4 | 3.52 ± 0.06 | 3.53 ± 0.07 | −0.14 |
| | | | | 4–5 | 3.78 ± 0.07 | 3.77 ± 0.13 | +0.07 |
| | | | | 5–5 | 4.50 ± 0.14 | 4.13 ± 0.11 | +2.13 |

Molecule-size distribution, as the fraction of atoms in molecules of each size class:
- χ²/dof = 1.13 over 9 classes, max |z| = 1.68.

| Size | 1 | 2 | 3 | 4 | 5–6 | 7–10 | 11–20 | 21–50 | ≥ 51 |
|---|---|---|---|---|---|---|---|---|---|
| engine | 0.4731 | 0.0342 | 0.0719 | 0.1041 | 0.0762 | 0.1047 | 0.0869 | 0.0416 | 0.0072 |
| oracle | 0.4710 | 0.0342 | 0.0722 | 0.1059 | 0.0782 | 0.1085 | 0.0814 | 0.0425 | 0.0061 |
| z | +1.68 | −0.05 | −0.30 | −0.71 | −1.48 | −1.29 | +1.63 | −0.18 | +0.48 |

The exp-001 B-c1 windows themselves (2 runs, steps 5–7×10⁵) are also listed in
`runs/cmp/B/compare.json`, but they are not a usable reference here:
- With n = 2, their standard errors have one degree of freedom.
- They sample an earlier stretch of the slow molecular relaxation than the continuations.
- For bonds per type pair, χ²/dof against the engine is 3.5. Against the fresh oracle
  continuations it is 2.0, so the oracle's own continuations do not match them either.
  The same holds for the largest molecule (z +2.2 oracle, +2.7 engine).

Reproduce (paths relative to the repo root; the GPU steps run outside the sandbox):

```sh
oracle/.venv/bin/python engine/tools/export_from_run.py --run runs/exp-001-A2-B-c1-s1 --out engine/runs/cmp/B-c1-s1/start
engine/target/release/ark-engine sample --state engine/runs/cmp/B-c1-s1/start --seeds 1,2,3,4 \
    --burn 10000 --steps 100000 --every 1000 --out engine/runs/cmp/B/engine_B-c1-s1.json
oracle/.venv/bin/python engine/tools/compare_rxn.py oracle --set B --starts engine/runs/cmp/B-c1-s1/start,... \
    --seeds 101,102,103 --burn 10000 --steps 100000 --every 1000 --workers 2 --out engine/runs/cmp/B/oracle
oracle/.venv/bin/python engine/tools/compare_rxn.py analyze --set B --engine 'engine/runs/cmp/B/engine_*.json' \
    --oracle 'engine/runs/cmp/B/oracle/*.json' --exp001 runs/exp-001-A2-B-c1-s1,runs/exp-001-A2-B-c1-s2 \
    --out engine/runs/cmp/B/compare.json
```

Set A is the same, with `--set A --pair-hist --every 100`.


### (d) Determinism per device

`tests/gpu_validation.rs::determinism` uses the vent fixture, reactions on, 600 steps.
A reference run uses wg 64, 250 steps per submit, reorder every 200 steps and subgroups.
It is bit-identical to a repeat of itself and to four variant runs that change all of:
- workgroup size (32, 64, 128, 256)
- steps per submit (1, 37, 50, 250, 600)
- slot-reorder schedule (never, or every 1, 7, 13 or 200 steps)
- subgroup vs barrier reductions
- 1-D vs forced 2-D dispatch

The compared quantities are positions, forces, energies, ledger, bond table and every
event counter.

### Other checks (`cargo test --release`)

- `reactions_consistent`, after 1500 steps on both fixtures: bond rows are symmetric,
  ascending and −1-padded, with degree ≤ valence and partner slots consistent.
  - attempts = pair + swap proposals = form + break + swap + invalid + rejected
  - histogram sums equal the totals
  - the attempt rate is 0.100 per atom per step
- `ledger_closes`, on the vent fixture with reactions and re-basing every 300 steps:
  - U_fix = U0 + ΣQ + R exactly;
  - U agrees with a float64 recompute from the current bonds to < 1e-5 relative
    (typically 2e-10);
  - Δn_bonds = form − break.
- `molecule_observables_match_oracle`: n_bonds, n_molecules, n_distinct (WL hash),
  largest molecule and free atoms are identical to the oracle's `observe.summary`.

## 5. Spec ambiguities and decisions (phase 2)

1. **§10.5 and integer atomics for sums.** §10.5 allows integer atomics "only where a
   later deterministic sort erases their ordering". The engine also uses integer atomic
   *adds* for event counters and the int64 reaction-heat accumulators. Their final values
   are independent of the order of the adds (integer addition is commutative and
   associative mod 2⁶⁴), and they never feed back into the dynamics.
   - Reading: this is allowed, in the same class as the cell counts.
   - If the stricter reading is wanted, the cost is a per-cell write plus a deterministic
     reduction of about 14 numbers per cell.
2. **§10.3 cell count.** The spec says "even number of cells per axis (else 3 colours per
   axis)". The engine uses the largest even count by default, which is always possible
   once there are ≥ 2 cells. The 3-colour scheme is available with `--colours 3` and
   chooses a count ≢ 1 (mod 3).
   - Reason: ≡ 1 (mod 3) would put equal colours side by side across the periodic
     boundary.
   - The two schemes give different (equally valid) trajectories.
3. **Reaction-cell margin.** Side ≥ 2·r_react + 0.01, rather than exactly 2·r_react, so
   f32 rounding of x / side can never put two interacting proposers into same-colour
   cells.
4. **F/E patch vs recompute.** Accepted moves patch the pair terms, as the oracle does.
   The next motion step recomputes all forces from scratch, so patch rounding does not
   accumulate. The heat booked is the exact change of the stored (patched) energies.

## 6. Pre-implementation design notes (kept for reference)

The original plan (one thread per cell doing everything, including the neighbour list
and Λ) was implemented first. It was latency-bound: about 1 ms per step at N = 4000,
where long chains of dependent loads ran on only 256 threads per colour. It was replaced
by the mark / prep / serial split above.
- The static work (N_b, picks, Λ, T, ΔE) became fully parallel per proposer.
- The serial part only checks bond state, applies moves and patches pairs.

Two further fixes:
- **Atomic contention.** Every cell thread was adding its 8 totals to the same words.
  These are now aggregated per workgroup.
- **Workgroup-memory zero-init.** wgpu's automatic zero-initialisation is done by one
  thread per workgroup, so it is now disabled; the counters are initialised explicitly.
  With N_b in workgroup memory, this cost 37 ms per step at N = 10⁶. N_b now stays in a
  small private array, which measured fastest.
