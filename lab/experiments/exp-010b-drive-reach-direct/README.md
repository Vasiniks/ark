# exp-010b: How far does the vents' chemical disequilibrium reach? Direct measurement from reaction events

- Preregistered: 2026-12-19 (commit before running) · Spec version: v0.2.3 (no spec change) · Track B (random chemistries of exp-003)
- Ember review: docs/reviews/2026-12-19-exp-010b.md (ADR-0020), **agree with changes**. Required changes R1–R3 were applied before any run: R1 E-twin wording, R2 the ℓ = 0 bias, R3 M is not needed for the decision.
- Engine: event histogram `--rxn-hist-width` (engine/README.md). Test: `rxn_hist_observation_only` in engine/ark-engine/tests/gpu_validation.rs.
- Runner and analysis: `engine/tools/exp010b.py`. The commands are `select`, `thresholds`, `selftest`, `smoke`, `run`, `status` and `analyze`.

## Question
How far from a hot vent does the chemical energy the vent puts into bonds get released again? We measure this directly from where reactions happen, not from bond-state snapshots.

exp-010a tried to read this reach ℓ from single final snapshots of bond state. Its sham-vent gate G1 failed narrowly. A single snapshot cannot tell an analysis artefact from a real long-range effect of the drive (exp-010a Result). This experiment is the preregistered fallback.

## Decision informed
Item 2 of the ranked queue in docs/STRATEGY.md (the drive-reach question). It decides the next route:
- **exp-011a:** vent geometry. This is a world setting and needs no law change.
- **exp-012:** an energy-carrier law. This is a law change and goes through ADR-0005.
- **§3.5 prior review:** the prior, not the drive, explains the weak organisation.

**Why not skip straight to exp-011a?** exp-011a costs more GPU time than this experiment. A negative 011a would not say why it failed: short reach, or no coupling at all. Then exp-012 would be designed blind. exp-010b costs about 1.5 GPU hours and says which of the two it is. Its per-pair flux tables also show which bonds carry the energy, and an exp-012 carrier would need that.

## Outcome → action
- ℓ is the reach. Its definition is under Measurements.
- "Median ℓ" is the stratum-weighted median over the selected chemistries, with a 95% chemistry-bootstrap CI [ℓ_lo, ℓ_hi].
- The thresholds come from one rule, under Pass / fail thresholds:
  - ℓ_S = 4.7σ;
  - ℓ_L = 9.4σ;
  - ℓ_P = 18.7σ.
- Rows are checked in order. The first that applies decides.

| # | Outcome | Action |
|---|---|---|
| 1 | **Null fails.** G1: the E twin's vent uptake or near release differs from 0 (\|z\| > 2.576). The E twin is an exact null. | Do not interpret. Fix the pipeline once (Deviations) and re-analyse. If it cannot be fixed, nothing from 010b is used, and exp-011a small-vent arm is the default next step. |
| 2 | **Pervasive.** ℓ_lo ≥ ℓ_P: the current 4-vent layout already reaches ≥ 25% of the bulk. | Reach is not the bottleneck. Do the §3.5 prior review first; exp-012 only if it finds nothing. Rewrite the STRATEGY.md diagnosis. |
| 3 | **Useful reach.** ℓ_lo ≥ ℓ_S. | exp-011a. If ℓ_lo ≥ ℓ_L: standard arm, 16 vents with R_v = 4, plus the current 4 × R_v = 8 as reference. Otherwise: small-vent arm, 64 × R_v = 2 and 16 × R_v = 4, plus the reference. All arms at equal total vent area. |
| 4 | **Prior-dominated.** ℓ_hi < ℓ_S, but ≥ 2 chemistries are long-reach (source detected and ℓ̂_c ≥ ℓ_L). | §3.5 prior review aimed at those chemistries' traits. exp-011a and exp-012 wait. |
| 5 | **Short reach, or no coupling.** ℓ_hi < ℓ_S, and fewer than 2 long-reach chemistries. A chemistry with no detectable vent uptake counts as ℓ = 0 here. This is a known bias toward "short" (ℓ = 0 is a lower bound for that chemistry). The undetected chemistries are listed in the result so the bias can be judged; the decision uses the rule as written. | exp-012 (energy-carrier law). ADR-0005 path, Track A existence proof first. |
| 6 | **Ambiguous.** Anything else: the CI straddles ℓ_S. | One extension: 12 more chemistries by the same rule (already drawn, see Setup), then the same table on all 24. If it is still row 6: exp-011a small-vent arm, recording "ℓ < ℓ_hi" as an upper bound. There is no second extension. |

These rows lead to four different actions, so the experiment passes the value-of-information gate (ADR-0020).

**Modifier from the two long runs.** This tests the "runs too short" alternative from docs/reviews/2026-12-19-strategy.md. It does not change the row.

| Long-run outcome | Modifier |
|---|---|
| Neither long chemistry flags. | None. |
| Either one flags: an organisation measure's D − E difference changes between the early and late windows by \|z\| > 3, or ℓ̂ crosses ℓ_S from early to late. | The next experiment (011a or 012's Track B checks) uses runs of ≥ 5000 τ. STRATEGY.md keeps "runs too short" open, and the exp-012 ADR must address it. |

**Simpler than exp-010a.** exp-010a had 8 rows, 2 gates, 17 subgroups, 3 density radii and a robustness rule. Here there are 6 rows and 1 gate, with no subgroups and no density standardisation. The changes that make this possible:
- The E twin is an exact null for an event flux, so no sham geometry is needed.
- The observable has a sign fixed by thermodynamics, so no sign alignment is needed.
- The flux's null does not depend on local density, so no density standardisation is needed.

## Hypothesis (predictions, mine, recorded to be checked)
These are back-of-envelope estimates, as in exp-010a.
- **Carriers.** Bonds broken in a vent re-form outside it, and endergonic bonds made in a vent break outside it. Re-forming free valence is accepted with probability e^{−G₀} ≈ 0.02 per attempt, at roughly 10–20 attempts per τ per adjacent pair. So τ_relax is a few τ. Free atoms have D ≈ 1 σ²/τ.
- **Reach.** ℓ = √(Dτ) ≈ 1.5–3σ for most chemistries. Chemistries whose vent products are slow, large molecules with stable bonds may reach 4–8σ.
- **Prediction:** median ℓ ∈ [1.5, 4]σ, so row 5. Row 6 is plausible. Row 3 small-vent arm is possible but less likely. Rows 2 and 4 are not expected.
- **Source.** Chemistry absorbs about 5–30 kT/τ in the four vents together. The calibration chemistry c1001 gave 13.7 ± 1.6 kT/τ; see "Looked at before preregistration".
- **Long runs.** No flag. The exp-003 D − E differences are small and do not grow.

## Setup
**Reuse first.** No new initial states. Every run continues an exp-003 run from its 700 τ final state. The exp-003 run directories are only read.
- Physics as exp-003, read from `runs/exp-003-c1001-D/config.json`:
  - N = 10,000, L = 158.11σ, density 0.4, Δt = 0.001, k_att = 100/τ (p_att = 0.1);
  - 4 vents with R_v = 8, at (L/4, L/4), (3L/4, L/4), (L/4, 3L/4), (3L/4, 3L/4);
  - T_v = 3 (D) or T_v = 1 (E);
  - run seed 1. Philox counters continue at step 700,000, so no random number is reused.
- **Conditions** per chemistry s:
  - **D (driven):** from `runs/exp-003-c<s>-D/final_state` → `runs/exp-010b-c<s>-D`.
  - **E (equilibrium twin):** from `runs/exp-003-c<s>-E/final_state` → `runs/exp-010b-c<s>-E`. The vent entries are kept, but at T_v = 1 they are inert, so T is uniform (= 1) everywhere. The twin is therefore translation-invariant, and the expected net nominal heat flux is exactly zero in every distance bin.
  - **M (motion only):** from D's final state with `--no-reactions` → `runs/exp-010b-c<s>-M`. Bonds are frozen at D's state. It gives the thermophoretic density baseline. It is **descriptive only and does not enter the decision**; at about 40 s per run it is cheap insurance for reading the bond-state profiles.
- **Length.**
  - D and E: 300 τ (300,000 steps), as 12 blocks of 25 τ. They are continuations of stationary 700 τ runs, so nothing is discarded.
  - M: 300 τ. The first 100 τ, while M relaxes from D's state, are discarded.
- **Observation** (engine flags `--rxn-hist-width 0.4 --rxn-hist-bins 141 --hist-every 25000 --profile-every 1000 --n-obs 1000`):
  - the cumulative event histogram every 25 τ;
  - the host radial profile (atoms, bond count, Σ B by vent, type and bin) every τ;
  - metrics every τ.
- **Chemistries** (rule fixed now: `exp010b.py select`). This is a stratified random draw with numpy PCG64(10102).
  - **Strata:** exp-003's outcome classes are gas (12) and clusters (108); there is no gel. The clusters are split into tertiles of exp-003's Break-rate ratio D/E, ties broken by seed (cuts 1.047 and 1.098).
  - **Draw:** a permutation of each stratum. The main set takes the first 2 gas, 3 + 3 + 4 clusters (the strongest-driven tertile is oversampled by one), giving 12. The extension takes the next ones.
  - **Weights:** each chemistry has weight (stratum size / 120) / (number drawn from its stratum). This undoes the oversampling.

  | Set | gas | clusters T1 (ratio < 1.047) | T2 | T3 (ratio > 1.098) |
  |---|---|---|---|---|
  | main | 1111, 1103 | 1024, 1042, 1071 | 1044, 1007, 1050 | 1088, 1062, 1005, 1075 |
  | extension (row 6 only) | 1091, 1032 | 1077, 1092, 1023 | 1107, 1084, 1076 | 1030, 1117, 1052, 1043 |

- **Long runs.** The chemistries are 1109 (gas) and 1015 (clusters). These are the first two entries of exp-003's `metrics.samples`, its own ranking of the most driven-organised D runs.
  - D and E, continued for 4300 τ, to 5000 τ in total, with the same observation.
  - Run ids: `runs/exp-010b-long-c<s>-{D,E}`.

## Compute budget
Throughput was measured on 2026-12-19, M2 Pro, histogram on:
- 4 concurrent D processes: 4 × 30,000 steps in 24 s, i.e. about 5000 steps/s in aggregate (about 1250 each).
- M (reactions off), single process: about 7500 steps/s.
- With the histogram on, a single D process is not slower than with it off (smoke: 2515 vs 2299 steps/s, within run-to-run noise).

| Part | Steps | GPU wall (4 jobs) |
|---|---|---|
| Main: 12 × (D, E) × 300 τ | 7.2 M | ≈ 24 min |
| Main: 12 × M × 300 τ | 3.6 M | ≈ 8 min |
| Long: 2 × (D, E) × 4300 τ | 17.2 M | ≈ 57 min |
| **Total planned** | 28 M | **≈ 1.5 h** |
| If the pilot doubles the window | +10.8 M | +32 min |
| Extension (row 6 only) | +10.8 M | +32 min |

- The worst case is about 2.6 h, under the 4 h line. The analysis is CPU, about a minute.
- Disk: about 140 MB in `runs/`, which is git-ignored.

## Pilot and stopping rule
**Preconditions** (done 2026-12-19, before this README was committed):
- `cargo test --release` passes on the GPU: 14 GPU tests including the new one, plus 3 unit tests.
- `exp010b.py selftest` passes.
- `exp010b.py smoke` shows identical final-state hashes with the histogram on, off, and with the pre-change binary (below).

**Pilot.** `run --set pilot`: chemistries 1111 (gas) and 1075 (clusters T3), each D, E and M. These are the first and last of the main set.
- Then `analyze --pilot`. It writes `pilot-diagnostics.json`, which holds only:
  - each pilot chemistry's source S and its z;
  - the E baseline;
  - the block count.
- No profile, no ℓ and no G1 is computed.

**Stopping rule** (applied before the main set):
- If either pilot chemistry has source z < 5, the window for **all** main runs becomes 600 τ. If either has z < 2.5, it becomes 1200 τ.
- The noise is dominated by the stored-bond boundary term, so z grows roughly linearly with the window (see "Looked at before preregistration").
- Any such change is written in Deviations first.
- The pilot runs are part of the main set. They are rerun only if the window changes.

**Then:** `run --set main` and `run --set long`, which can run concurrently, then `analyze`. The extension runs only on row 6.

## Measurements
All constants are fixed in `exp010b.py` (block "preregistered constants").

**Event histogram** (engine; observation only, law 6).
- For every accepted reaction, the reaction point is:
  - for Form and Break, the pair midpoint;
  - for Swap, the centroid of a, b and c.

  These are the points where §6.4 evaluates T.
- The point is binned by its torus distance r to the nearest vent centre, in 0.4σ bins. r_e = 1.2·R_v = 9.6σ is a bin edge.
- Per bin, the engine records:
  - per vent: counts of Form, Break and Swap;
  - per vent: Σ ΔU, in exact fixed point;
  - per type pair: Form, Break, Swap bond lost (a–b) and Swap bond gained (b–c).
- The counters are integer atomics, which do not depend on order (§10.5).

**Primary observable: nominal heat absorbed by chemistry.** Per bin and 25 τ block:
- H = Σ_{pairs ab} B_ab · (Form − Break − Swap lost + Swap gained)_ab
- This is the change in bond energy at the fixed bond constants B_ab (§3).
- **Why it is nominal, not the exact ΔU.** The exact ΔU of each event also contains the bond's stretch energy and the non-bonded energy at that moment. That is white noise of a few kT per Form–Break cycle. On the calibration pair it gave a per-atom variance of about 3.3 kT²/τ, larger than the signal.
- **Why the sign is fixed.** Raising T raises the mean bond energy (d⟨E⟩/dT = Var E / T² ≥ 0). So chemistry absorbs in the vent (H > 0) and releases outside (H < 0), whether the bonds are exergonic or endergonic. No sign alignment is needed.
- The exact ΔU histogram is reported as descriptive only.

**Baseline.** h_E is E's Σ H divided by Σ (atoms · time): a per-atom rate. Then H* = H − h_E · atoms_bin · τ_block, for D and for E. For the nominal observable h_E ≈ 0. It removes E's global bond-count drift.

**Per chemistry c** (window T = 300 τ):
- **Source** S_c = Σ_{r < r_e} H*_D / T, in kT/τ. This is the net uptake by the vent and its ramp.
- **SE(S_c)** comes from a block bootstrap over the 12 blocks (4000 replicates).
  - The block increments are anti-correlated, because stored bonds telescope. So this SE is conservative.
  - The source is **detected** if S_c > 0 and S_c / SE ≥ 3.
- **Release profile** j(r) = −H*_D(r) / (T · area(r)), per σ² per τ, in the fit bins r ∈ [9.6, 39.2)σ, i.e. d = r − r_e ∈ [0, 29.6)σ.
  - L/4 = 39.5σ is where the bins' Voronoi clipping starts.
  - Bin areas are exact annuli there.
- **Model** (2D diffusion–relaxation with the source on the vent edge):
  - g_k(ℓ) is the mean over bin k of Σ over the 4 vents and their 3 × 3 periodic images of K0(max(|x − v|, r_e) / ℓ).
  - This is the steady state of carriers that diffuse with coefficient D and relax at rate 1/τ, with ℓ = √(Dτ).
  - K0 is the modified Bessel function (Abramowitz–Stegun polynomials; checked against quadrature to < 2·10⁻⁷).
- **Fit.** j ≈ a · g(ℓ) by area-weighted least squares, with a > 0, over a log grid of 241 values of ℓ from 0.5 to 60σ.
  - The amplitude is free, so ℓ does not depend on how S is normalised.
  - If no ℓ gives a > 0 (no release beyond the edge), then ℓ̂_c = 0.
- **The ℓ_c used for the decision:**
  - ℓ_c = ℓ̂_c if the source is detected;
  - ℓ_c = 0 otherwise. No detectable vent uptake means no chemical carrier to reach anything.
  - This rule biases toward "short". The pilot rule limits it, and the list of undetected chemistries is reported.
- **Per-chemistry CI:** the same block bootstrap (descriptive).

**Decision statistic.**
- The median is the stratum-weighted median of ℓ_c over the 12 (or 24) chemistries.
- Its CI comes from 10,000 bootstrap replicates (seed 10103). Each replicate resamples the selected chemistries with replacement, each keeping its weight.
- The percentile 95% interval is [ℓ_lo, ℓ_hi].
- The bootstrap is unstratified: resampling inside strata of 2–4 gives intervals that are too narrow.
- The spread of the point estimates already contains each chemistry's estimation noise.

**Long-reach chemistry** (rows 4 and 5): source detected and ℓ̂_c ≥ ℓ_L = 2·ℓ_S.
- This is an effect-size rule. A per-chemistry test at a Bonferroni level had no power, because the block bootstrap is conservative here (selftest).
- Selftest calibration:
  - 40 trials with 11 chemistries at 0.999·ℓ_S gave 4 false long-reach chemistries out of 440, and never 2 in one trial.
  - At ℓ = 14 with S = 20, the power was 37 of 40.

**G1 (exact null).**
- **Why E is an exact null.** The E twin is translation-invariant, so its expected H* is 0 in every bin, at any density.
- **Quantities**, per chemistry:
  - E's vent uptake Σ_{r<r_e} H*_E / T;
  - E's near release −Σ_{d∈[0,10)} H*_E / T.
- **Test:** the stratum-weighted mean of each, with SE from the per-chemistry block-bootstrap SEs. G1 passes if both have |z| ≤ 2.576 (99%).
- This replaces exp-010a's sham vents. Those were contaminated by the real vents' long-range effect; this null is not.
- **Reported:** the fraction of chemistries whose own E |z| > 2 (about 5% expected; less means the SE is conservative).

**Long runs.**
- Organisation measures are mean molecule size, distinct molecules and largest molecule (exp-003), from metrics.csv every τ.
- D − E is taken in an early window (700, 1700] τ and a late window (4000, 5000] τ, with SEs from 20 block means per window.
- The growth z = (Δ_late − Δ_early) / SE. A flag is set if |z| > 3 for any measure in either chemistry.
- ℓ̂ is fitted in each window. A flag is also set if it crosses ℓ_S from early to late.

**Descriptive (not decision inputs):**
- the energy-weighted pooled-profile fit and its CI. A single-ℓ fit to a mixture of chemistries is pulled toward the long ones, so it does not decide;
- gross turnover per atom D/E by r;
- density D/E and M/E by r (thermophoretic depletion and rims);
- bonds per atom by r in D, E and M;
- per-pair net formation, i.e. which bonds break in the vents and where they re-form;
- the exact-ΔU heat profile.

**Outputs:**
- `result.json`: decision, gate, median, per-chemistry values, long-run checks, descriptive, constants, bins;
- `media/release_profile.png`, `media/per_chem_ell.png`;
- `pilot-diagnostics.json`.

## Pass / fail thresholds (numeric, fixed now)
- **One rule for every threshold: "useful fraction" of space.**
  - **Coverage:** the fraction of the T₀ area (outside every r_e) where the model's release intensity is ≥ 1/e of its value on the vent edge. The edge value is the mean on the ring r = r_e, superposition of all vents included.
  - **Layouts:** equal total vent area, on the torus.
  - **Useful:** ≥ 25% coverage.
  - Computed by `exp010b.py thresholds`; the selftest reproduces each to within 0.06σ.
- **ℓ_S = 4.7σ** (4.683): the reach at which 64 vents with R_v = 2 reach 25% coverage. R_v = 2 is the smallest sensible vent (exp-010a: its core radius of 1.6σ is just above r_react). Below this, no equal-area discrete layout helps.
- **ℓ_L = 9.4σ** (9.368): the reach at which 16 vents with R_v = 4 reach 25%.
- **ℓ_P = 18.7σ** (18.729): the reach at which the *current* 4 × R_v = 8 layout already reaches 25% ("pervasive": reach is not the bottleneck).
- The three scale as ℓ ≈ 2.34·R_v, as they must when vent radius and spacing scale together.
- **Change from exp-010a's 3.5σ and 7σ.**
  - **What 010a did:** it put the thresholds on the 1/e distance from the edge and assumed it does not depend on the vent radius.
  - **Why that is wrong:** in 2D the release profile around a disc of radius a is K0(r/ℓ)/K0(a/ℓ). The 1/e distance therefore shrinks for small vents at the same physical ℓ.
  - **What we do:** put the thresholds on the diffusion length ℓ itself, which carries over between layouts. They are computed with the target layout's own geometry, superposition included.
  - **Check:** in the measured R_v = 8 geometry, ℓ = 4.7σ and 9.4σ correspond to 1/e distances of about 3.9σ and 7.1σ, close to exp-010a's numbers.
  - This keeps exp-010a's layout reasoning and corrects its geometry.
- **Other constants:**
  - Source detected: z ≥ 3.
  - Median CI: 95% two-sided.
  - G1: 99% two-sided.
  - Long-reach chemistry: ℓ̂_c ≥ 9.4σ, and ≥ 2 such chemistries for row 4.
  - Long runs: |z| > 3.
  - Pilot: z < 5 doubles the window, z < 2.5 quadruples it.

## Looked at before preregistration (disclosure)
All of this was on chemistry **c1001**, which is in neither the main set nor the extension. The calibration and smoke runs are in the scratchpad, not in `runs/`. **No release profile and no ℓ was computed for any chemistry.**
- **Smoke (c1001 D, 20,000 steps).** The final positions and bonds hashed identically in three runs: the pre-change binary, histogram off, and histogram on.
  - pos.f64 sha256: 88d690d0…; bonds.i32 sha256: 629d28ad….
  - The event totals were identical too.
  - The histogram's Form, Break and Swap totals equalled the event counters.
- **Calibration (c1001 D and E, 100 τ each).** These numbers changed the design before preregistration:
  - **Exact-ΔU heat is too noisy.** It carries an integrator-bias background of about 0.008 kT per atom per τ and vibrational white noise of about 3.3 kT² per atom per τ. The vent source in ΔU was only 5.8 ± 2.7 kT/τ.
  - **Nominal heat is clean.** Its background is ≈ 0 and its vent source is 13.7 ± 1.6 kT/τ (E: 0.4 ± 1.6).
  - **The noise is a bounded boundary term.** The 10 τ block SD in the near region was about 114 kT, while 50 τ sums were only −20 and +80 kT.
  - This is why the nominal observable is primary and the synthetic selftest uses that noise structure: variance 29 kT² per atom for the stored-bond term.
- **Analysis design changes made against the synthetic selftest only** (not real profiles):
  - median of ℓ_c instead of a pooled-profile fit, which is mixture-sensitive;
  - G1 as a z-test, because a stratified bootstrap with 2–4 chemistries per stratum failed nulls;
  - the effect-size long-reach rule.

## Deviations (added after running; never edit the sections above)

- **D1 (review R1). ℓ grid floor.** The fit grid is `geomspace(0.5, 60, 241)` (exp010b.py:86).
  - The two gas chemistries, 1111 and 1103, sit exactly on the 0.5σ floor. Their true ℓ is ≤ 0.5σ.
  - The median ℓ is therefore an upper bound. This only strengthens row 5.
- **D2 (review R2). Long-run modifier: triggered as written, but practically negligible.**
  - Chemistry 1015's D − E mean_size difference changed from 0.023 ± 0.005 (early) to −0.005 ± 0.005 (late), z = −3.94. That exceeds the preregistered |z| > 3.
  - The absolute change is tiny next to chemistry 1109's difference of −7.4.
  - The SE uses 20 × 50 τ blocks, and cluster-size autocorrelation is probably longer than that, so z is likely inflated.
  - ℓ̂ did not cross ℓ_S in either long chemistry (1109: 0.61 → 0.50; 1015: 0.89 → 0.86).
  - The modifier is **applied as written** anyway: the next experiment's Track B checks use runs of ≥ 5000 τ, and the exp-012 ADR must address "runs too short". Relaxing a trigger after seeing its value would defeat the preregistration.
  - For future preregistrations, long-run triggers need a practical effect-size floor and an SE robust to autocorrelation (TEMPLATE updated).
- **D3. Analysis commit.** The analysis ran at commit 4e08865, which is the preregistered code plus documentation-only commits. The run sets were not modified: main 36/36 and long 4/4 completed with no failures.

## Result

Analysed 2026-12-19 23:08. `python3 engine/tools/exp010b.py analyze` → `result.json` (6 s). Ember review: docs/reviews/2026-12-19-exp-010b-result.md, **agree with changes**.

**Gate G1 passes.** The E twin is consistent with zero:
- vent uptake 0.07 ± 0.20 kT/τ (z = 0.38);
- near release 0.47 ± 0.43 kT/τ (z = 1.11).

The D source is detected in 12/12 chemistries:
- S_z ranges from 7.0 to 23.6;
- the median source is 9.9 kT/τ across the four vents.

**Reach.** Median ℓ = **0.81σ**, with 95% chemistry-bootstrap CI **[0.72, 0.95]σ**. The pooled profile fit gives 0.82σ [0.73, 0.97].

Every chemistry's ℓ̂ is below 1.6σ:

| Chemistries | ℓ̂ (σ) |
|---|---|
| gas | ≤ 0.5 (grid floor) |
| clusters-T1 | 0.76–0.97 |
| clusters-T2 | 0.79–1.53 |
| clusters-T3 | 0.70–0.86 |

- No chemistry reaches ℓ_L = 9.4σ (n_long = 0).
- The release profile (media/release_profile.png) is a spike in the first 2σ outside r_e and indistinguishable from zero beyond about 3σ.

**Decision (as fixed): row 5.** ℓ_hi = 0.95σ < ℓ_S = 4.7σ, with fewer than 2 long-reach chemistries.
- Action: **exp-012**, an energy-carrier law (ADR-0005 path, with a Track A existence proof first).
- The long-run modifier applies (D2): exp-012's Track B checks use runs of ≥ 5000 τ.

**Prediction check.** I predicted median ℓ ∈ [1.5, 4]σ and row 5. The row was right, but the reach is about 2–5× shorter than predicted. I also predicted "no flag" for the long runs; the modifier did trigger, though on a negligible effect (D2).

**Descriptive.** The D/E turnover ratio is 6–8 inside the vents and falls to about 1 by r ≈ 9σ (the vent edge). It does not rise again outside. The vents drive chemistry strongly where they are hot and essentially nowhere else.

**Post-hoc interpretation (not preregistered; for the exp-012 ADR).** ℓ ≈ 0.8σ implies a carrier relaxation time τ_relax = ℓ²/D ≈ 0.6 τ for D ≈ 1 σ²/τ.
- The only carriers in v0.2.3 are bonds. An endergonic bond made in a vent decays outside over the bare barrier G₀ = 4.
- By the exp-008 rate law (k ≈ 38/τ per neighbour pair), its lifetime is about e^{G₀}/k ≈ 1.4 τ divided by the number of competing neighbours. That is the same order as τ_relax.
- So the reach appears to be set by **G₀**: energy stored in a bond leaks out in about 1 τ.
- Reaching ℓ_S = 4.7σ needs about a 35× longer carrier lifetime, i.e. a barrier about 3.5 kT higher for the carrier's decay, while keeping catalysed paths fast.
- This makes the cheapest alternative to a new law concrete: **trait-dependent or higher barriers with stronger catalysis**, which is a constants or prior change rather than a new state variable. The exp-012 ADR must compare the two.

