# exp-012e: Track A storage proof. Do kinetic locks let carrier-delivered energy persist, and with which catalysis arm?

- Status: **done — row 2, both arms store; ADR-0023 accepted with arm A (spec v0.4)** (result below)
- Preregistered: 2026-12-20 (commit before running) · Spec: v0.4-draft (ADR-0023 kinetic locks, proposed) on top of v0.3 · **Track A** (designed chemistry, labelled)
- Ember review: docs/reviews/2026-12-20-exp-012e.md (ADR-0020), **agree with fixes**. R1–R4 and R6 are applied in "Pre-run amendments" below. R5 is applied in a modified form, with the reason given.
- Builds on:
  - exp-012b (the same carrier chemistry: reach 7.1σ, use at distance, product lifetime about 1 τ);
  - exp-012d (far-zone Λ tail in drawn chemistry);
  - ADR-0023 with its review and oracle notes. Note 1: arm F also slows unlocked pairs, which is why this is a 2×2 design.

## Question
In a chemistry built to give storage a fair chance, does locking the carrier's product bond (ΔG_XA = G₁ = 9) make carrier-delivered energy persist far from the vents? Does that hold with the §6.3 catalytic sum (arm A) or only with Λ capped at κ₀ (arm F)?

## Decision informed
Whether ADR-0023 is accepted (and with which arm) or rejected. This is an existence proof only; how often drawn chemistries store is a later Track B question.

## Outcome → action
"Stores" for arm k ∈ {A, F} (ADR-0023 R3) needs both of the following, on the **decisive set** (catalyst fraction matched to Track B, below):
- **(i) Persistence:** S_k(100 τ) ≥ 0.5, where S is the fraction of far-zone X–A bonds present in a snapshot that are still present (same atom pair) 100 τ later. Pooled over seeds; the 95% CI lower bound must also be ≥ 0.4.
- **(ii) Standing excess caused by the lock:**
  - Define X_k(G₁) = [far-zone X–A bonds per X atom in D] − [the same in E], where D has vents at T_v = 3 and E has uniform T = 1.
  - The excess is Δ_k = X_k(9) − X_k(0).
  - It must satisfy Δ_k ≥ 0.05 × (far-zone X–A per X in D at G₁ = 0, arm k) and z ≥ 3. The z comes from paired 100 τ blocks over the late window and seeds, using a t-distribution with df = blocks − 1, converted to z.

| Row | Condition | Action |
|---|---|---|
| 1 | **Check fails.** The ledger does not close, or D0-style sanity fails: the E arms' X–A profile shows a vent-centred gradient with \|z\| > 3, or the p_x = 0 / G₁ = 0 nesting smoke is not bit-identical. | Stop and debug. Nothing is interpreted. |
| 2 | **A and F both store** | **Accept ADR-0023 with arm A**, the smaller change that nests v0.3. Spec v0.4. Next: Track B on v0.4 (exp-013 candidate). |
| 3 | **Only F stores** | **Accept ADR-0023 with arm F.** Spec v0.4, re-labelled kinetics (ADR-0023 oracle note 1). Next: Track B on v0.4. |
| 4 | **Only A stores** | Not expected, because F's barriers are ≥ A's. Treat as a pipeline error: debug once (Deviations). If it is confirmed, accept with arm A and record it. |
| 5 | **Neither stores** | **Reject ADR-0023.** Record option D: v0.3, "drive without storage", is where this law set stops. STRATEGY turns to the §3.5 prior review. |

## Hypothesis (predictions)
Break attempts on a given X–A bond come at about 35 per τ (20–50; ADR-0023 R4). C atoms move in and out of r_cat on about a 1 τ timescale, so the hazard averages over the Poisson number n of C atoms within r_cat of the bond, with mean μ = f_C · 0.4 · π · r_cat².

**Arm A** (barrier max(0, 13 − 3n)):

| Set | f_C | μ | hazard | lifetime | S(100) |
|---|---|---|---|---|---|
| decisive | 0.04 | 0.20 | 35·Σ_n P(n)·e^{−max(0, 13−3n)} ≈ 0.0023/τ | ≈ 430 τ | ≈ 0.79 |
| crowd | 0.20 | 1.0 | ≈ 0.37/τ, dominated by rare n ≥ 4 crowds | ≈ 3 τ | ≈ 0 |

**Arm F** (barrier 13 − 3·min(n, 1)):

| Set | hazard | lifetime |
|---|---|---|
| decisive | 35·[0.18·e^{−10} + 0.82·e^{−13}] ≈ 3.5e-4/τ | ≈ 2900 τ |
| crowd | | ≈ 1000 τ |

**Excess.**
- Far-zone coupled X–A Forms in exp-012b were about 1e-5 to 4e-5 per atom per τ.
- With a lifetime of 400–3000 τ, the standing stock is about 0.004–0.1 per atom. The G₁ = 0 stock is the T = 1 equilibrium, and its D − E far excess in exp-012b was null.
- Prediction: Δ is well above the floor for both arms in the decisive set.

**Prediction: row 2**, both store, at about 60%. Row 3 at about 25%: if the hazard is less annealed than assumed, i.e. C crowds persist around a bond, A leaks more. Row 5 at about 15%: if far-zone coupled formation is much slower than assumed.

The crowd set, which is descriptive, should show A failing and F storing. That is the leak ADR-0023 R1 predicts.

## Setup
**Chemistry (Track A, designed; label "exp-012e storage").** K = 3, all valence 1, N = 10,000. It is exp-012b's chemistry with a lock on X–A, and C fractions set by catalyst exposure.

| Type | Role | Decisive set | Crowd set (descriptive) | E* (kT₀) |
|---|---|---|---|---|
| X | carrier | 0.40 | 0.40 | 5 |
| A | acceptor | 0.56 | 0.40 | 20 (effectively never excited) |
| C | catalyst | 0.04 | 0.20 | 20 |

- **Decisive f_C = 0.04.** The Poisson P(n ≥ 2) at μ = 0.2 is 0.018. That equals the median over the 8 exp-012c chemistries of the far-zone fraction of bonded pairs with Λ ≥ 2κ₀ (exp-012d: 0.005, 0.006, 0.009, 0.009, 0.027, 0.029, 0.065, 0.081 → median 0.018). So the catalyst crowding X–A sees matches the median Track B bond. The fraction is matched to measured data, not tuned to an outcome. The crowd set is exp-012b's own 20%.
- **ε:** all 0 (a gas).
- **B:** B_XA = +3, endergonic, the stored product. Every other pair +4. E*_X = 5 ≥ B_XA (ADR-0023 R2).
- **λ:** λ_C(X, A) = 3 = κ₀; all others 0. A single C is the most one catalyst can do, so A and F differ only where n ≥ 2.
- **ΔG table** (Track A sets ΔG directly; ADR-0023 oracle note 2): ΔG_XA = 9 in the locked arms, 0 elsewhere. G₁ = 0 twins use an all-zero table.
- **World:** as exp-012b. L = 158.11σ, density 0.4, Δt = 0.001, k_att = 100/τ, p_x = 0.1, 4 vents with R_v = 8 at the quarter points, G_x = 10, G₀/G₀ₛ/κ₀ at the §9 values.
- **Arms** per set: lock {G₁ = 0, 9} × catalysis {A, F} × drive {D: T_v = 3, E: T_v = 1}.
  - Decisive set: run seeds 1 and 2, giving 16 runs.
  - Crowd set: run seed 1 only, giving 8 runs.
  - **E* < B control** (R2): B_XA = +6, decisive set, arm F, G₁ = 9, D and E, seed 1, giving 2 runs.
  - **Total: 26 runs.**
- **Start and length.**
  - Start as in exp-012b: the oracle `initial_state`, all ground, no bonds.
  - Total 3000 τ. The late window [1500, 3000] τ is the decision window, with 15 blocks of 100 τ per run.
- **Snapshots** (bonds and positions):
  - every 10 τ over [1500, 3000] τ, for S(100) and the stock;
  - every 1 τ over [2900, 3000] τ, descriptive, to resolve short lifetimes in the crowd set.
- **Far zone:** the bond midpoint at d ≥ ℓ_S = 4.7σ from the vent edge (exp-012c zone function). It is evaluated at the earlier snapshot of each pair.

## Compute budget
- 26 runs × 3 M steps = 78 M steps. The engine throughput with the lock on will be measured by the port, and is assumed to be about 2000 steps/s per job, 4 jobs. That gives about 2.7 h.
- If the measured throughput makes this exceed 4 h: drop the crowd set to its arm A/F × G₁ = 9 D/E runs (4 runs), and record the reduction as a deviation before running.
- Analysis takes minutes on the CPU.

## Pilot and stopping rule
**Pilot:** decisive set, seed 1, arms A and F, G₁ = 9, D only, the first 500 τ (part of the main runs, continued afterwards). Reported:
- the far-zone coupled X–A Form count;
- the X–A stock against d;
- the excited fraction of X in the bulk;
- that snapshot bond tracking works.

**Stop** if there are zero far-zone coupled X–A Forms in either pilot run. In that case the design cannot test storage at this f_C. Redesign with an Ember review, keeping f_C matched to data. Nothing about storage is concluded from the pilot.

## Measurements
- **S_k(100 τ):** over all snapshot pairs (t, t + 100 τ) in the late window, the fraction of far-zone X–A bonds at t (by atom pair) still bonded at t + 100. It is pooled over seeds. The CI comes from a block bootstrap: 100 τ blocks by the start t, resampling (seed, block), 10,000 replicates, PCG64(12025).
- **Stock:** far-zone X–A bonds per X atom per snapshot, block means for D and E, and the profile against d.
- **Δ_k:** as defined in "Outcome → action", with paired blocks. Block i of X_k(9) is paired with block i of X_k(0) within a seed. df = 15·seeds − 1.
- **Descriptive:**
  - the S(Δ) curve, Δ = 10–1000 τ, and the 1 τ-resolution survival for Δ = 1–50 τ;
  - Λ at every tracked far X–A bond (R1);
  - lifetime against Λ;
  - the excited fraction of X against d;
  - coupled versus ordinary X–A formation counts;
  - the E* < B control's S(100) and Δ;
  - the crowd set's S(100) and Δ per arm;
  - the arm-F-at-G₁ = 0 effect on unlocked kinetics (oracle note 1): the X–X and X–C bond counts in F(0) against A(0).
- **Outputs:** `result.json`, `media/survival.png`, `media/stock_profile.png`, `media/lifetime_vs_lambda.png`, `pilot-diagnostics.json`.

## Pass / fail thresholds
The rows above. Persistence needs S(100) ≥ 0.5 with CI_lo ≥ 0.4. The excess needs the 0.05 relative floor and z ≥ 3. The check in row 1 uses |z| > 3.

## Implementation notes (pre-run; no experiment data seen)
**Tool:** `engine/tools/exp012e.py`, selftest 60/60 (64 before D1 removed 4 export checks). Exports are in runs/exp-012e-exports/.

**Smoke:**
- (a) At 20 τ, lock off is bit-identical to lock on at G₁ = 0 with arm A: positions, bonds, e, all snapshots and rxn_hist.
- (b) The locked run's ledger closes exactly. Far plain X–A Forms drop from 7342 at G₁ = 0 to 2 at G₁ = 9, while X–X Forms are not suppressed.
- (d) A run continued from a 10 τ final state is bit-identical to an unbroken 20 τ run.
- (c) Throughput with 4 concurrent jobs: 1350–1390 steps/s per job, 5200–5450 in aggregate. 26 runs would take 4.0–4.2 h.

**Resolved ambiguities** (the full list is in the tool's docstrings):
1. The pilot runs are separate 0–500 τ directories. The main runs continue them from the pilot's final state.
2. Snapshots come from one run at a 1 τ interval, with live pruning to the keep set (241 per main run).
3. S_k is pooled as Σ survivors / Σ bonds over 30 (seed, window) units.
4. Stock = far X–A (by midpoint) / far X (by position). Blocks are (t0, t0 + 100], following exp-012c's end-labelled rule. z ≥ +3 with the sign kept.
5. The row 1 gradient check: for each decisive E condition, X–A per X near (d < ℓ_S) minus far, as paired blocks, then t → z. Any |z| > 3 gives row 1; there is no multiplicity correction.
6. R2a drift = (last 500 τ − first 500 τ) / mean of the E, G₁ = 9 stock.
7. R2b uses the gross coupled X–A Forms per far X per τ, from `xpair` in rxn_hist (far bins by bin centre, r ≥ 14.4σ). Births = coupled + plain + Swap-gained. The flag applies to the adopted arm.
8. The control and the reduced crowd set have no G₁ = 0 twin, so their excess is D − E at G₁ = 9 (df 14). It is descriptive.
9. KM births are taken from the 1 τ snapshots in [2900, 3000] τ, censored at 3000 τ.

## Pre-run amendments (prereg review; added before any run)
- **R1. Continuity and independence.**
  - A bond counts as surviving a window only if it is present, with the same atom pair, at **every** 10 τ snapshot from t to t + 100 τ.
  - The primary S(100) uses **non-overlapping** windows starting at t = 1500, 1600, …, 2900 τ: 15 per run, 30 per arm in the decisive set.
  - The bootstrap resamples those (seed, window) units. Overlapping windows are used only for the descriptive S(Δ) curve.
- **R2. Bias of Δ and the vent confound.**
  - (a) Report the time course of the E arm's far X–A stock at G₁ = 9 over [1500, 3000] τ. If it drifts by more than 10%, the lock's E arm is still filling and Δ is overestimated. Report Δ from the last 500 τ alongside as a lower-bias value.
  - (b) **Carrier attribution.** Measure the far-zone coupled X–A formation flux, the coupled Forms of X–A at d ≥ ℓ_S per X per τ in D, with a block CI. Report the coupled fraction of far X–A births.
  - If a row 2 or 3 "stores" holds but the far coupled flux CI includes 0, the result is flagged **"stores, but carrier delivery not shown (thermally formed at the vents and exported)"**. The row and the ADR decision still stand, because storage by any drive-made route is what the law is for. The flag goes into the ADR outcome.
- **R3. Absolute floor.**
  - "Per X atom" means per X atom in the far zone at that snapshot, which is about 3400 of the 4000.
  - Δ_k must also be ≥ **1e-3 per far X atom**, about 3 stored bonds. That is in addition to the 5% relative floor, where the baseline is always the same arm k at G₁ = 0.
  - Correction made before running: the first draft of this amendment said 1e-4, which is about 0.3 bonds and meaningless.
- **R4. Sampling bias, documented.** S on the stock is length-biased: long-lived bonds are over-represented. It overestimates the survival of a newly born bond, which is conservative against a false "fails" and anti-conservative for "stores". As an unbiased descriptive check, report the survival of bonds **born** inside the 1 τ-resolution window [2900, 3000] τ, with a KM estimate censored at 3000 τ.
- **R5 (modified). Zone migration.**
  - The review proposed counting a bond that leaves the far zone as lost. That is not adopted for the primary statistic.
  - Persistence is a property of the bond, not of where it is. A stored X–A diffuses about 16σ in 100 τ, so the proposed rule would count transport as decay and could fail a real store.
  - The primary S therefore conditions on the far zone at t only. Survival conditioned on the bond staying far at every snapshot is reported descriptively, as the review suggested.
- **R6. Closing the f_C loop.** In the Result, report the measured distribution of n (C atoms within r_cat) and of Λ at far X–A bonds in the decisive set, against the Poisson μ = 0.20 and the target P(Λ ≥ 2κ₀) = 0.018. Note any tail heavier than Poisson.

## Deviations (added after running; never edit the sections above)

- **D1 (2026-12-20 11:29). The preregistered budget fallback is applied before any run.** The measured 4-job throughput projects 26 runs at 4.0–4.2 h, above the 4 h trigger in "Compute budget". As written there, the crowd set is cut to its arm A/F × G₁ = 9 × D/E runs: 4 instead of 8, 22 runs in total, projected 3.4–3.5 h. The crowd set is descriptive, so no decision input changes. Without its G₁ = 0 twins, the crowd excess is reported as D − E at G₁ = 9.

- **D2 (2026-12-20, post-run; review R1). Analyzer label only.** The control's `expected` string in result.json said "S(100) ≈ 0.01". That value is oracle M9's catalysed case (|N_b| = 1, Λ̂ = κ₀). The label now quotes ADR-0023 R2's own range, 44–2200 τ, i.e. S(100) ∈ [0.10, 0.96]. No computation changed; the analysis was re-run and the decision fields are identical. The analysis git commit in result.json is a78ebff plus this label edit, which is committed with the Result.

## Result
**Row 2: A and F both store. Accept ADR-0023 with arm A** (as preregistered). Spec v0.4. Next: Track B on v0.4 (exp-013 candidate).
- Analysis: `engine/tools/exp012e.py analyze` → result.json, media/. Ember result review: docs/reviews/2026-12-20-exp-012e-result.md, **accept row 2 with changes**. R1–R4 are applied.
- 22/22 runs completed with no failures.

**Row 1 checks: pass.** The ledger closes exactly in every run (progress ledger error 0, all ledger CSV rows ok, nominal closure |diff| = 0). The near/far gradient in the E conditions gives |z| < 3; this check covers the E arms only, as preregistered. The smoke nesting is bit-identical.

**Decisive set** (30 (seed, window) units per arm):

| | Arm A | Arm F | Threshold |
|---|---|---|---|
| S(100) | **0.813** [0.806, 0.820] (n = 7114) | **0.859** [0.851, 0.868] (n = 8413) | ≥ 0.5, CI_lo ≥ 0.4 |
| S(100), stayed far (R5, descriptive) | 0.750 | 0.793 | |
| Stock per far X: D0 / E0 / D9 / E9 | 0.0355 / 0.0351 / 0.0654 / 0.0338 | 0.0358 / 0.0351 / 0.0773 / 0.0267 | |
| Δ_k (difference of differences) | **0.0312**, z 11.3 | **0.0500**, z 12.2 | ≥ 0.0018 (5% rel.), ≥ 1e-3, z ≥ 3 |
| Δ_k, last 500 τ (R2a) | 0.0295, z 6.1 | 0.0496, z 6.4 | |
| E9 drift over [1500, 3000] (R2a) | +12.7% | +21.2% | > 10% is flagged |
| Far coupled X–A flux, D9 (R2b) | 5.6e-5 [5.1, 6.2]e-5 | 6.1e-5 [5.6, 6.6]e-5 | CI excludes 0 |
| Coupled share of far X–A births, D9 | 0.49 | 0.69 | |
| KM survival of births at 100 τ (R4) | 0.80 (64 births, 9 events) | 0.84 (48 births, 3 events) | |

- **R2a flag.** The undriven locked stock (E, G₁ = 9) is still relaxing over the late window, so the full-window Δ is slightly biased up. The last-500 τ Δ, the lower-bias value, passes for both arms. In A, E9 relaxes towards the unlocked equilibrium (≈ 0.035). In F it is still below it, because F slows formation more.
- **R2b.** Carrier delivery is shown, so there is no flag. The absolute coupled flux is about the same at G₁ = 0 (5.3e-5 in A) as at G₁ = 9. The lock does not make the carrier deliver more; it makes the delivered product persist.
- **Stock profile** (media/stock_profile.png): at G₁ = 0 the vent-made X–A excess falls to equilibrium within about 2σ of the vent edge. At G₁ = 9 it extends more than 40σ into the far bulk, at about 1.6–2× the equilibrium stock.
- **R6 census.** The catalyst count at far X–A bonds (D9) has mean n = 0.156 (A) and 0.159 (F), against Poisson μ = 0.201. P(n ≥ 2) is 0.0095 (A) and 0.0099 (F), against Poisson 0.0177 and the 0.018 target: a tail lighter than Poisson, at 0.54–0.56×. The census at random far positions matches Poisson (P(n ≥ 2) = 0.016).
  - So bonds in crowds are selected out, and the hazard model is conservative.
  - S(100) does not depend on n at t: A gives 0.82 / 0.79 / 0.81 for n = 0 / 1 / 2, and F gives 0.86 / 0.86 / 0.83. This fits the annealed-hazard assumption, since catalysts move in and out of r_cat quickly.
- **Arm-F effect at G₁ = 0** (oracle note 1): all bond-count differences F0 − A0 have |z| < 1.2 in D, so the effect is null and the 2×2 subtraction is clean.

**Descriptive sets.** These have no G₁ = 0 twin (D1), so their excess is D − E at G₁ = 9 with df 14, not the difference of differences.

| | S(100) | D − E at G₁ = 9 | Prediction |
|---|---|---|---|
| Crowd, arm A (f_C = 0.20) | **0.058** [0.046, 0.072] | — | ≈ 0 (lifetime ≈ 3 τ): hit |
| Crowd, arm F | **0.671** [0.651, 0.690] | — | stores (≈ 1000 τ, S ≈ 0.9): hit, lower than the naive value |
| E* < B control (B_XA = 6, arm F) | **0.632** [0.595, 0.667] | 0.0085, z 6.9 | see below |

- **The crowd set confirms ADR-0023 R1.** In a catalyst crowd, arm A's lock is bypassed: there are 12,154 far plain X–A Forms against 516 coupled. Arm F holds.
- **The control does not show what ADR-0023 R2's heading said** ("does not store"), but it does show what R2's own arithmetic says.
  - Lifetime is e^{G_x − Λ̂}/(10–25): about 900–2200 τ with no catalyst near, and 44–110 τ next to one. Averaging over the far census gives S(100) ≈ 0.7. Measured: 0.63.
  - The control's standing excess is about 6× below the E* ≥ B arm F, and its far X–A traffic is almost all coupled Forms and Breaks (161 against 171).
  - The ADR text is corrected (review R2). It does not affect the row.

**Scorecard.**

| Prediction | Observed | |
|---|---|---|
| Row 2 (60%), row 3 (25%), row 5 (15%) | row 2 | hit (the mode) |
| Decisive A: S(100) ≈ 0.79, lifetime ≈ 430 τ | 0.813 | hit |
| Decisive F: lifetime ≈ 2900 τ (S ≈ 0.97) | 0.859 (lifetime ≈ 660 τ) | passes; the lifetime is about 4× shorter than predicted |
| Δ well above the floor for both arms | 17× and 28× the floor | hit |
| Crowd: A fails, F stores | 0.058 / 0.671 | hit |
| Control (E* < B): "does not store" | 0.632 | miss, against the ADR R2 heading; consistent with R2's own lifetime range. The heading was wrong. |

- **Why F falls short of its predicted lifetime (descriptive):**
  - The F prediction used only the plain-Break hazard. It left out the coupled-Break route, which here is uphill by E* − B = 2 over G_x − Λ̂ (about e^{−12} per attempt at Λ̂ = 0).
  - It also left out Swap at 12 − ⟨Λ⟩.
  - Both shorten the lifetime. No re-analysis was done.

