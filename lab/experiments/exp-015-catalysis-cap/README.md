# exp-015: Does capping crowd catalysis (ADR-0025, arm F) let self-catalysed pairs store?

- **Status:** **done 2026-12-21, row 3.** 3 of 6 store and all replicate. Result review: docs/reviews/2026-12-21-exp-015-result.md (agree with changes). Preregistered 2026-12-21. Ember prereg review: docs/reviews/2026-12-21-exp-015.md, **agree with fixes** F1–F8. They are applied as amendment A1 below, before any run.
- **Spec:** the new arms are **v0.6-draft-FL**: v0.4 kinetic locks with arm F, Λ_eff = min(Λ, κ₀), plus light (ADR-0024 flag, T_L = 3). The A arms are v0.5-draft (exp-014). **Track:** B (drawn).
- **Builds on:**
  - exp-014 (row 5; result review R1–R5);
  - ADR-0025 and its review (docs/reviews/2026-12-21-adr-0025.md, R1–R7);
  - ADR-0023 (arms A and F, known limit R1).

## Question
In drawn chemistries whose storage-capable pair is catalysed by its own atom types, does arm F restore a standing far-zone lock stock that arm A lacks?

## Decision informed
- Accept or reject ADR-0025's arm F, gate (i).
- Whether the first drawn feedback loop (self-catalysis plus storage) is available for organisation studies, or whether the drive route goes to a written-up Track B map.

## Chemistries
- **Self-catalysed set.** Every seed in 1000–1119 (those with exp-003 start states) that has a storage-capable pair (exp-013 screen rule) whose own types catalyse it: λ_self = max(λ_a(a, b), λ_b(a, b)) ≥ 1.5.
  - The set is **1007, 1016, 1029, 1043, 1062, 1099**. No other selection.
  - Primary pair: the self-catalysed storage pair with the largest B (exp-013 rule), restricted to self-catalysed pairs:

| Chem | Pair | λ_self | B | Partner saturation (start state) | Pair bonds at start |
|---|---|---|---|---|---|
| 1007 | (0, 1) | 2.34 | 2.40 | type 1: 0.79 | 13 |
| 1016 | (0, 5) | 2.89 | 3.99 | type 0: 0.48 | 0 |
| 1029 | (2, 6) | 2.96 | 3.18 | type 6: 0.76 | 1 |
| 1043 | (0, 1) | 2.71 | 3.18 | type 0: 0.80 | 2 |
| 1062 | (1, 1) | 2.44 | 2.28 | type 1: 0.97 | 0 |
| 1099 | (1, 4) | 2.44 | 1.91 | type 1: 0.78 | 42 |

- Every self-catalysed chemistry has a saturated partner (0.48–0.97). This confound cannot be removed in the available set (ADR-0025 R1/R5) and is reported with the result.
- **Positive control:** 1034, pair (6, 6), λ_self 0.51. It stores under A (exp-014), and F must not destroy that.

## Setup
- Identical to exp-014 (N = 10⁴, 4 vents T_v = 3, light T_L = 3, 3000 τ from the exp-003 D final state, run seed 1, late window [1500, 3000] τ in 15 blocks of 100 τ, far zone d ≥ 4.7σ). The only exception is the lock arm.
- **Arms per chemistry:**

| Arm | Lock arm | G₁ | Source |
|---|---|---|---|
| F9 | F | 9 | new |
| F0 | F | 0 | new |
| A9 | A | 9 | exp-014 L9 for 1007, 1016, 1029, 1034; new for 1043, 1062, 1099 (same exp-014 code path) |
| A0 | A | 0 | exp-014 L0 likewise |

- At G₁ = 0 the lock is zero, but F still caps Λ. F0 is therefore the F-kinetics twin without a lock, and the double difference isolates the lock-attributable effect of F from F's slowdown of unlocked pairs in crowds (ADR-0023 consequence 1).
- **Run count.** 14 F runs + 6 new A runs = 20 runs, about 5 h at 4 jobs.
- **Why over 4 h:** the self-catalysed set is the whole available population, and three chemistries need their own A arms.

## Pilot and stopping rule
- **Pilot:** 1007 and 1099, F9 and F0 (4 runs, about 1 h). These are the two self-catalysed chemistries with pair bonds present at the start.
- **Stop** if far primary-pair S(100) in F9 (exp-013 definition) is ≤ 0.15 in **both**. The mechanism is then falsified: capping the crowd does not make these bonds persist.
  - Next step: record "storage and self-catalysis exclude each other for a reason other than crowd catalysis (candidate: saturation)", reject ADR-0025, and go to the Track B write-up.
- The pilot reports power (min detectable Δ at z = 3.5, from the AR(1) block SE) and the F vs A S(100). It does not compute Δ.

## Measurements
Per chemistry s, primary pair (a, b), scarce type = the less abundant of a and b:
- **Primary:** Δ_s = [F9 − F0] − [A9 − A0], with each term the far primary-pair bonds per far scarce atom, block-paired over the 15 late blocks. The SE is AR(1)-corrected, as in exp-013/014.
- **Persistence:** far primary-pair S(100) per arm.
- **Λ census per arm:** §6.3 sum Λ, F's Λ_eff, and the max-catalyst Λ̂ at far primary-pair bond instances (ADR-0025 R3).
- **Channels:** plain, coupled and Swap births and losses of far primary-pair bonds.
- **Within-chemistry stratification:** survival over 10 τ and 30 τ by Λ bin (as in ADR-0025), F9 against A9.
- **Descriptive:**
  - partner valence saturation (far, late);
  - far excited fraction;
  - ledgers (including Q_light);
  - the exp-014 organisation metrics O1–O3 (decision versions), [F9 − A9].

## Outcome → action
**Stores** (per chemistry) requires all of:
- Δ_s ≥ 5% of the A0 stock per atom;
- z ≥ 3.5;
- the last-500 τ Δ has the same sign and is at least half the full-window Δ.

The 10-bond floor (Δ_s × far scarce atoms) is reported for every chemistry. It decides only where the A0 far scarce count is ≥ 500 (R4: the sparse pairs are judged per atom).

Rows are applied in order; the first that matches decides.

| Row | Condition | Action |
|---|---|---|
| 1 | **Check fails:** a ledger does not close; the F/A smoke differs where it must be identical; the control 1034 loses storage under F (Δ_1034 < 0 with z ≤ −3.5, or F9 S(100) < 0.3) | Stop and debug or diagnose. Nothing is interpreted. |
| 2 | Pilot stop rule fired | Reject ADR-0025 (mechanism falsified). Write up the Track B map. |
| 3 | ≥ 3 of 6 store | **Accept arm F with light as the background** (gate i). Record the stores and their S(100). Next: (1) the no-light F gate (is F needed without light?), value-checked; (2) an organisation study on the storing self-catalysed chemistries; (3) day/night. |
| 4 | 1–2 of 6 store | Not accepted. Report per chemistry with saturation. If every storer is among the less saturated, record "saturation, not catalysis, limits" and go to the write-up. |
| 5 | 0 of 6 store, pilot passed | Reject ADR-0025: F makes bonds persist but no stock forms (supply- or saturation-limited). Write-up. |

## Hypothesis (predictions, before any run)
- **Pilot passes** (F9 S(100) > 0.15 in at least one): about 75%. In 1007, survival at Λ < 3 is 0.56–0.75 per 10 τ, and F holds every bond at Λ_eff ≤ 3.
- **Main outcome:** row 3 about 25%, row 4 about 40%, row 5 about 15%, row 2 about 20%. Saturation and sparsity (1016, 1062) make ≥ 3 of 6 hard.
- **Control:** 1034 keeps storage under F (> 90%). Its Λ is mostly < κ₀, so F barely touches it.

## Compute budget
- Pilot: 4 runs, about 1 h.
- Main: 16 runs, about 4 h.
- Total: about 5 h (reason above).

## Pre-run amendment A1 (prereg review F1–F8; added before any run)
A1 overrides the sections above where they differ.

- **F1. Replicate.** A chemistry counts as storing only if a **run-seed-2 four-arm replicate** confirms it:
  - F9, F0, A9 and A0 at seed 2, from the same start state, at the F arms' commit;
  - Δ is computed within seed 2;
  - it must clear the 5% relative floor, plus the 10-bond floor where the seed-2 A0 far scarce count is ≥ 500, with the same sign. No z is required.
  - Cost: about 1 h per storer.
- **F2/F5. Stores**, in full, requires all of:
  1. Δ_s ≥ 5% of the A0 stock per atom;
  2. z ≥ 3.5;
  3. the last-500 τ Δ has the same sign, is ≥ half the full Δ, **and** clears 5% of the A0 stock;
  4. where the A0 far scarce count is ≥ 500, the full **and** last-500 Δ also clear 10 bonds.

  Where the count is < 500, items 1–3 decide, and the bond floor is reported descriptively.
- **F3. Pilot anchor.** The 0.15 threshold sits between A's far S(100) in 1007 (0.06 in exp-014 L9) and arm F's 0.67 in the exp-012e 20%-catalyst crowd.
  - S(100) uses the exp-013 definition (far primary-pair bonds, lag 100 τ).
  - The pilot also reports the A9 Λ census: the fraction of instances with Λ > κ₀. If it is < 5% in both pilot chemistries, F cannot differ from A there. The pilot is then uninformative, and is reported as such rather than counted as falsification.
- **F4. Reuse smoke.**
  - A 20 τ arm-A run, light on, at G₁ = 9 and at G₁ = 0, from the exp-014 export, seed and counters, at the current commit. It must reproduce exp-014's ledger rows bit for bit.
  - Recorded with it: the exp-014 L-arm commits (dfaa63e for 1007, 83d3feb for 1016, 1029 and 1034; no engine or tool change between them) and the F arms' commit.
  - If it fails, all A arms are rerun at the F commit.
- **F6. Row-1 tolerances.** These are exp-014's:
  - nominal ledger closure ≤ 2e-11 kT, and Q_light equal to the summed Flip heat (|diff| = 0);
  - F0 against A0 at G₁ = 0 on the smoke: identical up to the first step where a capped Λ occurs (or bit-identical if none occurs), checked on config, bonds, e and event totals;
  - the L0-style dilute excited-fraction check on F0's final snapshot (far unbonded atoms, n ≥ 100, |f − p*| ≤ max(0.03, 3·SE); gross > 0.1 → row 1).
- **F7. F slowdown, descriptive.** Report [F0 − A0] in far bonds (all pairs) and in primary stock.
- **F8. Reporting.**
  - Pilot: min detectable Δ at z = 3.5 from the AR(1) block SE; F against A S(100); Λ census means.
  - Main: per-arm far scarce counts; absolute far primary bonds; the census of sum Λ, Λ_eff and max Λ̂; the within-chemistry survival-by-Λ table, F9 against A9, at 10 τ and 30 τ.
- **Budget.** It grows by about 1 h per storer for F1.

## Pre-run amendment A2 (tool build and smoke findings; added before any run)
Tool: `engine/tools/exp015.py` at 0699151. Selftest: 98/98. Smoke: `smoke.json`, pass.

- **F4 reuse holds.** At the current commit, 20 τ A9 and A0 runs of 1007 reproduce exp-014-c1007-L9/L0 bit for bit: 21 ledger rows × 9 columns and 21 metrics rows × 29 columns. The exp-014 A arms are therefore reused.
- **F6 bit-identity of F0 vs A0 is not achievable.** Catalyst crowds with Λ > κ₀ exist from step 1 (max Λ 11.8 in 1007, 15.6 in 1034), so the two diverge at step 1. Replacement check, all passing:
  - positions are identical at the first step;
  - every differing bond group (11 in 1007; 20 in 1034) contains a pair with Λ > κ₀;
  - control: F0 with the cap at κ₀ = 1e30 is bit-identical to A0 over 200 steps (positions, bonds, e, event totals).
- **Other smoke results.** The light ledger closes under F (3.6e-12 and 5.5e-12 kT; Q_light |diff| = 0). F9 is deterministic over two concurrent runs.
- **Spec label.** F runs carry `export_spec_version` = v0.6-draft-FL and `kinetic_lock.arm` = F. The engine's own run label stays v0.5-draft; relabelling it would be an engine change for a later ADR (B1).
- **Tool readings (B7, B8, B11).**
  - 1099 has no A arms at pilot time, so its pilot Λ > κ₀ fraction comes from the F9 census and is flagged as a proxy.
  - Survival counts the same pair bonded at t + lag, with no continuity requirement.
  - "Less saturated" in row 4 means below the median start-state saturation, 0.785.
  - An S(100) of None counts as ≤ 0.15.

## Deviations

### Pilot record (2026-12-21, run 06:15–07:08 at a9f9142; analysed 07:16)

- 4/4 runs (1007 and 1099, F9/F0). Ledgers pass the A1 tolerances: closure ≤ 3.6e-12 kT, Q_light diff 0, and the F0 dilute check passes on every tested type.
- Stop rule: **not met.** Far primary-pair S(100) in F9 is 0.47 for 1007 (CI 0.44–0.50) and 0.09 for 1099 (CI 0.07–0.11). It needed to be ≤ 0.15 in both to fire.
- Not uninformative either. The share of instances with Λ > κ₀ is 0.39 for 1007 (from A9) and 0.28 for 1099 (F9 proxy, B7); both are well above 5%.
- Verdict: **continue with the main set unchanged.** The main set was launched at 07:16:39, git 3f460ad, with A reuse on.
- Descriptive only (not the test), far primary-pair bonds over the late window:

  | Chem | F9 | F0 | A9 | A0 |
  |---|---|---|---|---|
  | 1007 | 52.6 | 8.9 | 13.5 | 8.8 |
  | 1099 | 41.2 | 29.1 | n/a | n/a |

  The minimum detectable Δ at z = 3.5 is 11.8 bonds for 1007 and 9.4 bonds for 1099. For 1099 that figure uses the √2 approximation (B7).
- S(100) in 1007 is 0.47 under F9 against 0.06 under A9. That is the predicted direction for the mechanism, but it is not a decision, because the row is decided on the main set.

### Main set, seed 1 (analysed 2026-12-21 10:33 at c74e243; provisional, so no row yet)

- Row-1 checks pass: smoke, ledgers, configs, snapshots and the F0 dilute check for all 7 chemistries.
- The 1034 control holds: Δ +0.055 (z 5.9), F9 S(100) 0.70.
- Far primary-pair bonds over the late window. Δ is in bonds at n_sc(A0); z is AR(1)-corrected.

| Chem | F9 | F0 | A9 | A0 | Δ (bonds) | z | Last 500 Δ | S(100) F9 / A9 | Stores (seed 1) |
|---|---|---|---|---|---|---|---|---|---|
| 1007 | 52.6 | 8.9 | 13.5 | 8.8 | +39.2 | 3.57 | +45.4 | 0.47 / 0.06 | yes |
| 1016 | 18.3 | 0.5 | 1.4 | 0.4 | +16.8 | 7.28 | +17.0 | 0.11 / 0.00 | yes |
| 1029 | 5.4 | 0.5 | 0.6 | 0.4 | +4.6 | 5.10 | +4.8 | 0.26 / 0.00 | no (fails both bond floors; passes z and the relative floor) |
| 1043 | 33.1 | 2.1 | 12.4 | 2.0 | +20.5 | 5.62 | +18.9 | 0.33 / 0.10 | yes |
| 1062 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.44 | 0.0 | 0 / 0 | no (essentially no pair bonds; census n 2–9) |
| 1099 | 41.2 | 29.1 | 32.7 | 29.3 | +8.6 | 1.95 | +11.4 | 0.09 / 0.00 | no (fails z and the full bond floor) |
| 1034 (control) | 171.2 | 35.8 | 87.4 | 36.7 | +81.5 | 5.93 | +78.6 | 0.70 / 0.55 | yes |

- Seed-1 storers: 1007, 1016 and 1043, 3 of 6. If all three replicate, that is provisionally row 3.
- Per A1 (F1), the seed-2 four-arm replicates for 1007, 1016 and 1043 were launched at 10:34:09, git c74e243 (12 runs). The row is decided after they finish.

### Seed-2 replicates (12/12 runs, launched 10:34 at c74e243; analysed 13:27)

| Chem | Δ seed 2 (bonds) | Same sign | Rel. floor | Bond floor | S(100) F9 / A9 seed 2 | Confirms |
|---|---|---|---|---|---|---|
| 1007 | +41.8 | yes | yes | yes | 0.48 / 0.06 | yes |
| 1016 | +16.3 | yes | yes | yes | 0.12 / 0.00 | yes |
| 1043 | +19.3 | yes | yes | yes | 0.32 / 0.10 | yes |

All replicate ledgers pass.

## Result (2026-12-21, analysis at c74e243; result.json)

**Row 3 (review: agree with changes): 3 of 6 self-catalysed chemistries store under arm F, and all 3 replicate.** Per the outcome table: accept arm F with light as the background (gate i). Next: (1) the no-light F gate, value-checked; (2) an organisation study on the storing chemistries; (3) day/night.

### Interpretation (after review; docs/reviews/2026-12-21-exp-015-result.md)
- **Capping crowd catalysis at one catalyst's worth lets self-catalysed pairs store.** Under arm A they did not.
  - 3 of 6 drawn self-catalysed chemistries store, and all 3 replicate on an independent seed.
  - The not-self-catalysed control (1034) keeps its storage and roughly doubles it (Δ +81.5 bonds).
- **Mechanism evidence: within-chemistry survival by Λ** (result.json `survival_by_lambda_F9_vs_A9`).
  - Under A9, 1007 survival at 10 τ falls from 0.77 (Λ < 0.5) to 0.02 (Λ ≥ 9). Under F9 it is flat, 0.95 → 0.90.
  - In 1016, survival at 30 τ is 0 in every bin under A9 and about 0.5 under F9.
  - So the same chemistry, at the same saturation, loses bonds where catalysts crowd, and the cap removes that dependence.
- **Storage is weaker than in the control** (R3). F9 S(100) is 1007 0.47, 1016 0.11 and 1043 0.33, against 1034 0.70. In 1016 and 1043, part of the gain is more formation in crowds that now survives, not only longer persistence.

### Caveats
- **F changes kinetics overall (R1).** The far all-pair bond shift F0−A0 is 1007 +99, 1016 −51, 1029 −34, 1043 +9, 1062 +6, 1099 −32 and 1034 +59. The double difference removes this shift from the test statistic, but rates in dense clusters do differ under F (ADR-0025 cost 2).
- **Failure modes (R2).**
  - 1029 fails both bond floors (4.6 / 4.8 bonds) but passes z and the relative floor.
  - 1062 has essentially no pair bonds in any arm.
  - 1099 fails z (1.95) and the full bond floor.
- **Saturation is not decoupled (R5).** Partner saturation is 0.48–0.97 in all six chemistries, and 1062 (0.97) does not store even under F. The result does not show that saturation is irrelevant.
- **Light background only (R6).** This result is under light (v0.6-draft-FL). It says nothing about F without light, and nothing about accepting light; there is no pooling across labels.
- **Organisation (descriptive only; not a decision in this experiment).**
  - In the storers, F9−A9 shows fewer other far bonds per atom (O1: 1007 −0.0039, 1016 −0.0048) and more far bond energy per atom outside the storage pairs (O3: 1007 +0.0099, 1016 +0.0067). The t values are uncorrected.
  - F0−A0 moves the other way in 1007 (O1 +0.0031, O3 −0.0082), so part of this is F's kinetic change.
  - None of it is tested here. It is the starting point for the organisation study, which is confirmatory on seed 2 because seed 1 has now been seen.
- **The "max" wording was not tested (R4, not applied).** The mean Λ_eff − Λ_max is 0.1–0.3 in the storers and 1.37 in 1034, so max is not a negligible variant.
