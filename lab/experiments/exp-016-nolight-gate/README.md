# exp-016: Is light still needed once crowd catalysis is capped? (no-light F gate)

- **Preregistered:** 2026-12-21 (commit before running).
- **Spec:** v0.4 + ADR-0025 arm F, light off, labelled **v0.6-draft-F**; compared with v0.4 (arm A, light off).
- **Track:** B (drawn chemistries).
- **Ember review:** docs/reviews/2026-12-21-exp-016.md (ADR-0020), **agree with fixes** (F1–F6, applied as A2). Result review: docs/reviews/2026-12-21-exp-016-result.md. **Status: done 2026-12-21, row 4.**

## Question
exp-015 showed that, with light on, arm F lets 3 of 6 drawn self-catalysed chemistries store: 1007, 1016 and 1043, all replicated. Does the same happen **without light**, with only the vents driving?

## Decision informed
ADR-0025 R6 and the ADR-0024 status, i.e. which spec becomes v0.6:
- **v0.6 = v0.4 + F**, with light staying an opt-in flag; or
- **v0.6 = v0.4 + F + light**, with light accepted as needed.

STRATEGY "NEXT 2".

## Outcome → action
Rows are applied in order; the first that matches decides.

| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails: a ledger does not close (≤ 2e-11 kT); or F-no-light does not reproduce A-no-light bit for bit with κ₀ = 1e30 | Stop and debug. |
| 2 | All 3 exp-015 storers store without light, each replicated | **v0.6 = v0.4 + F** (one law change). Light stays opt-in, not part of the spec. The organisation study's background becomes F without light. |
| 3 | 1–2 of 3 store without light | **v0.6 = v0.4 + F + light** (light accepted with F, because light is needed for the full effect). Report which ones store. |
| 4 | 0 of 3 store without light | Same action as row 3, with the cleaner reading: "light supplies, F lets it be kept; both are needed". |

Rows 3 and 4 lead to the same action, but row 2 leads to a different one, so the experiment is worth running.

**Scope assumption, stated in advance.** 1029, 1062 and 1099 did not store under F with light. They are scored as non-storers without light and are not run. Light only adds excitation supply, and its effect was positive in 6/6 chemistries in exp-014. "All 3 storers" is therefore the no-light version of exp-015's "≥ 3 of 6" bar.

## Hypothesis
Prediction: **row 3 or 4.** Without light, coupled Forms are supply-limited (exp-013: 1–4% of far atoms energised). F removes lock erosion but adds no supply. Self-catalysis speeds plain Forms equally in both directions, so it cannot build a stock without driven excitations.

## Setup
- **Engine and constants.** GPU engine, N = 10⁴, L = 158.11, Δt = 0.001, 3000 τ, 4 vents (R = 8, T_v = 3), G₀ = 4, κ₀ = 3. Start states from exp-003. Snapshots every 10 τ. All as exp-013/014/015.
- **Chemistries:** the storers 1007, 1016 and 1043.
  - There is no positive control: 1034 did not store without light under A (exp-013), so there is no storage that F could destroy. Correctness rests on the smoke checks.
- **Arms (all light off):**

| Arm | Catalysis | Lock G₁ | Source |
|---|---|---|---|
| N-F9 | F | 9 | new |
| N-F0 | F | 0 | new |
| N-A9 | A | 9 | **reused:** exp-013 D9 for 1007 and 1016; **new** for 1043 |
| N-A0 | A | 0 | **reused:** exp-013 D0 for 1007 and 1016; **new** for 1043 |

- **Run seed** 1 (main), then seed 2 for each storer: all four arms, all new.
- **Reuse check (smoke):**
  - rerun a reused A arm for 200 steps and require bit-identity with the saved run;
  - F with κ₀ = 1e30 must be bit-identical to A over 200 steps;
  - the F ledger must close.

## Compute budget
- **Main:** 6 new F runs plus 2 new A runs for 1043, so 8 runs, about 1.7 h on the GPU at 4 jobs (2 batches).
- **Seed 2:** 4 runs per storer (light-off runs are about 15% faster than light-on).
- **Total:** at most about 4.3 h if all 3 store (3 batches of seed 2). That is only above 4 h in the row-2 case, where the replicates are required by the rule.

## Pilot and stopping rule
- **Pilot:** 1007 N-F9 and N-F0, about 50 min.
- **Stop (go to row 4 without running the rest)** if 1007, the strongest light-on storer, shows N-F9 far primary-pair bonds ≤ N-A9 + 5 and S(100) ≤ 0.15. The other storers are weaker, so if 1007 fails cleanly they cannot all pass.

## Measurements
- The same estimator and rules as exp-015 (A1 included), with light off: Δ_s = [N-F9 − N-F0] − [N-A9 − N-A0].
- The statistic is far primary-pair bonds per far scarce atom, over 15 late blocks of 100 τ (1500–3000 τ), with AR(1)-corrected z.
- Also measured, as in exp-015:
  - S(100) per arm;
  - the Λ census;
  - survival by Λ bin (N-F9 against N-A9);
  - channel counts;
  - far excited fraction.

## Pass / fail thresholds
- **Stores** has exactly the exp-015 meaning:
  - z ≥ 3.5;
  - Δ ≥ 5% of the N-A0 stock per atom;
  - Δ × n_sc ≥ 10 bonds, where n_sc ≥ 500;
  - the last 500 τ has the same sign, is ≥ half the full-window Δ, and clears both floors.
- **Replicate:** the seed-2 four-arm replicate must clear both floors with the same sign; no z is required.

## Deviations (added after running; never edit the sections above)

## Result

<!-- Amendment A2 is placed here, before any run, per review; the sections above are unchanged. -->
## Pre-run amendment A2 (prereg review F1–F6, docs/reviews/2026-12-21-exp-016.md; added before any run)
- **A2.1 (F1).** F's acceptance (ADR-0025, on the exp-015 mechanism) is not at stake in any row. exp-016 decides only whether light becomes part of v0.6.
  - Row 2 (F alone stores) → light stays opt-in.
  - Rows 3 and 4 → light is shown to be needed for storage, so it is accepted with F (ADR-0005 / law 5).
  - Every row reports survival by Λ bin, N-F9 against N-A9. A flat N-F9 curve with low counts reads "the cap works but supply is missing"; a falling one reads "the cap is not enough without light".
- **A2.2 (F2).** 1029, 1062 and 1099 are **UNVERIFIED** non-storers without light, scored as such for the row only.
- **A2.3 (F3, F5): comparability and row-1 checks**, run as a smoke before the pilot.
  - **List and compare** for each reused exp-013 run against the new runs:
    - engine git commit;
    - exp-003 start-state export hash;
    - RNG keying and step counter start;
    - N, L, Δt, vents, T, G₀, κ₀, G_x, E* (f32 equality);
    - run length, late window, far-zone definition, snapshot cadence.
  - Any mismatch other than lock arm, light flag and label means row 1.
  - **200-step bit-identity:**
    - a reused A arm, rerun at the current commit, against the saved run (positions, bonds, e, totals, rxn_hist);
    - F with κ₀ = 1e30 against A, per chemistry.
  - **Ledger closure** ≤ 2e-11 kT.
- **A2.4 (F4).** The pilot stop also requires that the N-A9 Λ > κ₀ fraction for 1007 is ≥ 5%; otherwise the pilot is uninformative and main runs. The pilot record (minimum detectable Δ, S(100), F0−A0 shift) goes into Deviations before main is launched.
- **A2.5 (F5).** The F0−A0 all-far bond shift is reported per chemistry.
- **A2.6 (F6).** Seed 2 runs only for seed-1 storers. The > 4 h total arises only in row 2's replicate case.

## Pre-run amendment A3 (tool build and smoke; added before any run)
- **Tool and tests.** engine/tools/exp016.py is at 22ba26c, built on exp015.py; shared helpers are parameterised and defaults are unchanged.
  - Selftests, rerun by the lead: exp013 142/142, exp014 108/108, exp015 98/98, exp016 56/56.
- **Smoke:** runs/exp-016-smoke/smoke.json, pass.
  - **Reuse.** The 1007 and 1016 D9/D0 runs, rerun at 22ba26c for 25 τ, reproduce the saved exp-013 runs bit for bit: 26 metrics rows and 26 ledger rows, the rxn_hist lines, and E*/ΔG at f32.
  - **Positions, bonds, e and snapshots** are checked through exp-014's c1003 smoke chain (C3).
    - This deviates from A2.3's "200 steps on positions, bonds, e, totals and rxn_hist". The saved exp-013 runs keep rows only every 1000 steps and pruned snapshots, so a 200-step comparison against them is not possible.
  - **Comparability.** All A2.3 items are equal. The only differences are the allowed ones: lock arm and cap, light flag, labels, and engine commit (listed, not counted, because reused runs come from older commits by definition; C4).
  - **F with κ₀ = 1e30 ≡ A** over 200 steps for 1007, 1016 and 1043. F at κ₀ = 3 diverges at step 1, and only at Λ > κ₀ (maximum Λ 11.8, 4.5 and 11.4).
  - **Ledger closure:** at most 3.8e-12 kT.
  - **Determinism:** passes.
- **Labels (C1).** The engine labels light-off F runs v0.4-draft. The v0.6-draft-F label is in the export meta / `export_spec_version`.
- **Pilot rule reading (C6, C7).**
  - "Far primary-pair bonds" is the late-window mean count, and "+5" is in bonds.
  - A missing S(100) counts as ≤ 0.15.
  - The 1007 N-A9 baseline (from the reused runs) is 9.0 bonds, so the stop needs N-F9 ≤ 14.0 bonds and S(100) ≤ 0.15. N-A9's P(Λ > κ₀) is 0.49, above the 5% guard.
- **Runtime.** Light-off runs measured about 1030 steps/s per job, so one run takes about 0.81 h.
  - The pilot is about 0.8 h and main about 1.6 h.
  - If all 3 store, seed 2 adds about 2.4 h, for a total of about 4.9 h.

## Deviations

### Pilot record (run 13:52–14:31 at c564b95; analysed 14:45)
- **Stop rule: not met.** It needs both N-F9 bonds ≤ N-A9 + 5 and S(100) ≤ 0.15.
  - The bonds condition holds: N-F9 is 11.1 against a limit of 14.0.
  - S(100) does not: N-F9 is 0.40 (CI 0.30–0.48), against N-A9 0.02.
  - The guard is informative: N-A9 P(Λ > κ₀) is 0.49.
  - **Verdict: run main unchanged.** Main was launched at about 14:45.
- **Descriptive, 1007 far primary-pair bonds:** N-F9 11.1, N-F0 8.9, N-A9 9.0, N-A0 9.1.
  - So without light the cap makes bonds last (S 0.40, against 0.47 with light), but the stock barely rises (about +2 bonds, against +39 with light).
  - The minimum detectable Δ is 3.4 bonds at z = 3.5.
  - This is the supply-limited pattern the hypothesis predicted; it is not yet the decision.
- The pilot diagnostics report the F0−A0 all-far shift as null for 1007; this is checked in the main analysis (A2.5).

### Session restart (2026-12-21, about 15:30)
- The lead session restarted while main was running. The runner and engine processes were not affected: 6/6 runs finished and none failed.
- An interim analysis of the finished runs went to runs/exp-016-interim at 15:36. It changed nothing in the plan.

## Result (2026-12-21, analysed 16:15 at 6a4a660; result.json)

**Row 4: 0 of 3 store without light.** Row-1 checks pass (closure ≤ 5.0e-12 kT, configs, snapshots, smoke). No seed-1 storers, so seed 2 was not run (A2.6).

Far primary-pair bonds over the late window, light off. The last two columns repeat exp-015 (same estimator, light on) for comparison; they are not pooled.

| Chem | N-F9 | N-F0 | N-A9 | N-A0 | Δ (bonds) | z | Last 500 Δ | S(100) N-F9 / N-A9 | Stores | Δ with light | S(100) F9 with light |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1007 | 11.1 | 8.9 | 9.0 | 9.1 | +2.3 | 2.05 | +1.5 | 0.40 / 0.02 | no | +39.2 | 0.47 |
| 1016 | 1.3 | 0.5 | 0.5 | 0.4 | +0.7 | 1.74 | 0.0 | 0.12 / 0.00 | no | +16.8 | 0.11 |
| 1043 | 4.4 | 2.0 | 2.6 | 2.1 | +1.8 | 1.47 | +1.4 | 0.22 / 0.03 | no | +20.5 | 0.33 |

- All three fail z and both bond floors. 1016 also fails the last-500 rules.
- **Survival over 10 τ by local Λ (A2.1), lowest bin to highest bin:**
  - 1007: N-F9 0.93 → 0.90, N-A9 0.69 → 0.01;
  - 1043: N-F9 0.92 → 0.80 (n 20 in the top bin), N-A9 0.76 → 0.00 (n 5);
  - 1016: N-F9 0.71–0.88 in bins with n ≥ 8, with no trend; N-A9 0.00–0.33 (n ≤ 30 per bin).
- **Births of the stored pair in the late window (1500 τ), F9:** 156 without light against 611 with light (1007), 40 against 581 (1016), 82 against 555 (1043). Light-coupled births alone: 77 / 476, 36 / 560, 73 / 539.
- **F0−A0 all-far bond shift (A2.5):** 1007 +43, 1016 +24, 1043 +0.1.
- The hypothesis (row 3 or 4) held.

Per the outcome table: **v0.6 = v0.4 + F + light**, adopted after the result review (docs/reviews/2026-12-21-exp-016-result.md, agree with changes R1–R8).

### Interpretation
- **The cap works without light; the supply is missing.** Under F, survival does not fall with local Λ, with or without light. But births of the stored pair are 4–15 times fewer without light.
- **The two laws act together.** Driven part of the stock, [G₁ = 9] − [G₁ = 0], in bonds. This table is descriptive: it sets four labels side by side and does not pool them.

  | Chem | Neither (v0.4) | Cap only | Light only | Cap + light |
  |---|---|---|---|---|
  | 1007 | −0.1 | +2.1 | +4.7 | +43.7 |
  | 1016 | +0.1 | +0.8 | +1.0 | +17.9 |
  | 1043 | +0.6 | +2.4 | +10.4 | +31.0 |

### Caveats
- The three chemistries were selected because they store with cap + light. This is a test of whether light is needed for them, not of how common storage is.
- 1016 has few bonds without light (0.4–1.3), so its per-bin survival is weak evidence.
- 1029, 1062 and 1099 are UNVERIFIED non-storers without light (A2.2).
- Light did not pass its own bar in exp-014 (1 of 6 under arm A). It is accepted here only as a pair with the cap.
