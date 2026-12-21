# ADR-0025: One catalyst's worth: cap crowd catalysis at κ₀ (ADR-0023 arm F) — ACCEPTED (spec v0.6, together with ADR-0024 light)

- **Date:** 2026-12-21.
- **Status:** **accepted 2026-12-21 for the light background (v0.6-draft-FL)**, after exp-015 row 3 and the result review (docs/reviews/2026-12-21-exp-015-result.md, agree with changes R1–R6). The standalone v0.6 (v0.4 + F, no light) waits for the no-light gate (R6). Before that, it was proposed. Ember design review: **agree with changes**, R1–R7 (docs/reviews/2026-12-21-adr-0025.md), applied below. Pending the preregistered Track B test (exp-015) with a pilot that can falsify the mechanism (R2).
- **Evidence that a change is needed (ADR-0005):**
  - **exp-014 (row 5).** Light supplies energised atoms everywhere, but only 1 of 6 drawn chemistries stores.
  - **exp-014's R5 census, read against the chemistry tables (no new compute).** The six chemistries split cleanly into two kinds:

| Chem | Stored pair | Pair catalysed by its own atom types (λ_self) | Mean §6.3 Λ at pair bonds (L9) | P(Λ ≥ G₀) | S(100), L9 | Light effect (bonds) |
|---|---|---|---|---|---|---|
| 1034 | 6–6 | 0.51 | 1.66 | 0.017 | 0.55 | **+47.5 (stores)** |
| 1003 | 4–5 | 0.00 | 1.13 | 0.005 | 0.40 | +11.3 (near-miss) |
| 1011 | 1–1 | 0.00 | 0.21 | 0.000 | 0.76 | +14.1 (near-miss) |
| 1007 | 0–1 | 2.34 | 3.40 | 0.39 | 0.06 | +4.7 |
| 1016 | 0–5 | 2.89 | 4.71 | 0.57 | 0.00 | +0.9 |
| 1029 | 2–6 | 2.96 | 5.70 | 0.62 | 0.00 | +0.2 |

## The finding
**In exp-014, the three self-catalysed chemistries did not store; the three that are not self-catalysed did or nearly did (R1).**

- **What separates them.**
  - Self-catalysed: mean Λ 3.4–5.7 and S(100) ≤ 0.06.
  - Not self-catalysed: mean Λ 0.2–1.7 and S(100) 0.4–0.8.
- **Confounds.** Two other variables separate the same groups:
  - partner valence saturation: 49–79% against 1–22%;
  - bond counts: the census holds 95–2045 instances against 2490–13210, and 1016/1029 are sparse.
- **The two sides of feedback.**
  - Why self-catalysis should help: a pair whose own atom types catalyse its formation is the simplest drawn feedback. Where such atoms gather, the pair forms faster, and the coupled channel converts up to e^{κ₀} ≈ 20× more excitations. That is the positive feedback driven self-organisation needs, and it also attacks exp-014's conversion limit.
  - Why it fails under arm A: the same atoms crowd around each bond, and §6.3 sums their catalysis. That cancels most of the lock (ΔG 6–9). This is ADR-0023 known limit R1, the catalyst-crowd leak.
- **Within-chemistry stratification (R1a; zero compute; exp-014 L9 snapshots).**
  - Method: far primary-pair bonds were binned by their §6.3 Λ at time t, and survival was scored as the same atom pair still bonded at t + lag.

| Chem | Lag | Λ < 0.5 | Λ 2–3 | Λ 4–6 | Λ 6–9 | Λ ≥ 9 |
|---|---|---|---|---|---|---|
| 1007 (self-catalysed) | 10 τ | 0.75 (n 361) | 0.56 (273) | 0.27 (181) | 0.07 (126) | 0.01 (99) |
| 1007 | 30 τ | 0.42 | 0.31 | 0.11 | 0.04 | 0.00 |
| 1034 (not self-catalysed) | 10 τ | 0.95 | 0.94 | 0.93 | — | — |
| 1034 | 30 τ | 0.88 | 0.80 | 0.80 | — | — |

  - **Within 1007, survival falls steeply with local catalysis. In 1034 it is flat.**
  - Even low-Λ 1007 bonds decay by 100 τ (0.08), because bonds drift into crowds of type 0 (30% of atoms) within that time.
  - The channel counts agree. In the 1007 late window there are 22,015 plain Forms and 22,412 plain Breaks of the pair, against 12–56 in the lock chemistries. That is fast flickering at high-Λ sites, which only a summed Λ near ΔG can give.
  - 1016 and 1029 are too sparse to stratify (n ≤ 40).
  - This supports the mechanism in the one self-catalysed chemistry with data. It does not remove the saturation confound.
- **How common.**
  - Seeds 1000–1399: 88/400 (22%) have a storage-capable pair, and 20/400 (5%) have one whose own types catalyse it (λ_self ≥ 1.5). The review counted 21 with a slightly different rule.
  - Among seeds with exp-003 start states (1000–1119), there are six: 1007, 1016, 1029, 1043, 1062, 1099.
  - **All six have a highly saturated partner type (48–97%).** No low-saturation self-catalysed chemistry exists in the available set, so R5's decoupling is not possible there. That is reported, not worked around.

## The change
Adopt **ADR-0023 arm F** in place of arm A. The §6.3 plain-channel catalysis becomes **Λ_eff = min(Λ, κ₀)**.

- A crowd of catalysts can do no more than one perfectly aligned catalyst.
- Nothing else changes: locks, light flag, excitation and the ledger stay as they are.

## Arm F or "single best catalyst" (R3)
- **Max** (the single best catalyst acts, as Λ̂ already does in §6.7) is the physically simplest wording.
- **F** (a capped sum, min(Λ, κ₀)) gives the same ≤ κ₀ bound. It differs only for crowds of weak catalysts: three catalysts at 1.2 each give 3.0 under F and 1.2 under max.
- F is implemented and tested; max is not. So **exp-015 tests F**.
  - exp-015 also reports the max-equivalent Λ alongside the sum at every census instance, so the cost of the difference is visible.
  - The final spec wording is chosen at acceptance, with the review.

## Why this is the simple option
- **No new law, constant or mechanism.** Arm F was one of the two arms preregistered in ADR-0023. It is implemented in the oracle and the engine, and tested: detailed balance (M6), determinism, and throughput (2640 steps/s, versus 2610 for arm A).
- **It removes an inconsistency.** §6.7 already limits coupled-channel catalysis to the single best catalyst (≤ κ₀), because an unbounded sum gave a catalysed decay loop (ADR-0022 R1). Arm F gives the plain channel the same bound. Physically, a reaction happens at one site, and a site has one best helper.
- **There is Track A evidence.** In exp-012e at 20% catalyst, S(100) was 0.67 under F versus 0.06 under A. In the abundant-pair proof, F stored more than A (excess 0.050 versus 0.031 per X).

## Costs
1. **F does not nest v0.3/v0.4 where Λ > κ₀.** Every earlier Track B result keeps its own spec label. None is pooled with the new spec (ADR-0023 R7).
2. **F also slows unlocked pairs in crowds**, by up to e^{Λ−κ₀}. The equilibrium is unchanged (catalysts change rates only), but rates in dense clusters fall. Cluster dynamics in earlier results may differ; this is reported, not hidden.
3. **It is a cap.** The owner prefers no caps. The counter-argument: this cap already exists in §6.7, and arm F makes the two channels follow one rule. A cleaner wording, "the single best catalyst acts" (max instead of a capped sum), is noted for the review. It is not implemented, and it differs from F only for crowds of weak catalysts.

## Options considered
| Option | What it is | Why not chosen now |
|---|---|---|
| (a) Day/night: light switched on and off in time | One switch, no new constant. Ranked first by the exp-014 result review. | For storage, it is linear in the duty cycle: excitations relax in about 0.5 τ while locks last hundreds of τ, so it cannot beat steady light. For organisation, cycling is **not ruled out** (R7). Ranked next after F, not rejected. |
| (b) Reanalyse existing runs for organisation near the vents | Zero compute | Done regardless, as part of exp-015's analysis. It does not decide a law. |
| (c) Stop the drive route and write up the Track B map | The map so far is publishable: drive → reach → lifetime → supply → conversion/lock exclusion. | Premature. A cheap, already-built arm directly addresses the mechanism just found. Under the kill rule (3 negatives without a new mechanism), this ADR proposes a mechanism found in the data, not a new parameter. |
| (d) Raise κ₀ or lower G_x to fix conversion | Tuned constants | Against ADR-0004 and "keep it simple". |
| (e) Correlate drawn traits so stored pairs are self-catalysed | Changes the prior | Engineered. The 5% subpopulation already exists, so we can study it directly. |

## Test plan (exp-015; preregistered separately; R2, R4, R5, R6)
- **Chemistries.** All six self-catalysed storage chemistries with start states, in seed order: 1007, 1016, 1029, 1043, 1062, 1099.
  - Positive control: 1034. F must not destroy its storage.
- **Arms.** All arms have light on.
  - F9 and F0 (arm F, G₁ 9/0) are new.
  - The A arms are exp-014's L9 and L0 where they exist (1007, 1016, 1029, 1034). They are new for 1043, 1062 and 1099.
  - Light-off arms are not needed for the primary gate.
- **Pilot first (R2).** 1007 and 1099, F9 and F0, about 1 h. Stopping rule: if far primary-pair S(100) under F9 is ≤ 0.15 in both, the mechanism is falsified and the sweep does not run.
- **Primary statistic.** Δ = [F9 − F0] − [A9 − A0], far primary-pair stock per far scarce atom.
  - Sparse chemistries are judged per atom (z and relative floor); the bond floor is reported descriptively (R4).
  - Power is taken from the pilot.
- **Smoke.** F at G₁ = 0 against A at G₁ = 0 on a short run: identical wherever no Λ exceeded κ₀. The F light ledger also closes.
- **Gates (R6).**
  - (i) Does F restore storage in self-catalysed chemistries against A, with light as a fixed background? This is the primary gate.
  - (ii) Organisation in any storing chemistry; descriptive.
  - Light acceptance is **not** decided by exp-015.
- **Labels.**
  - v0.4 = A; v0.5-draft = A + light.
  - The new runs are **v0.6-draft-FL** (F + light).
  - If gate (i) passes, accepting F alone (v0.6 = v0.4 with F) needs the same gate passed without light. That is a follow-up whose value is checked after exp-015.
  - No pooling across labels.
- **Budget.** 14 F runs plus 6 A runs, about 5 h. That is above 4 h because the self-catalysed set is the whole available population, and three chemistries need their own A arms.

## Consequences
- **If accepted:** the spec's catalysis has a single rule, "no more than one catalyst's worth", in both channels.
- **If rejected:** feedback and storage stay mutually exclusive in drawn chemistry. That is itself a clean Track B map entry, and it points to option (c).

## Outcome (exp-015, 2026-12-21: row 3)
- **3 of 6 drawn self-catalysed chemistries store under F, and all 3 replicate on seed 2:**
  - 1007: Δ +39.2 / +41.8 bonds, S(100) 0.47 against 0.06 under A;
  - 1016: +16.8 / +16.3, S(100) 0.11 against 0.00;
  - 1043: +20.5 / +19.3, S(100) 0.33 against 0.10.
- **The control (1034) keeps its storage** (+81.5, S(100) 0.70).
- **The mechanism is confirmed within chemistries.**
  - Under A, survival falls steeply with local Λ; under F it is flat (1007 S(10): 0.77 → 0.02 under A, 0.95 → 0.90 under F).
- **Not stored:**
  - 1029: too few pair bonds (both bond floors fail);
  - 1062: essentially no pair bonds;
  - 1099: z 1.95.
- **Overall kinetics change (R1).** F also shifts all-far bond counts: F0−A0 is +99, −51, −34, +9, +6, −32 and +59. The double-difference statistic removes this.
- **Saturation (R5).** It is not decoupled: partner saturation is 0.48–0.97 in all six.
- **Spec wording.** It stays **F = min(Σλ, κ₀)**, the tested form. "Max" (the single best catalyst) is not adopted: it was untested, and it differs materially where weak catalysts crowd (mean Λ_eff − Λ_max = 1.37 in 1034). It remains a candidate simplification (R4, not applied).
- **Labels.**
  - v0.4 = A.
  - v0.5-draft = A + light.
  - **v0.6-draft-FL = F + light: the working background from now on.**
  - v0.6 = v0.4 + F waits for the no-light gate.
  - No pooling.

## Outcome 2 (exp-016, 2026-12-21: row 4)
- Without light, 0 of the 3 storers store under F. The cap still works: survival stays flat in local Λ.
- The no-light gate (R6) is therefore closed: there is no standalone "v0.4 + F" spec. **Spec v0.6 = v0.4 + F + light** (docs/spec/spec-v0.6.md).
