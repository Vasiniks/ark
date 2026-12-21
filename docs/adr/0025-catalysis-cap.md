# ADR-0025: One catalyst's worth: cap crowd catalysis at κ₀ (ADR-0023 arm F) — PROPOSED

- **Date:** 2026-12-21.
- **Status:** proposed. Pending the Ember design review, then a preregistered Track B test (exp-015).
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
Under arm A (the accepted v0.4), **storage and self-catalysis exclude each other.**

- **Why self-catalysis should help.** A pair whose own atom types catalyse its formation is the simplest drawn feedback. Where such atoms gather, the pair forms faster, and the coupled channel converts up to e^{κ₀} ≈ 20× more excitations into bonds. That is the kind of positive feedback driven self-organisation needs. It also attacks exp-014's other limit, conversion.
- **Why it fails under arm A.**
  - The same atoms crowd around each bond. In §6.3 their catalysis is *summed*: mean Λ is 3.4–5.7, and Λ ≥ G₀ in 39–62% of pair instances.
  - The sum cancels most of the lock (ΔG 6–9), so the bonds fall apart: S(100) ≤ 0.06.
  - This is ADR-0023 known limit R1 (the catalyst-crowd leak), now seen in drawn chemistry rather than a designed crowd.
  - Saturation and sparsity also hurt 1007, 1016 and 1029 (partner types 49–79% saturated), so the split is not purely catalytic. Λ is the variable that separates all six.
- **How common.**
  - In seeds 1000–1399, 88 of 400 chemistries (22%) have a storage-capable pair (exp-013 screen rule).
  - 20 of 400 (5%) have one whose own types catalyse it (λ_self ≥ 1.5).
  - Under arm A, that 5% is the subpopulation where feedback exists, and where the lock cannot hold.

## The change
Adopt **ADR-0023 arm F** in place of arm A. The §6.3 plain-channel catalysis becomes **Λ_eff = min(Λ, κ₀)**.

- A crowd of catalysts can do no more than one perfectly aligned catalyst.
- Nothing else changes: locks, light flag, excitation and the ledger stay as they are.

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
| (a) Day/night: light switched on and off in time | One switch, no new constant. Ranked first by the exp-014 result review. | It addresses neither measured limit. Excitations relax in about 0.5 τ, so day and night are just the two steady states we already measured, while locked bonds live for hundreds of τ. Kept for after F, when a working store exists to modulate. |
| (b) Reanalyse existing runs for organisation near the vents | Zero compute | Done regardless, as part of exp-015's analysis. It does not decide a law. |
| (c) Stop the drive route and write up the Track B map | The map so far is publishable: drive → reach → lifetime → supply → conversion/lock exclusion. | Premature. A cheap, already-built arm directly addresses the mechanism just found. Under the kill rule (3 negatives without a new mechanism), this ADR proposes a mechanism found in the data, not a new parameter. |
| (d) Raise κ₀ or lower G_x to fix conversion | Tuned constants | Against ADR-0004 and "keep it simple". |
| (e) Correlate drawn traits so stored pairs are self-catalysed | Changes the prior | Engineered. The 5% subpopulation already exists, so we can study it directly. |

## Test plan (exp-015, preregistered after review)
- **Chemistries.** Seed-ordered chemistries with a self-catalysed storage pair (λ_self ≥ 1.5): 1007, 1016, 1029, 1043, 1062, 1099, …
  - The three exp-014 lock chemistries serve as controls, to check that F does not break what already stores.
- **Arms.** Light on (v0.5-draft) in all arms; F vs A crossed with G₁ 9 vs 0. Reuse exp-014's L9 and L0 runs as the A arms where possible.
- **Primary question.** Does F restore storage, Δ = [F9 − F0] − [A9 − A0], with exp-014's floors?
- **Second question.** Does any storing, self-catalysed chemistry organise?
- **Budget.** About 1 h per 4 runs, so 6 chemistries × 2 new arms ≈ 3 h, plus a pilot.
- **If F passes.** The spec becomes v0.6 = v0.4 with arm F, plus light, if light is then also accepted on the same data. This will be decided in the prereg, with an Ember review.

## Consequences
- **If accepted:** the spec's catalysis has a single rule, "no more than one catalyst's worth", in both channels.
- **If rejected:** feedback and storage stay mutually exclusive in drawn chemistry. That is itself a clean Track B map entry, and it points to option (c).
