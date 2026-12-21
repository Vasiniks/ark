# exp-017: Do the storing feedback chemistries organise beyond their stored bonds?

- **Preregistered:** 2026-12-21, committed before any seed-2 organisation number was computed. exp-015's seed-2 analysis covers only the stored-pair stock and S(100).
- **Spec:** v0.6 (exp-015's F + light arms, labelled v0.6-draft-FL) against arm A + light.
- **Track:** B. **New runs:** none.
- **Review:** the exp-016 result review recommended this test (docs/reviews/2026-12-21-exp-016-result.md, item 5). It reuses the O1–O3 metrics and thresholds already reviewed for exp-013 and exp-014, so it has no separate prereg review.

## Question
In 1007, 1016 and 1043, does storage change the far zone beyond the stored bonds themselves?

## Decision informed
What comes next in STRATEGY: study a structure that is there, or first find conditions that give a larger stock.

## Outcome → action
| Row | Outcome (seed 2) | Action |
|---|---|---|
| 1 | A ledger does not close | Stop and debug. |
| 2 | Any chemistry has an effect in O1, O2, O3 or C | Study what forms in that chemistry before changing any condition. It counts as confirmed only if seed 1 has the same sign. |
| 3 | No effect | No organisation at this stock size. Go to the larger-stock experiment (density or abundance). |

## Hypothesis
Row 3. The stock is about 0.2–0.6% of far atoms.

## Setup and measurements
- **Runs:** exp-015 seed 2, arms F9, F0, A9 and A0; 15 late blocks of 100 τ (1500–3000 τ).
- **O1–O3** (far zone, exp-013 decision versions, which exclude every storage-capable pair): bonds per atom, molecule size, bond energy per atom. The contrast is [F9 − F0] − [A9 − A0], relative to the mean A0, with the AR(1) z.
- **C (patches), F9 only:** neighbouring stored-pair bonds within 5σ, divided by the same count for equally many random far scarce atoms. Snapshots are every 50 τ, pooled; the 95% CI is a snapshot bootstrap.
- **Script:** analyze.py in this folder.

## Thresholds
- **O1–O3:** |Δ| ≥ 0.02 relative **and** |z| ≥ 3.8 (as in exp-013 and exp-014).
- **C:** C ≥ 1.5 **and** the CI lower bound > 1.

## What seed 1 showed (seen before this was written)
No effect passes on seed 1. The script reproduces exp-015's stored O1–O3 means exactly.

| Chem | O1 (z) | O2 (z) | O3 (z) | C [95% CI] | Smallest detectable O1 / O2 / O3 |
|---|---|---|---|---|---|
| 1007 | −1.1% (−2.1) | −6.1% (−0.9) | +0.9% (2.3) | 0.40 [0.33, 0.46] | 1.2% / 23% / 0.9% |
| 1016 | −0.7% (−5.0) | −1.0% (−0.8) | +0.3% (2.7) | 1.27 [0.89, 1.67] | 0.3% / 4.5% / 0.4% |
| 1043 | −0.2% (−1.6) | 0.0% (0.0) | +0.3% (2.2) | 1.04 [0.75, 1.32] | 0.4% / 3.2% / 0.4% |

- **Known weak spot:** O2 (molecule size) in 1007 can only show changes above about 23%.

## Deviations (added after running; never edit the sections above)

- **Far boundary of C (found 2026-12-21 17:10, while building exp-018).** The script measured C beyond 12.7σ from a vent centre (R = 8 plus 4.7). The project's far zone starts at 14.3σ (vent edge r_e = 9.6 plus 4.7), which O1–O3 do use.
  - Recomputed at 14.3σ (`--far 14.3`; result-far14.3.json): seed 2 gives C = 0.43 [0.36, 0.52], 0.83 [0.52, 1.21] and 0.88 [0.70, 1.05] for 1007, 1016 and 1043. Still no effect, row 3.
  - The table below keeps the values as first run. exp-015's explore_clumping.py has the same 12.7σ boundary.

## Result
**Row 3: no effect in any chemistry (2026-12-21; result.json; prereg commit f1e984c).** Ledgers pass. One deviation, found afterwards (below); it changes nothing.

| Chem | O1 (z) | O2 (z) | O3 (z) | C [95% CI] | Smallest detectable O1 / O2 / O3 |
|---|---|---|---|---|---|
| 1007 | −0.6% (−1.9) | −2.6% (−0.7) | +0.4% (1.5) | 0.44 [0.36, 0.52] | 0.8% / 14% / 0.8% |
| 1016 | +0.1% (0.8) | −0.9% (−0.6) | +0.3% (2.4) | 0.88 [0.54, 1.28] | 0.4% / 5.0% / 0.4% |
| 1043 | −0.3% (−1.2) | −0.4% (−0.6) | +0.2% (0.6) | 0.85 [0.68, 1.04] | 0.8% / 2.4% / 1.1% |

- **Reading.** At a stock of 18–56 far bonds per 10⁴ atoms, storage leaves the rest of the far zone unchanged to within about 1% in bonds and bond energy per atom. Stored bonds do not gather in patches. In 1007 they are *more* spread out than the scarce atoms (C 0.44, and 0.40 on seed 1).
- **Limit.** For molecule size (O2) the test is weak: a change below 5–14% in 1016 and 1007 would be missed.
- 1016's seed-1 O1 dip (−0.7%, z −5.0) did not repeat (+0.1%).
- **Action:** the larger-stock experiment (exp-018).
