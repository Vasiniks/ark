# exp-012d: Λ census — does the §6.3 catalytic sum exceed one catalyst's effect in the bulk?

- Preregistered: 2026-12-20 (commit before computing) · Spec: v0.3 · Track B (the exp-012c chemistries) · **Reanalysis of saved runs only; no new simulation** · **Done: row 3**
- Ember review: the design question review (docs/reviews/2026-12-20-storage-design-question.md, R1/R2) specified this step. The κ₀-anchored thresholds here replace that review's G_hi-dependent thresholds (p90 ≤ 5 vs ≥ 8), because G₀(a, b) does not exist yet. Prereg check: docs/reviews/2026-12-20-exp-012d.md, **agree with fixes**. R1–R4 are applied in "Pre-compute amendments" below, before anything is computed.

## Question
In the far bulk of drawn v0.3 chemistries, how large is the §6.3 catalytic sum Λ(i, j) at bonded pairs, compared with κ₀ = 3, the largest effect a single catalyst can have?

## Decision informed
Which storage option the next ADR proposes (docs/research/2026-12-20-storage-design-question.md):
- **A:** drawn per-pair G₀(a, b), keeping the §6.3 sum;
- **F:** A with Λ capped at κ₀;
- **B:** A with the single best catalyst.

exp-012a showed that the sum clamps raised barriers in clusters. If it rarely exceeds κ₀ in the bulk, no cap is needed, and the ADR is the smallest possible change.

## Outcome → action
Let P = the weighted median over chemistries (exp-012c weights: gas 0.05, clusters 0.15) of the per-chemistry 90th percentile of Λ at far-zone bonded pairs.

| Row | Condition | Action |
|---|---|---|
| 1 | **P ≤ κ₀ (3)**, and no cluster stratum has a per-chemistry p90 ≥ 2κ₀ | The ADR proposes **A** (no cap). |
| 2 | **P ≥ 2κ₀ (6)** | The ADR proposes a cap: **F** (min(Λ, κ₀)) as primary and B as the alternative, with the choice argued in the ADR. |
| 3 | Otherwise | The ADR proposes A and F as two arms of the Track A storage proof, which decides between them. |

The three rows lead to three different ADR drafts, so the VOI gate is passed.

## Hypothesis
- λ_c(a, b) = κ₀ · max(0, cos(ψ_c − φ_a − φ_b))⁸ is fixed per type triple. For a random angle, E[max(0, cos)⁸] ≈ 0.14, so the mean λ is about 0.4 per catalyst, with a long tail up to 3.
- Bonded pairs in clusters have about 5–10 atoms within r_cat = 2σ of the midpoint, so Λ ≈ 2–4 on average. Gas chemistries have about 1–3, so Λ < 1.
- **Prediction:** gas p90 < κ₀; cluster p90 between 4 and 8; P in [3, 6]. **Row 3 at 55%**, row 2 at 30%, row 1 at 15%.

## Setup
- **Inputs:** runs/exp-012c-c{1109, 1015, 1111, 1024, 1044, 1088, 1062, 1042}-D. Read only.
  - The 100 late-window snapshots (pos_N.f32, bonds_N.i32; total age 3000–5000 τ).
  - Types: final_state/types.i32. Types are constant per atom.
  - Chemistry: seed in config.json → oracle `Chemistry`, λ table.
  - Vent geometry: config.json, using the same far/near/vent zone function as exp012c.py.
- **The D0 arms** (law off) are computed too, as a descriptive check that the law doesn't change Λ.
- **Λ(i, j)** exactly per §6.3: the sum over atoms c ≠ i, j with |x_c − m_ij| < r_cat (torus) of λ_{t_c}(t_i, t_j). Computed with the oracle's cell-list `catalysis_pair`. A brute-force check on 1 snapshot must agree to 1e-9.
- **Zone of a pair:** the zone of its torus midpoint, by distance to the nearest vent edge, d (exp-012c's definition). Far means d ≥ ℓ_S = 4.7σ.
- **Atom order:** the snapshot atom order must match final_state types. Check this as exp012c.py does for O2: atom ids are stable, or the snapshot order is the id order.

## Compute budget
Seconds to minutes on the CPU oracle: 8 × 2 runs × 100 snapshots, about 1e6 Λ evaluations per run. Splitting runs across processes is allowed. The GPU is not used.

## Pilot and stopping rule
None needed; this is a complete census of saved data. Stop and debug if the brute-force check fails, or if the atom-order check fails.

## Measurements
- **Per chemistry and arm, far-zone bonded pairs:** p50, p90, p95, mean; the fractions with Λ ≥ 1, 2, κ₀, 2κ₀, 3κ₀; and the number of pairs.
- **Descriptive:** the same for far-zone candidate pairs (all pairs within r_react, bonded or not) and for the near and vent zones; and the histogram of Λ against d.
- **Pooled:** P as defined above, and per-stratum medians of p90.
- **Uncertainty:** chemistry-level bootstrap of P (PCG64(12024), 10,000 resamples), descriptive only. The row uses the point value, because P is a census of a fixed set, not an estimate of a rate.

## Pass / fail thresholds
The rows above. Thresholds are in units of κ₀, a spec constant, and none is tuned. P is a property of the chemistries, not a noisy effect, so no z-threshold applies. A row boundary falling inside the bootstrap CI is reported as such.

## Implementation notes (pre-run; no census statistic computed)
**Tool:** `engine/tools/exp012d.py`, selftest 49/49. Λ comes from the oracle's `catalysis_pair` on its `CellList`; zones, weights, the lower weighted median and the bootstrap come from exp012c.

**Checks.** On the real data, cell-list Λ agrees with brute force to 3.6e-15 (1015-D, final snapshot). The snapshot at step 5,000,000 equals the final_state exactly, so atom order is the id order.

**Ambiguities resolved:**
1. The row 1 cluster clause applies to every cluster chemistry with a defined p90, including those excluded from P under R1. result.json also reports the row with the clause restricted to included chemistries.
2. p90 pools all (pair, snapshot) instances over the 100 snapshots, using numpy's linear percentile. The ≥ 100 minimum counts instances.
3. The bootstrap is exp012c's `two_level`: unstratified, keeping each chemistry's weight, with excluded chemistries at weight 0.
4. Candidate pairs are all i < j with r < r_react, bonded or not. The R4 candidate row uses the same rule as the main row.
5. Per-stratum medians include every chemistry with a defined p90. With 2 chemistries per stratum, the median is their mean.

## Pre-compute amendments (prereg review R1–R4; added before any Λ was computed)
- **R1. Scope of the rows.**
  - P uses the **D arms only**. D0 is descriptive.
  - The row 1 clause reads: "and no individual cluster chemistry (1015, 1024, 1042, 1044, 1062, 1088) has p90 ≥ 2κ₀".
  - A chemistry with fewer than 100 far-zone bonded pairs over its 100 snapshots is excluded from P, and the weights of the rest are renormalised. If no chemistry remains, the result is row 3.
- **R2. Pooling.** The weights are exp-012c's (result.json "weights", from `exp010b.strata_of`). The weighted median is the lower weighted median: the smallest p90 at which the cumulative normalised weight reaches ≥ 0.5, matching exp-012c's median rule. The bootstrap is descriptive only.
- **R3. Locked details.**
  - Midpoint: the canonical torus midpoint, x_i + ½·minimum-image(x_j − x_i), then wrapped, as in the oracle's `catalysis_pair`.
  - Catalysts c ≠ i, j, with |x_c − m| < r_cat strictly. Candidate pairs: |x_i − x_j| < r_react strictly (minimum image).
  - Zone: by the midpoint, using exp012c's function (d = distance to the nearest vent centre − r_e; far if d ≥ 4.7).
  - Atom order: snapshot arrays are indexed by atom id, the same as final_state/types.i32. Sizes are checked to be N.
- **R4.** Far-zone **candidate-pair** Λ fractions (≥ κ₀, ≥ 2κ₀) are a required secondary report.
  - Reason: λ and the bond energy both depend on the φ angles, so bonded pairs are a type-biased sample relative to the pairs that a drawn high G₀ would apply to.
  - If bonded and candidate pairs fall in different rows, that is reported. The row is still set by bonded pairs.

## Deviations (added after running; never edit the sections above)

## Result
**Row 3: the ADR carries A (no cap) and F (Λ capped at κ₀) as two arms of the Track A storage proof.** Analysis: `exp012d.py analyze` at commit d8f426a, 11 s → `result.json`, `media/`. Brute-force gate passed (max |Δ| 3.6e-15). No chemistry was excluded.

- **P = 3.58**, bootstrap 95% CI [2.90, 5.57]. κ₀ lies inside the CI and 2κ₀ does not.
  - No cluster chemistry has p90 ≥ 2κ₀; the largest is 1015 at 5.77.
  - The R4 candidate-pair row is also row 3 (P = 3.29), so bonded and candidate pairs agree.

| chem | stratum | far bonded pair-instances | p50 | p90 | frac Λ ≥ κ₀ | frac ≥ 2κ₀ | frac ≥ 3κ₀ |
|---|---|---|---|---|---|---|---|
| 1109 | gas | 14,028 | 0.03 | 3.58 | 0.142 | 0.005 | 0.000 |
| 1111 | gas | 72,749 | 0.00 | 4.88 | 0.210 | 0.027 | 0.002 |
| 1024 | T1 | 437,503 | 0.40 | 5.57 | 0.175 | 0.081 | 0.043 |
| 1042 | T1 | 1,009,647 | 0.00 | 2.18 | 0.028 | 0.006 | 0.001 |
| 1015 | T2 | 627,976 | 0.00 | 5.77 | 0.286 | 0.065 | 0.006 |
| 1044 | T2 | 428,624 | 0.09 | 3.20 | 0.109 | 0.009 | 0.002 |
| 1088 | T3 | 497,970 | 0.01 | 2.90 | 0.050 | 0.009 | 0.001 |
| 1062 | T3 | 665,189 | 2.36 | 4.94 | 0.185 | 0.029 | 0.002 |

**The shape matters more than P** (`media/lambda_hist_far.png`).
- Λ at far bonded pairs is **heavy-tailed and discrete**. The median is ≈ 0 in 6 of 8 chemistries: most bonds have no aligned catalyst nearby. But 3–29% have Λ ≥ κ₀, and 0.5–8% have Λ ≥ 2κ₀.
- Λ is a sum of a few λ values that are **fixed per type triple**, so whether a bond is clamped depends on its types and its neighbours' types, not on density as such.
- Under option A, then, a drawn high-G₀ pair either persists or is clamped, depending on which catalysts its chemistry happens to have near it. That is heterogeneous, drawn persistence, which is what a Track B map should measure.
- Under option F, the clamped tail is cut to the single-catalyst bound.
- Because the tail is 3–29% wide, the choice between A and F matters for a minority of pairs, not the bulk. That is why a side-by-side Track A test is the right next step, rather than a choice made on these numbers.

**The law doesn't change Λ.** The D0 arms are near-identical: P is also 3.58, and per-chemistry fractions agree within 0.01. Identical p90 values arise because Λ takes discrete values. The number of pairs and the means differ.

**Scorecard against the hypothesis.**

| Prediction | Result |
|---|---|
| P in [3, 6] | ✓ 3.58 |
| Row 3 (55%) | ✓ |
| Gas p90 < κ₀ | ✗ It is 3.6 and 4.9. Sparse gas molecules still meet aligned catalysts, and there are few far pairs. |
| Cluster p90 4–8 | Partly ✗: 2.2–5.8, lower than predicted. Density matters less than type alignment. |

**Action (row 3).** Draft ADR-0023 (storage via drawn per-pair G₀). It carries A and F as the two arms of a Track A storage existence proof, gets an Ember review, and then a preregistration of that proof.
