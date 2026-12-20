# exp-012d: Λ census — does the §6.3 catalytic sum exceed one catalyst's effect in the bulk?

- Preregistered: 2026-12-20 (commit before computing) · Spec: v0.3 · Track B (the exp-012c chemistries) · **Reanalysis of saved runs only; no new simulation**
- Ember review: the design question review (docs/reviews/2026-12-20-storage-design-question.md, R1/R2) specified this step. The κ₀-anchored thresholds here replace that review's G_hi-dependent thresholds (p90 ≤ 5 vs ≥ 8), because G₀(a, b) does not exist yet. A short prereg check is filed as docs/reviews/2026-12-20-exp-012d.md.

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

## Deviations (added after running; never edit the sections above)

## Result
Not run.
