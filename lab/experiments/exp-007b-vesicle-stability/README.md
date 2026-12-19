# exp-007b: Can v0.2.3 *hold* a pre-built vesicle, and do neutral-head amphiphiles self-assemble one?

- Preregistered: 2026-12-19 14:48 EST, before any run · Spec v0.2.3 (+ ADR-0017 bending code as an arm: κ = 10, ψ₀ = π, A_s = 0) · Oracle · **Track A, labelled existence proof** · follows exp-007 (micelles only)

## Why
exp-007's head type (θ_H = π/2) made heads repel each other out to 2σ. That gives cone-shaped molecules, which favour micelles. Two open questions remain before any new law (ADR-0005):
- (i) Is a bilayer vesicle *mechanically stable* under v0.2.3 at all? That is separate from self-assembly kinetics.
- (ii) Do neutral-head trimers (θ_H = 3π/4: ε_HH = 0, ε_HT = −1.06, ε_TT = +1.5) self-assemble bilayers or vesicles?

## Setup (shared)
- Trimers H–T–T as in exp-007: reactions off (p_att = 0), bonds B = −4, k_s = 40.
- N = 3,000 (1,000 trimers), density 0.4, uniform T = 1, Δt = 0.001, 500 τ.
- Snapshots every 1 τ over the **whole** run (stability is measured from t = 0).
- Bending arms: off / on (κ = 10 at the middle T, ψ₀ = π).

## Arms
- **P (pre-assembled vesicle):**
  - Geometry: a 2D bilayer ring with lumen radius ≈ 6σ. Inner-leaflet heads point into the lumen, outer-leaflet heads point out, tails meet at the bilayer mid-line, spacing about 1σ along each leaflet (exact counts recorded in Deviations).
  - The remaining trimers are placed randomly outside.
  - θ_H ∈ {π/2, 3π/4} × bending {off, on} × run seeds {1, 2}: 8 runs.
- **R (random start, neutral heads):** θ_H = 3π/4 × bending {off, on} × seeds {1, 2}: 4 runs.

## Measurements
- The exp-007 vesicle detector: atoms as walls at 0.25σ, ≥ 30σ², head-lined lumen ≥ 60% H among interior-facing atoms, Jaccard tracking.
- For P: the **survival time** of the initial vesicle (from t = 0 until its track ends); lumen area over time; fraction of the original membrane trimers still in the wall.
- For R: as in exp-007, plus the bilayer order and cluster classes.
- Final frames and time-lapse strips for every P run.

## Criteria (fixed now)
- **Holdable:** a P arm counts as holding a vesicle if both seeds keep the initial vesicle track ≥ 200 τ.
- **Self-assembles:** an R arm counts if any run has a vesicle track ≥ 50 τ.

## Predictions (mine)
- P at θ_H = 3π/4 holds (bending on: yes; off: uncertain).
- P at θ_H = π/2 does not hold (it breaks into micelles within 100 τ).
- R at θ_H = 3π/4 gives bilayer fragments but no vesicle in 500 τ.

## Consequence (fixed now)
- **Some P arm holds:** v0.2.3 can support compartments, so the bottleneck is assembly or chemistry, not a missing law. Next would be routes to assembly (longer runs, drive) and a Track B amphiphile search. No orientation ADR yet.
- **No P arm holds:** the orientation (Janus) law ADR is written next.

## Deviations
(none yet)
