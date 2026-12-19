# exp-006: Do persistent rings need only a strong-bond / weak-contact regime? (no new law)

- Preregistered: 2026-12-19 12:50 EST, before any run · Spec v0.2.3 (no law change) · Oracle (CPU) · Track: A′ (labelled prior-edge scan: random chemistries with globally rescaled energies)

## Motivation
In exp-005 the law-off twins (v0.2.3 physics, bond energy B = −8, contact affinity ε = 0) closed rings of ≥ 18 atoms lasting about 100 τ. The §3.5 prior draws |B| ≤ B₁ = 4 with ε₀ = 1.5, a regime where exp-003/004 found only momentary floc pockets. If ring persistence is a matter of regime, the next move is a prior revision (ADR-0004), not a new law (ADR-0005).

## Setup
- 24 random chemistries, seeds 1001–1024 (the same draws as exp-003).
- Four energy scalings applied to every drawn constant:
  - s_B ∈ {1, 2}: multiplies all bond energies B_ab;
  - s_ε ∈ {1, 0}: multiplies all contact affinities ε_ab.
  - 24 × 4 = 96 runs. (s_B = 1, s_ε = 1) is plain v0.2.3.
- N = 2,000, density 0.4, E condition (uniform T = 1; equilibrium question first), Δt = 0.001, 300 τ.
- Snapshots every 1 τ in the second half (150–300 τ). Run seed 1, one thread per run.

## Measurements
- **Primary: ring persistence, area-free.** For each snapshot, take the bond-graph cycles of length ≥ 18 (from a minimum cycle basis, restricted to chordless cycles). A ring is *the same ring* while its exact bond set is intact. Its lifetime is the number of consecutive snapshots × 1 τ, censored at the window end.
- **Secondary:** ADR-0016 compartment tracks (bond walls, 0.25σ, ≥ 20σ²); interior occupancy of persistent rings (atoms strictly inside the ring polygon); fraction of bonded atoms; molecule sizes.

## Pass / predictions
- A chemistry is **ring-persistent** if it has at least 1 ring of length ≥ 18 with lifetime ≥ 50 τ.
- **H1:** ring-persistent fraction at (s_B = 2, s_ε = 0) ≥ 25% of the 24 chemistries.
- **H2:** ring-persistent fraction at (1, 1), plain v0.2.3, ≤ 5% (≤ 1 of 24).
- **H3 (exploratory, no threshold):** which factor matters more, judged by the ring-persistent counts at (2, 1) and (1, 0).
- **Hard checks:** invariants in every run; detector and ring tracker read-only.

## Consequence (fixed now)
If H1 and H2 both hold, I write an ADR proposing a prior revision (wider bond-energy range and/or lower contact affinity), to be tested as a Track B sweep, not adopted directly. If H1 fails, strong bonds alone don't give persistent rings, and the amphiphile route (research rank #2) becomes the next candidate.

## Deviations
(none yet)
