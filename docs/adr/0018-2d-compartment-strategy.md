# ADR-0018: 2D compartment strategy after exp-005 … exp-007c

- Date: 2026-12-19 · Status: accepted (strategy; no spec change)
- Evidence:
  - exp-004/006: rings and pockets break.
  - exp-005: bending stiffness hinders ring closure.
  - exp-007/007b/007c: amphiphiles give 2D micelles; even pre-built bilayer vesicles open.
  - Research: docs/research/2026-12-19-2d-compartments.md.

## Finding
In 2D a bilayer strip's edge energy is two end caps (O(1)) while ring bending costs O(1/R), so closing is not downhill and short amphiphiles form micelles. Our pre-built-vesicle runs show exactly this failure mode. An orientation (Janus) law does not change the scaling. It is **deferred**, not rejected; it could matter later together with spontaneous curvature, as in Cabaret's 2D model.

## Decision: two routes, neither adds a law
1. **Covalent rings (primary).** Kinetic estimate: a ring of n bonds, each attempted about k ≈ 25 τ⁻¹ times, survives about τ_ring ≈ e^{|B_min|+G₀}/(k·n), where B_min is its weakest bond. The §3.5 prior (|B| ≤ B₁ = 4, G₀ = 4) gives about 6 τ for n = 20. Reaching 100 τ needs |B_min| + G₀ ≈ 11 kT.
   - First test that this scaling law holds (exp-008).
   - Then decide whether the prior constants (B₁ and/or G₀) should change: that would be a new ADR with an explicit trade-off against chemical turnover, which evolution needs.
2. **Condensate compartments (secondary, with an anti-goalpost rule).** A phase-separated droplet counts as a compartment **only if** its interior composition AND its internal reaction statistics (event counts per type pair) differ from the exterior and persist ≥ 100 τ, with a reaction network that is absent or much rarer outside. Plain clusters (90% of exp-003 chemistries) do not count.
