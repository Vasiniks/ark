# ADR-0017: v0.3 candidate law — bond bending stiffness + non-crossing bonds (PROPOSED)

- Date: 2026-12-19 · Status: **rejected — not demonstrated at mechanism level** (exp-005 Parts A and A1, 2026-12-19). The code stays in the oracle behind the `law_bend_noncross` flag, default off, for reference.
- Evidence of need: exp-003 (120 random chemistries, no persistent structure); exp-004 (compartments are momentary floc pockets, median lifetime ≤ 5 τ); research note 2026-12-19-compartment-ingredients.md (every known persistent 2D enclosure needs bending stiffness and/or anisotropy, plus non-crossing).

## Candidate law (smallest addition; pair attraction stays isotropic)
1. **Bending:** for each atom j bonded to i and k,
   U_bend = κ_j · (1 − cos(ψ_ijk − ψ₀_j)),
   where ψ is the angle at j. Per type, drawn per chemistry (ADR-0004): κ_t ~ U[0, κ_max] with κ_max = 20 kT, and ψ₀_t ~ U[2π/3, π] (preferred ring sizes ≥ 6, or straight chains).
2. **Non-crossing:** a soft repulsion between non-adjacent bond segments,
   U_seg = (A_s/2)(1 − d/σ_s)² for d < σ_s,
   where d is the minimum segment–segment distance (minimum image), A_s = 100 and σ_s = 0.5. It enters forces and every reaction's ΔE, so detailed balance is kept. Crossing is suppressed energetically, not forbidden.
3. Everything else is unchanged. The energy ledger books both terms.

## Why this and not amphiphiles first
It is the cheapest option: there is no orientation degree of freedom, and the drawn-constant random chemistry stays intact. Amphiphile orientation (research rank #2) is held back unless this fails (ADR-0005).

## Decision rule
- Accept as spec v0.3 if exp-005 meets its preregistered criterion.
- Otherwise record a negative result and consider rank #2 in a new ADR.

## Open point (found during implementation, 2026-12-19)
With an unsigned angle ψ ∈ [0, π] and ψ₀ < π, U_bend has a ridge (cusp) at ψ = π, where the force flips sign as a chain passes straight. This is stable, but it raises the integrator residual R by 10–100× over v0.2.3 (about +0.5 kT/τ per atom at κ = 20, ψ₀ = 150°). R is booked in the ledger, so entropy-production comparisons must keep using twin differencing. If ADR-0017 is accepted, consider a smooth even form (e.g. built from the signed angle θ with minima at ±ψ₀ and finite stiffness) before v0.3 is frozen.

## Outcome (2026-12-19)
- **Part A:** ψ₀ = 150°; longest compartment 36 τ; rings mostly too small to count; large rings opened by chain-end swaps.
- **Part A1:** ψ₀ = 165°, swaps slowed. No closed ring formed at all: stiff chains aligned into nematic-like bundles whose ends never met.
- **Law-off twins:** in both cases they made more and longer enclosures (rings of ≥ 18 atoms closed for about 100 τ).
- **Conclusion:** bending stiffness works *against* ring closure from a random start, and non-crossing adds little at T = 1 because the core already keeps bonds apart (≈ 0.2 crossing pairs per snapshot). Part B was not run, by the preregistered rule. Spec stays v0.2.3.
