# ADR-0019: Prior constants for kinetically persistent bonds (PROPOSED)

- Date: 2026-12-19 · Status: **proposed**, decided by exp-009 · Builds on ADR-0018 and exp-008
- **Problem:** exp-008 shows covalent ring lifetime τ ≈ e^{|B_min|+G₀}/(2kn), k ≈ 38/τ. Under the §3.5 prior (B₁ = 4, G₀ = 4) no bond exceeds 8 kT, so no ring of n ≈ 20 can last more than about 10 τ. That rules out persistent covalent compartments in every random chemistry (exp-006).

## Candidate change (constants only; no new law)
Raise one or both §9 constants:
- **B₁** (bond-energy scale): 4 → 8. This changes thermodynamics: stronger bonds and more bonding.
- **G₀ / G₀ₛ** (intrinsic barriers): 4/3 → 7/6. This changes kinetics only; equilibrium is untouched. All uncatalysed chemistry becomes about e³ ≈ 20× slower, so catalysis (λ ≤ κ₀ = 3) becomes kinetically decisive. That is a feature: emergent kinetic control.

## Trade-off to measure
Persistence versus turnover. Evolution later needs chemistry that still changes. Selection criterion in exp-009.

## Decision rule
- Adopt the smallest change in exp-009 that makes ≥ 20% of random chemistries ring-persistent while keeping median bond turnover ≥ 1 Break per 100 bonds per τ.
- If none qualifies, reject, and keep the rule as Track A knowledge.
