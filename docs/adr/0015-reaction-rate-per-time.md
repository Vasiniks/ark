# ADR-0015: Spec v0.2.3 — reaction attempts are defined per unit time

- Date: 2026-12-19 · Status: accepted · Evidence: exp-002 deviation D2 (H1(c) failure)

## Context
v0.2.2 ran one reaction sweep per motion step with a fixed p_att = 0.1. Reaction attempts per physical time τ were therefore ∝ 1/Δt: halving Δt doubled the chemistry's speed, and exp-002 measured exactly that. Physical results depended on a numerical parameter, which is a law-level flaw.

## Decision
- Define an attempt rate k_att = 100 τ⁻¹ (per atom). Each sweep uses p_att = k_att·Δt.
- At Δt = 0.001 this gives p_att = 0.1, **identical to v0.2.2**, so every Δt = 0.001 result to date is unaffected.
- Require p_att ≤ 0.2, i.e. Δt ≤ 0.002 at the default k_att.
- k_att joins the §9 constants; p_att is no longer a free constant.

## Consequences
- Only the runs with a different Δt (exp-001 set A at Δt 0.0005/0.002; the exp-002 spot checks) would differ. exp-001 check 3 is an equilibrium property, independent of rates, so its conclusion stands.
- exp-002b re-tests the H1(c) Δt invariance under v0.2.3.
- The engine adopts v0.2.3.
