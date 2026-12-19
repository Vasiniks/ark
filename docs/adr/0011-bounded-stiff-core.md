# ADR-0011: Spec v0.2.1 — a bounded, stiff harmonic core

- Date: 2026-12-19 · Status: accepted · Evidence: oracle stability runs (Opus agent) and a lattice-energy check

## Context
v0.2's core ((σ/r)⁶ − 1)² has U'' ≈ 1000 at thermally reachable distances (r ≈ 0.86, U ≈ 2.7 kT). Euler–Maruyama exploded within 100–4,600 steps at Δt = 0.001–0.0005 on random chemistries, and only Δt ≤ 0.00025 survived (4 times slower). The integrator residual was also large (0.3–1 kT per step).

## Decision
U_rep = (A_r/2)(1 − r/σ)² with A_r = 100; Δt stays 0.001.
- Lattice-energy check (triangular lattice, 1–4 atoms per site, ε = 1.5, the strongest allowed attraction):
  - A = 25 collapses: −124 kT per atom with 4 atoms stacked per site.
  - A = 50 and A = 100 do not: the minimum is one atom per site at spacing 0.84 and 0.94σ.
  - A = 100 is chosen for margin.
- Full overlap costs 50 kT, so pass-through is negligible even at T = 3 (e^−17).
- Stiffness is constant at 100; a packed neighbourhood is stable up to Δt ≈ 0.0033.

## Rejected
- Δt ≤ 0.0002: 5 times slower.
- A force cap or an adaptive step: these change the dynamics, and adaptive steps complicate determinism.
- Lower-power unbounded cores: very soft at contact, so the effective atom size depends on temperature.

## Consequences
A bounded potential is not H-stable in the strict mathematical sense. In practice it is stable for every chemistry in the prior. exp-001's no-collapse check (≤ 8 atoms within 1σ) guards this, and any violation is a blocker.
