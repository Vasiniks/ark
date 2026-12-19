# ADR-0012: Spec v0.2.2 — Leimkuhler–Matthews motion integrator

- Date: 2026-12-19 · Status: accepted · Evidence: exp-001 attempt A1 (lab/experiments/exp-001-dead-universe, deviation D1)

## Context
With Euler–Maruyama at Δt = 0.001, exp-001 showed:
- a bond-probability bias of about 55·Δt (logit 0.055);
- reaction flux imbalances that vanish only as Δt → 0, because the motion step is not exactly reversible;
- a systematically positive integrator residual of about 0.5–1 kT per step at N = 2–4k.

All three are integrator artefacts, not law errors, but they are large enough to blur equilibrium against non-equilibrium, which is the very distinction ARK's claims rest on.

## Decision
Motion uses the Leimkuhler–Matthews (2013) overdamped scheme:

x_{n+1} = x_n + μ F(x_n) Δt + √(2 μ k_B T(x_n) Δt) · (ξ_n + ξ_{n+1}) / 2

- Same cost as Euler: one force evaluation per step. Its invariant-measure error is O(Δt²) rather than O(Δt).
- ξ_{n+1} is the next step's noise. With counter-based Philox it is drawn deterministically as Philox(run_seed, MOVE, step+1, i), so determinism and resume are unaffected. The step-n update uses the noise for counters n and n+1.
- With position-dependent T, both noise terms use T(x_n): a documented convention. It is exact for uniform T, which is where the equilibrium tests apply.
- Δt stays 0.001.

## Consequences
exp-001 is rerun under amendment A2. If LM still fails, the fallback is a smaller Δt with differential (twin-controlled) claims only. ADR-0004's twin controls remain mandatory either way.
