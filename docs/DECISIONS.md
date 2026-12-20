# Decisions

Every important decision, newest last. Each links to its full record (context, decision, consequences).

- [ADR-0001](adr/0001-physics-model.md) — 2026-12-18 — Atoms are particles; molecules are implicit bonded clusters; no per-species fields.
- [ADR-0002](adr/0002-compute-stack.md) — 2026-12-18 — Python oracle + Rust/wgpu engine; M2 Pro (Metal) first, RTX 5070 via Vulkan later.
- [ADR-0003](adr/0003-determinism.md) — 2026-12-18 — Bit-reproducible runs: Philox counter RNG, no float atomics, fixed reaction order.
- [ADR-0004](adr/0004-random-chemistry.md) — 2026-12-18 — Headline result = map of ~1,000 random chemistries; designed chemistry only as labelled existence proof.
- [ADR-0005](adr/0005-minimal-laws.md) — 2026-12-18 — Minimal laws; complexity from combinatorics; laws added only when an experiment shows the need.
- [ADR-0006](adr/0006-license.md) — 2026-12-18 — Apache-2.0 license.
- [ADR-0007](adr/0007-project-conventions.md) — 2026-12-18 — Lab log, handoffs, ADRs, preregistered experiments, local master dashboard.
- [ADR-0008](adr/0008-skills-and-tools.md) — 2026-12-18 — No new skills yet; graphify deferred; subagent model routing.
- [ADR-0009](adr/0009-energy-source-and-moves.md) — 2026-12-18 — v0.1 driven only by hot vents (temperature landscape); moves are Form, Break, Swap; transition-state kinetics.
- [ADR-0010](adr/0010-spec-v0.2.md) — 2026-12-19 — Spec v0.2: unbounded core, angle traits with neutral (indefinite) forms, bounded bonds, specific catalysis, explicit proposal rules, Sekimoto heat. Exp-001 amended before any run.
- [ADR-0011](adr/0011-bounded-stiff-core.md) — 2026-12-19 — Spec v0.2.1: the v0.2 core exploded the integrator; switch to a stiff harmonic core (A=100), Δt stays 0.001.
- [ADR-0012](adr/0012-integrator.md) — 2026-12-19 — Spec v0.2.2: exp-001 A1 failed on Euler–Maruyama bias; switch motion to the Leimkuhler–Matthews scheme (same cost, second-order invariant measure).
- [ADR-0013](adr/0013-m2-gate.md) — 2026-12-19 — exp-001 A2 passed 6/7 (all direct law tests) and failed stationarity on 1 test (slow relaxation); stands as a fail. Oracle accepted for equilibrium physics; twins and longer warm-ups mandatory; OLS t-tests for trends.
- [ADR-0014](adr/0014-reproducibility-scope.md) — 2026-12-19 — Bit-exact replay holds per device (fast-math on Metal); the CPU oracle is the cross-platform bit-exact reference; the engine must agree statistically; precision rules added to spec §10.
- [ADR-0015](adr/0015-reaction-rate-per-time.md) — 2026-12-19 — Spec v0.2.3: exp-002 showed reaction speed scaled with 1/Δt; attempts now defined per unit time (k_att = 100/τ, p_att = k_att·Δt). Identical at Δt 0.001.
- [ADR-0016](adr/0016-compartment-detector.md) — 2026-12-19 — Compartment detector: 0.25σ grid, 8-connected space with supercover walls, torus exterior rule; atoms-as-walls only as a leading indicator.
- [ADR-0017](adr/0017-v03-candidate-bending-noncrossing.md) — 2026-12-19 — REJECTED (not demonstrated, exp-005 A/A1): bending stiffness + non-crossing bonds hinder ring closure; spec stays v0.2.3.
- [ADR-0018](adr/0018-2d-compartment-strategy.md) — 2026-12-19 — 2D compartment strategy: amphiphile vesicles are geometrically disfavoured in 2D; pursue covalent rings (kinetic scaling test, then possible prior change) and strictly defined condensates; orientation law deferred.
- [ADR-0019](adr/0019-prior-bond-scale.md) — 2026-12-19 — REJECTED (exp-009: best arm 3/48 ring-persistent vs 20% needed; Ember review agrees): raising B₁ and/or G₀ uniformly cannot give rings the bond-strength contrast they need; spec stays v0.2.3; covalent-ring route parked.
- [ADR-0020](adr/0020-decision-review-and-experiment-value.md) — 2026-12-19 — Process: every major decision (ADR, spec change, preregistration, headline interpretation, queue change) gets an independent Ember review before adoption; experiments must state the decision they inform, an outcome→action table, a compute budget and a pilot/stopping rule. Strategy in docs/STRATEGY.md.
- [ADR-0021](adr/0021-energy-carrier.md) — 2026-12-19 → decided 2026-12-20 — Option (a) REJECTED by exp-012a (B8 ℓ 2.23σ, A8 0.72σ < 4.7σ; Ember: agree): catalysis limits carrier lifetime, so an excited-state carrier law is shown to be needed (ADR-0022, uncatalysed decay). Originally proposed: The drive reaches only 0.81σ (exp-010b). First option: an energy carrier from kinetic stability alone (raise G₀/G₀ₛ, with or without stronger κ₀; no new law, spec v0.2.4). If no arm reaches ℓ ≥ 4.7σ, an excited-state law is shown to be needed. Ember review: agree with changes, applied.
- [ADR-0022](adr/0022-excited-state-carrier.md) — 2026-12-20 — PROPOSED (spec v0.3): excited-state carrier. Each atom has a state e ∈ {0,1} with a drawn E*_t. A separate channel runs uncatalysed flips (G_x = 8) and coupled Form/Break that spends or makes excitation, with its barrier lowered only by the single best catalyst. With p_x = 0 it nests v0.2.3 exactly. Ember: agree with changes (R1 catalysed-decay loop fixed via the max-catalyst rule). Accepted only after the oracle tests pass.
