# exp-002: First driven universes (pilot)

- Preregistered: 2026-12-19, before any driven run · Spec version: v0.2 · Track: B (random chemistries), pilot
- Runs only after exp-001 passes. If exp-001 fails, this waits.

## Question
When hot vents drive random v0.2 chemistries, does anything differ from the same chemistry at equilibrium beyond what thermophoresis alone explains? And what do driven universes look like? This also produces the first visual samples.

## Hypothesis (honest predictions)
- H1 (physics check): every driven run has positive mean entropy production; every equilibrium twin is consistent with zero.
- H2: most chemistries show no qualitative difference between driven and equilibrium runs beyond vent depletion and more bond turnover near vents.
- H3: a minority (1 to 3 of 12) show a measurable driven difference in molecular organisation (distinct molecule count, largest-molecule size or mean molecule size outside the 3-SE band of the equilibrium twin).
- No compartments are expected in v0.2 (see spec §12).

## Setup
- Chemistries: random, chemistry seeds 101–112 (12 chemistries, §3.5 prior).
- N = 4,000, density 0.4, Δt = 0.001, 3×10⁵ steps (300 τ), run seed 1.
- Three conditions per chemistry:
  - (D) driven: two vents, T_v = 3, R_v = 8, at (L/4, L/4) and (3L/4, 3L/4).
  - (E) equilibrium twin: same, with T_v = 1.
  - (M) motion-only control: driven, with reactions off (p_att = 0).
- Observables every 1,000 steps (§11.2). Render frames every 2,000 steps for the D runs; GIF samples.

## Measurements
1. Mean entropy production rate over the second half (block-bootstrap SE).
2. Over the second half, compare D against E: molecule size distribution, distinct molecule hashes, largest molecule, bonds by type pair, and Break events per unit time.
3. Density profile against distance from the vent centre: D vs M, to separate thermophoresis from chemistry.
4. Preliminary outcome label per D run: gas (mean molecule size < 1.5), gel (largest molecule > 50% of atoms), clusters (between). Also note anything visibly persistent and non-equilibrium.

## Pass / fail
- H1 is a hard physics check: a driven run with mean entropy production ≤ 0 beyond 3 SE, or an equilibrium twin away from zero beyond 3 SE, is a bug.
- H2 and H3 are predictions; the result records which held.

## Amendment A1 — 2026-12-19, before any driven run

Reason: oracle probes show the Euler–Maruyama integrator residual R (spec §8.1) is systematically positive, about 2×10⁻⁴ kT per atom per step at Δt = 0.001, and falls roughly as Δt^2.6. Entropy production built from Sekimoto heat alone therefore carries a bias of about +R/T even at equilibrium, so H1's "equilibrium twin consistent with zero" would fail for a numerical reason, not a physical one.

The H1 check is now:
- (a) Σ̇_env(D) − Σ̇_env(E) > 0 beyond 3 SE for every chemistry. The twin cancels the shared integrator bias.
- (b) Σ̇_env(E) agrees with ⟨R⟩/T₀ within 3 SE, which confirms the bias is fully explained.
- (c) A spot check on 2 chemistries at Δt = 0.0005 confirms that the D − E difference is stable under halving Δt (within 20%).

## Deviations

### D1 — 2026-12-19: proceeding although exp-001 did not pass
This experiment was gated on exp-001 passing. exp-001 A2 passed 6/7, including both direct detailed-balance tests (3, 4), and failed stationarity on one test (slow relaxation). Per ADR-0013, the oracle's equilibrium physics is accepted as validated and exp-002 proceeds.
- Its D-versus-E twin design already controls for slow relaxation: both start from the same state and chemistry.
- Every claim of a driven difference must exceed the E-twin's own second-half drift.

### D2 — 2026-12-19 06:30: results. H1 FAILED on part (c); H2 held; H3 did not hold. Full numbers in result.json
- 40 runs, no invariant violations (12,040 checks). Spot-check chemistries were 101 and 102, chosen before running.
- **H1(a) pass, 12/12.** Σ̇(D) − Σ̇(E) = 39–161 k_B/τ (6–42 SE).
- **H1(b) pass, 12/12.** Σ̇(E) equals the integrator residual Ṙ/T₀ within 3 SE (z −0.2 to +1.0).
- **H1(c) FAIL.** Chemistry 101 changes by 9.8% (pass). Chemistry 102 changes by 33% (fail, about 4.7σ).
  - Cause found: spec §6 runs one reaction sweep per motion step, so halving Δt doubles reaction attempts per τ. Measured Break rates per τ double (102 D: 470 → 855).
  - The check therefore compared two different reaction speeds, not integration error. This is a **spec flaw**: kinetics weren't Δt-invariant. Fixed in ADR-0015 (spec v0.2.3). The verdict stands as recorded.
- **Driving raises bond turnover in all 12 chemistries** (Break rate in D vs E: z +3.8 to +56, typically 1.1–2×). It is claimed in 11; one twin drifted too much.
- **H2 held:** 7 of 12 show no organisation difference.
- **H3 did not hold:** 5 of 12 (102, 104, 105, 106, 108) show small organisation differences (1–10% in distinct hashes or mean molecule size), more than the 1–3 predicted. Largest-molecule size never differs.
- **Thermophoresis control:** all vents are depleted in both D and M. D's core density differs from M's in 8 of 12 chemistries. In clustering chemistries (110, 111, 112, 105), D builds a dense rim outside the vents (up to 1.4× bulk at r ≈ 14σ) that is weaker or absent in M. This is the clearest chemistry-specific driven pattern.
- **Outcome labels (D):** 3 gas (106, 107, 108), 9 clusters, 0 gel. No compartments, as predicted.
- **Follow-up:** exp-002b re-tests Δt invariance under v0.2.3.
