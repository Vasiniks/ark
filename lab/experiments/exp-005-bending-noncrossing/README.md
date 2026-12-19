# exp-005: Does bending stiffness + non-crossing make compartments persist? (decides ADR-0017)

- Preregistered: 2026-12-19, before any implementation run · Spec: v0.2.3 + ADR-0017 candidate terms behind a flag · Oracle (CPU), with the engine only if needed for throughput · Detector: ADR-0016

## Question
With the ADR-0017 terms switched on, do random chemistries form compartments that persist far beyond the ≤ 5 τ floc pockets of v0.2.3?

## Part A — mechanism check (Track A, labelled existence probe, hand-designed)
- One type, valence 2, κ = 20 kT, ψ₀ = 150° (favouring 12-rings), strong bond formation (G₀ and pair energies chosen so that most atoms are bonded).
- N = 2,000, E condition (uniform T = 1), 200 τ, snapshots every 1 τ.
- Purpose: confirm the implementation can produce persistent closed rings at all. It is not evidence about random chemistry.
- **Pass:** at least 1 compartment track lives ≥ 50 τ.

## Part B — the test (Track B)
- The 120 exp-003 chemistries (seeds 1001–1120) under the drawn ADR-0017 terms (κ_t, ψ₀_t drawn with a separate Philox purpose id, so v0.2.3 draws are unchanged).
- Paired controls: the same chemistries with the terms off (κ = 0, no segment repulsion).
- N = 2,000, density 0.4, D condition (4 vents scaled to the box), 300 τ.
- Snapshots every 1 τ for the second half (lifetimes resolved at 1 τ).
- Throughput sets the platform: engine if ported, else oracle at about 1 h per run, split into batches.

## Measurements
Per run: compartment tracks (bond walls, 0.25σ, ≥ 20σ²), lifetime distribution, longest track, compartment-time, interior retention (the fraction of interior atoms at birth still inside after 20 τ), and crossing bonds on boundaries (should drop to about 0).

## Decision criterion (fixed now)
- **Accept ADR-0017 (→ spec v0.3)** if, in Part B, at least 3 of 120 chemistries have a compartment track ≥ 50 τ with the terms on, AND the number of such chemistries with the terms on exceeds that with the terms off (exact one-sided binomial test on discordant pairs, p < 0.01).
- **Reject** if Part A passes but Part B fails: the mechanism works, but random draws don't reach it, which is useful map information.
- **If Part A fails:** the implementation or mechanism is in doubt. Debug before Part B; that does not count as a rejection.

## Predictions (mine, recorded)
- Part A passes.
- Part B: 2–15 chemistries show tracks ≥ 50 τ; the controls 0–1.

## Deviations
(none yet)
