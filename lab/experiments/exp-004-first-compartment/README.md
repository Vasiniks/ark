# exp-004: Is chemistry 1004's compartment real, repeatable and persistent?

- Preregistered: 2026-12-19, after the detector found one compartment in a single final snapshot of exp-003-c1004-D, and before any lifetime data · Spec v0.2.3 · Detector: ADR-0016 · Track: B follow-up

## Question
Chemistry 1004 (random, §3.5 prior) closed one bonded ring enclosing about 31σ² in one driven run. Is that a fluke, or does this chemistry form compartments repeatably? How long do they last, and does driving matter?

## Hypotheses (predictions)
- H1: compartments (≥ 20σ², bond walls, 0.25σ) appear at some snapshot in at least 2 of 4 driven seeds.
- H2 (per spec §12 and the review prediction m4: walls are porous and bonds can cross, so expect transience): median compartment lifetime < 20 τ.
- H3: driven runs have more compartment-time (Σ area × duration over the second half) than their equilibrium twins. Predicted direction only; no magnitude.

## Setup
- Chemistry seed 1004, N = 10⁴, density 0.4, the same initial state as exp-003. D (4 vents, T_v = 3, R_v = 8) and E twins.
- Run seeds 1–4: 8 runs. The oracle runs on the CPU while exp-003 uses the GPU. Trajectories differ from the engine's; statistics are equivalent (ADR-0014).
- 7×10⁵ steps (700 τ). Bond and position snapshots every 5,000 steps (140 per run). D runs are rendered for samples.

## Measurements
Per snapshot: compartments (bond walls, 0.25σ), areas, interior composition, boundary molecules. Tracks: lifetimes (censored at the run ends), splits and merges. Compartment-time per run over the second half. Also recorded: atoms-as-walls at 0.25σ (leading indicator) and crossing bonds on the boundaries.

## Pass / fail
- **Hard checks:** invariants hold in all runs; the detector is read-only.
- **H1–H3** are predictions. Report exact numbers. If H1 fails (no repeats), the exp-003 compartment is recorded as a rare event, not as a property of the chemistry.

## Deviations
(none yet)
