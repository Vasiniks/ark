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

## Amendment A1 — 2026-12-19, before any exp-004 run
Interpretation choices fixed before results exist:
- **Lifetime** = number of consecutive snapshots × 5 τ; the true value lies within ±5 τ. Events shorter than 5 τ aren't resolved. H2 uses the Kaplan–Meier median over all tracks, with a split or merge ending a track; KM with splits and merges censored, and the plain median, are also reported.
- **H3 held** if D > E in at least 3 of 4 seed pairs; pooled sums are reported too.
- **Crossing check** counts bond pairs with at least one end on the compartment boundary, so other molecules' bonds crossing the wall are included.
- **Timing:** about 55–65 min per oracle run, not the 20–30 min estimated; all 8 run in parallel.
- **Launch:** an automated permission check blocked the agent's detached launch. The owner approved, and the runs were launched on 2026-12-19 at about 08:00 EST (8 workers, CPU).

## Deviations
(none yet)

## Result — 2026-12-19 09:28: hard checks pass; H1 held, H2 held, H3 did not hold (result.json)
- **Hard checks:** 5,608 ledger checks with 0 violations; the detector stayed read-only over 1,128 calls (sha256 checks).
- **H1 held:** compartments (bond walls, 0.25σ, ≥ 20σ²) appear in 4/4 D runs and also in 4/4 E runs.
  - D runs: 14–29 of 141 snapshots contain one.
  - E runs: 15–29.
  - Median area about 24σ² (about 30σ² to the wall centre line); max 38σ² in s1-D.
- **H2 held, strongly:** 209 tracks, Kaplan–Meier median lifetime 5.0 τ. That is one snapshot interval, the detector's resolution limit, so the true lifetimes are probably shorter. The longest track lasted one snapshot in every D run checked. Only 2 tracks were censored at a run end.
- **H3 did not hold:** D > E in only 1 of 4 seed pairs; pooled compartment-time is D 10,384 vs E 12,052 σ²·τ. Driving does not increase compartments.
- **What they are (frames inspected):** transient voids inside dense, bonded multi-type flocs. Each is enclosed by one large branched molecule (88–232 atoms) whose cycles close briefly. They are not membrane-bounded vesicles.
  - Interior composition differs from the exterior (types 1 and 2 are absent inside; pooled G-test p ≈ 1e-19). The test pools non-independent snapshots, and the difference most likely reflects the composition of floc interiors, not selective enclosure.
  - Crossing bonds occur on 6 of 20 compartment boundaries in s1-D, so some closures rely on v0.2's crossable bonds.
- **Interpretation:** the single compartment found in exp-003 is the same phenomenon: a common, momentary pocket in a dense floc, equilibrium in origin (the E twins have as many). Spec v0.2.3 has not produced persistent compartments here, as §12 predicted.
- **Detector follow-up (not decided):** the current definition counts floc pockets. A stricter compartment criterion (e.g. a dilute interior relative to the wall, or persistence ≥ k snapshots) should be considered before the M3 benchmark.
