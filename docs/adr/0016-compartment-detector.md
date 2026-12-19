# ADR-0016: Compartment detector defaults (observation layer only)

- Date: 2026-12-19 · Status: accepted · Evidence: detector tests (109) and scans of exp-002/exp-003

## Decision
Spec §11.3 is refined (this doesn't change the physics):
- **Grid spacing 0.25σ** (was 0.5σ). At 0.5σ the grid seals some real 1σ gaps (8 of 500 orientations), so one of the two compartments found at 0.5σ was a grid artefact.
- **Empty space is 8-connected, walls are conservative supercover segments** (the digital-topology (4, 8) pairing). It is leak-proof at any angle, and every closed ring is detected in 500/500 random placements.
- **Exterior** = the largest empty region plus every region that wraps the torus. A compartment is any other region with area ≥ 20σ².
- Reported alongside, never as the primary metric: atoms-as-walls at 0.25σ, as a "near-closed" leading indicator. Atoms-as-walls at 0.5σ is rejected as a metric: dense phases stop percolating, which creates spurious compartments.
- Tracking: Jaccard ≥ 0.3 between snapshots; lifetimes, splits and merges recorded.

## Consequences
Lifetimes need bond snapshots; runs that measure compartments must save them.
