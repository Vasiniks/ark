# exp-009: Which prior constants let random chemistries hold covalent rings? (decides ADR-0019)

- Preregistered: 2026-12-19 16:16 EST, before any run · Spec v0.2.3 with candidate constants · Oracle · Track B (random chemistries)

## Setup
- 48 random chemistries, seeds 1001–1048 (§3.5 draws; the energy tables are rescaled, not redrawn).
- Four arms:
  - **base:** B₁ 4, G₀ 4, G₀ₛ 3 (plain v0.2.3);
  - **G:** B₁ 4, G₀ 7, G₀ₛ 6;
  - **B:** B₁ 8 (s_B = 2), G₀ 4, G₀ₛ 3;
  - **BG:** B₁ 8, G₀ 7, G₀ₛ 6.
- 192 runs. N = 2,000, density 0.4, E (uniform T = 1), 600 τ, snapshots every 1 τ over 300–600 τ. Run seed 1, 8 CPU workers.

## Measurements
- **Ring persistence:** exp-006 tracker (chordless rings ≥ 18 atoms, exact bond set). A chemistry is ring-persistent if some track lasts ≥ 100 τ.
- **Turnover:** Break events per bond per τ over 300–600 τ, as a per-chemistry median.
- **Also:** bonded fraction, gel fraction (largest molecule > 50% of atoms), ADR-0016 compartments, and interior occupancy of persistent rings.

## Predictions (from the exp-008 rule; mine)
Ring-persistent fractions: base 0%; G ≤ 10%; B ≤ 15%; BG ≥ 25%. Turnover at G₀ = 7 is about 20× lower than base.

## Decision (fixed now)
- Select the arm with the smallest change (order: G, B, BG) that has a ring-persistent fraction ≥ 20% (Wilson lower bound not required) **and** median turnover ≥ 0.01 Breaks per bond per τ.
- Selected arm → ADR-0019 accepted with those constants → spec v0.3.
- No arm qualifies → ADR-0019 rejected.
- Gel fraction is reported. If the selected arm has > 50% gels, the decision is flagged for review instead of adopted.

## Deviations
(none yet)
