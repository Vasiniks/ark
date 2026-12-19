# exp-007c: Is attraction strength (ε₀) what stops v0.2.3 from holding a vesicle?

- Preregistered: 2026-12-19 15:25 EST, before any run · Spec v0.2.3 with ε scaled (Track A, labelled) · Oracle · follows exp-007b (pre-built vesicles dissolved within about 10 τ at ε ≤ 1.5 kT)

## Setup
- Exactly the exp-007b P arm: the same pre-built ring (lumen radius 6σ, 40 + 59 trimers), the same 901 outside trimers, θ_H = 3π/4, reactions off, N = 3,000, density 0.4, T = 1, 500 τ, snapshots every 1 τ from t = 0.
- New factor: s_ε ∈ {2, 3}, multiplying all ε_ab (so ε_TT = 3.0 or 4.5; ε_HH = 0; ε_HT = −2.1 or −3.2).
- Bending off / on (κ = 10, ψ₀ = π). Seeds 1 and 2. 8 runs.

## Hard checks
Invariants, plus **no core collapse**: the maximum number of atoms within 1σ of any atom must stay ≤ 7. The ADR-0011 lattice analysis says ε = 3 sits at the stability margin of the A_r = 100 core; ε = 4.5 may collapse. If it does, that arm is void and reported as such.

## Criterion (the same as exp-007b)
A (s_ε, bending) arm **holds** if both seeds keep the initial head-lined vesicle track ≥ 200 τ.

## Predictions (mine)
- s_ε = 2: the ring survives longer than at s_ε = 1 but < 200 τ.
- s_ε = 3: holds, unless the core collapses.

## Consequence (fixed now)
- **An arm holds without collapse:** the missing ingredient is attraction strength, a constant. Next: an ADR proposing a revised ε₀ (with a core-stability analysis), then a Track B test of whether random chemistries at that ε₀ form amphiphiles and vesicles. No orientation law.
- **No arm holds:** the orientation (Janus) law ADR is written next.

## Deviations
(none yet)
