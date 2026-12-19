# Engine phase 2 report (Opus agent, 2026-12-19)

GPU reactions (Form/Break/Swap, catalysis, transition-state acceptance) via spatial colouring. Reaction cells are at least 2·r_react wide, 2×2 or 3×3 colours, sequential §6.2 order within a cell. Event counters and ledger re-basing; CPU molecule observables; PNG/mp4 rendering; spec v0.2.3.

## Validation
- **Detailed balance** (frozen positions, cluster tiled across colour boundaries, 95 states): pooled TVD 0.004 against exact Boltzmann at T = 1 and T = 2.5, with 4 or 9 colour classes.
- **Set A against the oracle:** bonded fraction 0.3351 ± 0.0004 vs 0.3362 ± 0.0008 (z −1.28); against exp-001, z +0.91. P(bonded|r) χ²/dof 0.78.
- **Random chemistry 1 against the oracle:** type-pair bonds χ²/dof 1.35 (16 pairs); size classes χ²/dof 1.13; U z −0.84.
- **Determinism:** bit-identical across all launch and tuning variations, on one device.

## Benchmark (M2 Pro), full step

| N | steps/s |
|---|---|
| 10⁴ | 3,621 |
| 10⁵ | 1,553 |
| 10⁶ | 217 |

At small N the reaction kernels are latency-bound.
