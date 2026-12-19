# Engine phase 1 report (Opus agent, 2026-12-19)

Rust + wgpu, motion only (frozen bonds), Metal on the M2 Pro.

## Validation
- **Philox:** bit-exact against the oracle and Random123 (4,272 counters); normals within 1.4e-6.
- **Forces vs oracle:** relative RMS 1.3e-6; U relative error 2e-8.
- **Trajectories:** rms divergence 2.6e-5 after 100 steps.
- **Statistics** (N = 4,000, 8 seeds each, 2×10⁴ steps): mean U z = −0.04; Q and R z = −0.23 and +0.79; g(r) χ²/dof 0.92.
- **Determinism:** bit-identical across repeats, workgroup sizes, chunking and reorder schedules. The ledger is exact in fixed point.

## Benchmark
Steps/s at the best workgroup size (128 default):

| N | steps/s |
|---|---|
| 10⁴ | 11,900 |
| 10⁵ | 2,950 |
| 10⁶ | 330 |

Forces dominate at N = 10⁶; at 10⁴ the step is bound by dispatch overhead.

## Open items
- int64 accumulators overflow after about 5×10⁸ steps at N = 10⁶ (re-basing needed).
- Vulkan/RTX 5070 tuning is untested.
- Cross-device bit-exactness is impossible because of fast-math (ADR-0014).

## Setup notes
GPU access needs the sandbox disabled (Metal adapters are hidden). crates.io was blocked; the build used the local crate cache.
