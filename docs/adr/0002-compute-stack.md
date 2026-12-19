# ADR-0002: Python oracle + Rust/wgpu engine, M2 Pro first

- Date: 2026-12-18 · Status: accepted

## Context
Dev machine: Apple M2 Pro, 19-core GPU, 16 GB unified memory, Metal, no CUDA. Owner also has an RTX 5070 (12 GB), not usable yet. Research (docs/research/2026-12-18-compute-stack.md): Taichi's Metal backend is flaky, jax-metal is abandoned, Warp is CPU-only on macOS, MLX is Apple-only.

## Decision
- **Oracle**: Python + NumPy (Numba where hot), CPU, small (≤10⁴–10⁵ atoms), written for clarity. It is the reference every engine kernel is tested against.
- **Engine** (from M4): Rust + wgpu compute shaders. Metal on the M2 Pro now; the RTX 5070 later via Vulkan, with no physics rewrite. All GPU code sits behind one backend boundary.
- Max efficiency on the M2 Pro first: unified memory (no copies), workgroup sizes and data layouts tuned for Apple GPUs.

## Alternatives rejected
MLX (Apple-only: moving to the 5070 = rewrite). Taichi/JAX-metal (maintenance risk). Native Metal (rewrite to move).
