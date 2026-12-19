# Compute stack research (Ember agent, 2026-12-18)

Question: what runs a 2D bonded-particle chemistry fast on an M2 Pro, deterministically, and moves to NVIDIA later?

- Taichi: Metal backend tier-2, open GPU-hang and 4 GB bugs (taichi#8762, #8775), low maintenance. Avoid.
- JAX: jax-metal abandoned and incompatible with recent JAX (jax#34109). Avoid.
- NVIDIA Warp: CPU-only on macOS. Third-party warp-metal is incomplete (no 64-bit atomics).
- PyTorch MPS: maintained, but awkward for custom bond rules.
- Apple MLX: maintained; custom Metal kernels with atomics (mx.fast.metal_kernel). Apple-only.
- Rust + wgpu: maintained; Metal natively, Vulkan on NVIDIA, WebGPU in browsers. Integer atomics stable; no float atomics, which suits determinism. Proven pattern: count per cell, prefix sum, scatter, gather-only force pass.
- Slang: promising cross-compiler, Metal/WGSL targets still experimental.

Decision: ADR-0002.
