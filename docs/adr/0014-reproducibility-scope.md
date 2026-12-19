# ADR-0014: Reproducibility scope, and engine precision rules

- Date: 2026-12-19 · Status: accepted · Evidence: engine phase 1 validation (Opus agent)

## Context
wgpu always compiles Metal shaders with fast-math, and an NVIDIA GPU will round differently. Bit-identical results across devices are therefore not achievable for the GPU engine, and the planned bit-exact "oracle f32 mode" (spec §10.4) is impractical. Engine phase 1 is bit-reproducible on one device, across workgroup sizes, chunking and reordering, and statistically identical to the oracle: mean U z = −0.04, g(r) χ²/dof 0.92.

## Decision
1. **Bit-exact replay holds per (engine build, backend, device).** A run is identified by spec version, chemistry seed, run seed, git commit **and the device string** (recorded in config.json).
2. **The CPU oracle is the cross-platform bit-exact reference.** The engine must agree with it *statistically*. The bit-exact oracle f32 mode is dropped.
3. Every published claim is backed by results that hold across seeds, never by one trajectory. Device-specific rounding can't change conclusions.
4. Precision rules added to spec §10 (clarifications, no physics change):
   - f32 normals use Box–Muller on u24(w0) and u24(w2).
   - L must be exactly representable in f32.
   - The engine ledger is exact int64 fixed point (quantum 2⁻³² kT, truncate toward zero). An independent float64 recompute must agree to ≤ 1e-6 relative.
   - Accumulators are re-based before 2⁶² (to be implemented in phase 2).
   - Integer atomics are allowed only where a later deterministic sort erases their ordering.
