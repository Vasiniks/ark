//! ARK GPU engine (spec v0.2.3): motion (§5) and reactions (§6) on the GPU.
//!
//! Module map:
//!   gpu       backend boundary (adapter selection, device tuning)
//!   sim       GPU buffers, pipelines and the step loop (kernels in shaders/engine.wgsl)
//!   philox    §10.1 Philox4x32-10 + §10.4 fixed point (CPU mirror of the kernels)
//!   state     oracle-compatible export format (engine/tools/export_oracle_state.py)
//!   observe   CPU-side float64 checks and observables (molecules, WL hashes)
//!   render    PNG frames / mp4 for samples (palette of oracle render.py)
//!   validate  comparisons against the oracle
//!   rundir    runs/<id>/ output contract (as oracle/ark_oracle/run.py)
pub mod gpu;
pub mod observe;
pub mod philox;
pub mod render;
pub mod rundir;
pub mod sim;
pub mod state;
pub mod validate;

/// Spec version implemented by this engine (v0.2.3: p_att = k_att·Δt, ADR-0015).
pub const SPEC_VERSION: &str = "v0.2.3";
/// Recorded instead of SPEC_VERSION when the proposed ADR-0022 excitation law is on
/// (oracle config.py SPEC_VERSION_EXCITATION). With it off the dynamics are v0.2.3 bit for bit.
pub const SPEC_VERSION_EXCITATION: &str = "v0.3-draft";
