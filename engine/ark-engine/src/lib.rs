//! ARK GPU engine (spec v0.2.2), phase 1: motion only, bonds static.
//!
//! Module map:
//!   gpu       backend boundary (adapter selection, device tuning)
//!   sim       GPU buffers, pipelines and the step loop (kernels in shaders/engine.wgsl)
//!   philox    §10.1 Philox4x32-10 + §10.4 fixed point (CPU mirror of the kernels)
//!   state     oracle-compatible export format (engine/tools/export_oracle_state.py)
//!   observe   CPU-side float64 checks and observables
//!   validate  comparisons against the oracle
//!   rundir    runs/<id>/ output contract (as oracle/ark_oracle/run.py)
pub mod gpu;
pub mod observe;
pub mod philox;
pub mod rundir;
pub mod sim;
pub mod state;
pub mod validate;
