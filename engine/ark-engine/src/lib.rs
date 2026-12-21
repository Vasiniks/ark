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
/// Recorded when the ADR-0023 kinetic-lock law is on with arm F and without light (oracle config.py
/// SPEC_VERSION_KINETIC_LOCK), with or without the excitation law. With G1 = 0 and arm A the
/// dynamics are v0.3 bit for bit (§6.9).
pub const SPEC_VERSION_KINETIC_LOCK: &str = "v0.4-draft";
/// Spec v0.4 "Run label" (ADR-0023 accepted with arm A, 2026-12-20; oracle config.py
/// SPEC_VERSION_LOCK_A): a run with the lock on and arm A is labelled v0.4. Arm F without
/// light keeps SPEC_VERSION_KINETIC_LOCK (arm F was adopted only together with light, spec v0.6).
pub const SPEC_VERSION_LOCK_A: &str = "v0.4";
/// Recorded when the ADR-0024 light law is on without the full v0.6 set (oracle config.py
/// SPEC_VERSION_LIGHT; it needs the excitation law). With it off the dynamics are the run's other label
/// bit for bit (§6.10).
pub const SPEC_VERSION_LIGHT: &str = "v0.5-draft";
/// Spec v0.6 "Run label" (ADR-0024 light and ADR-0025 arm F, accepted as a pair 2026-12-21; oracle
/// config.py SPEC_VERSION_V06): excitation, kinetic lock with arm F, and light, all on.
pub const SPEC_VERSION_V06: &str = "v0.6";

/// The spec label of a run (oracle config.spec_version_for): v0.6 with excitation, the lock with arm F
/// and light all on, v0.5-draft with light otherwise, else v0.4 with the kinetic lock and arm A,
/// v0.4-draft with the lock and arm F, else v0.3-draft with the excitation law, else v0.2.3.
pub fn spec_version(law_excitation: bool, law_kinetic_lock: bool, lock_arm: &str, law_light: bool) -> &'static str {
    if law_light {
        if law_excitation && law_kinetic_lock && lock_arm.eq_ignore_ascii_case("F") {
            SPEC_VERSION_V06
        } else {
            SPEC_VERSION_LIGHT
        }
    } else if law_kinetic_lock {
        if lock_arm.eq_ignore_ascii_case("A") {
            SPEC_VERSION_LOCK_A
        } else {
            SPEC_VERSION_KINETIC_LOCK
        }
    } else if law_excitation {
        SPEC_VERSION_EXCITATION
    } else {
        SPEC_VERSION
    }
}
