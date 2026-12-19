# Current state — 2026-12-19 02:00

## Where we are
- M0 done. M1 done: spec v0.2.1 (v0.1 failed review → v0.2 → core fix v0.2.1; ADR-0010, ADR-0011).
- M2 active: the oracle is committed (28/28 tests). The full exp-001 run, as preregistered (amendment A1), is running in the background: `oracle/scripts/exp001.py --workers 11`, log in `runs/exp001-full.log`.
- The dashboard runs on http://127.0.0.1:8420 (started from the main session, outside the sandbox).

## Expected next
1. exp-001 will likely FAIL check 3 (logit threshold 30·Δt is too tight; measured about 50·Δt, from Euler bias in the stiff core) and check 4 (the summed block-bootstrap χ² is mis-specified: per channel it is (20/19)·F(1,19), mean 1.18). Record the failure honestly in Deviations, then amend (A2) with justification, rerun, and write an ADR if any physics changes.
2. exp-002 (36 runs, hot vents): only after exp-001 passes. It will produce the first real samples.
3. Day 2: pilot random-chemistry sweep; start the Rust/wgpu engine (M4, Opus agent), validated against the oracle.
4. Day 3: GPU scale-up, M3 compartments, the first Track B map.

## Traps
- `.git` writes and port binding need the sandbox disabled.
- numba's disk cache ignores edits in other modules; the oracle keys its cache by a source hash. If results look stale, clear `oracle/ark_oracle/__pycache__`.
- The integrator residual R is systematically positive (about 2×10⁻⁴ kT per atom per step at Δt 0.001). Entropy-production checks must be differenced against an equilibrium twin.
- Set A at B = −1.04 is about 33% bonded, not 50% (ideal-gas estimate agrees; harmless).
