# ADR-0003: Bit-reproducible runs

- Date: 2026-12-18 · Status: accepted

## Decision
- A run is fully identified by: spec version, chemistry seed, run seed, git commit.
- Randomness is counter-based (Philox4x32-10), keyed by (seed, step, atom id, purpose). No stateful global RNG.
- No floating-point atomics in anything that affects state; reductions use fixed order or integer accumulation.
- Reaction attempts are resolved in a fixed, seed-determined order so that two conflicting reactions never race.

## Consequences
Any run can be replayed exactly, which is required for paper claims and debugging. Costs some GPU speed.
