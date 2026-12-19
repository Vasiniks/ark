# Current state — 2026-12-19 11:57

## Where we are
- **Spec v0.2.3** (ADR-0010…0015). Oracle (CPU) and engine (Metal GPU) are validated against each other; the engine enforces p_att ≤ 0.2 everywhere.
- **Results so far:**
  - exp-001: FAIL 6/7 (slow relaxation).
  - exp-002: found the Δt-kinetics flaw → v0.2.3.
  - exp-002b: PASS.
  - **exp-003 (120 random chemistries, GPU):** the drive is thermodynamically real in 120/120 but organisationally weak. 10% gas / 90% clusters / 0% gel, unchanged by the drive. No persistent structure.
  - **exp-004:** compartments are common but momentary floc pockets (median lifetime ≤ 5 τ); the drive doesn't help.
- **ADR-0016:** compartment detector defaults.
- **ADR-0017 (PROPOSED):** v0.3 candidate law = drawn bond bending stiffness + soft non-crossing bond segments. Basis: research note docs/research/2026-12-19-compartment-ingredients.md (citations partly unverified).
- **In progress:** an Opus agent is implementing the ADR-0017 terms in the oracle behind a flag (default off) and running exp-005 Part A (Track A mechanism check).
- **Dashboard:** http://127.0.0.1:8420. The owner granted 24 h autonomy on 2026-12-19 at about 08:00 EST.

## Next
1. Review the ADR-0017 implementation (flag-off bit-identity, detailed-balance enumeration, stability at Δt 0.001). Commit it. Record the Part A result.
2. If Part A passes, run exp-005 Part B (120 chemistries × on/off, N = 2000, 300 τ). Choose the platform from the measured throughput; porting the terms to the engine is an option.
3. Accept or reject ADR-0017 by the preregistered criterion → spec v0.3 or a negative result.
4. Later:
   - a stricter compartment criterion (dilute interior, persistence);
   - why the prior is 90% clusters (a §3.5 prior review);
   - exp-001b relaxation bracket.

## Traps
- `.git` writes, port binding, Metal access and detached runs all need the sandbox disabled.
- Commit with explicit paths while agents edit other folders.
- Lab log times: use `date`. Several headings before 04:00 on 12-19 were estimates; a correction entry is in the log.
- macOS background photo analysis can steal the GPU (a ~26× slowdown seen once). Use `caffeinate -dims -w <pid>` for long runs.
- The single-cluster detailed-balance test runs at TVD 0.019 against a 0.02 tolerance at seed 1, in both oracle and engine (correlated samples).
