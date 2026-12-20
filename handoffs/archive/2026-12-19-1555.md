# Current state — 2026-12-19 15:55

## Where we are
- **Spec v0.2.3** is unchanged all day. ADRs up to 0018.
- **Track B map (exp-003):** the drive is real but organisationally weak; 90% of random chemistries form clusters.
- **The compartment hunt (M3):**
  - exp-004/006: rings and pockets break within ≤ 35 τ.
  - exp-005 → ADR-0017 rejected: bending stiffness hinders ring closure.
  - exp-007/007b/007c: amphiphiles make 2D micelles; even pre-built vesicles open, because 2D closure saves only two end caps.
- **ADR-0018 strategy:**
  - covalent rings, with lifetime ≈ e^{|B_min|+G₀}/(k n); the current prior gives about 6 τ for n = 20;
  - strict condensates (interior chemistry must differ and persist);
  - orientation law deferred.
- **In progress:** exp-008 (ring-lifetime scaling law) by the Opus agent.
- **Owner:** granted 24 h autonomy on 2026-12-19 at about 08:00 EST. Dashboard: http://127.0.0.1:8420.

## Next
1. exp-008 result. If it passes, write an ADR proposing prior constants (B₁ and/or G₀) for persistent rings, weighed against turnover, then a Track B sweep.
2. Condensate detector, using the strict criterion in ADR-0018.
3. Re-verify UNVERIFIED citations in docs/research before any paper use.
4. Engine: port the ring tracker and energy scalings if Track B sweeps need GPU throughput.

## Traps
- `.git` writes, port binding, Metal access and detached runs all need the sandbox disabled.
- Commit with explicit paths while agents edit other folders.
- Lab log times: use `date`. Several headings before 04:00 on 12-19 were estimates; a correction entry is in the log.
- macOS background photo analysis can steal the GPU (a ~26× slowdown seen once). Use `caffeinate -dims -w <pid>` for long runs.
- The single-cluster detailed-balance test runs at TVD 0.019 against a 0.02 tolerance at seed 1, in both oracle and engine (correlated samples).
