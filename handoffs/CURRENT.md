# Current state — 2026-12-18 23:45

## Where we are
M0 (setup) done. M1 (spec v0.1) drafted; adversarial review pending. M2 (Python oracle + exp-001) next.

## Next steps
1. Adversarial review of spec v0.1 → apply fixes → bump to v0.1.1 if needed (ADR if the physics changes).
2. Oracle in `oracle/` (Opus agent): implement spec v0.1 plus invariant tests.
3. Run exp-001; write result.json and media.
4. First driven runs (hot vents) for visual samples; preregister exp-002 first.
5. Keep `lab/status.json`, `lab/LOG.md` and this file current; run the dashboard on port 8420.

## Open questions
- Is Euler–Maruyama at Δt = 0.005 accurate enough for the exp-001 thresholds? (exp-001 measures this.)
- Will v0.1 (no angle stiffness) ever make closed membranes in 2D? Unknown; that is exactly what M3 tests.

## Traps
- The sandbox blocks writing `.git` and binding local ports; git and server commands need the sandbox disabled.
- Python 3.14 is the system Python. Use uv with Python 3.12 for numba compatibility.
