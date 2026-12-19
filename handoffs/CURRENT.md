# Current state — 2026-12-19 05:40

## Where we are
- **Spec v0.2.2:** the laws (ADR-0010…0012) plus precision rules in §10.6 (ADR-0014).
- **M2 closed with a caveat (ADR-0013).** exp-001 A2 passed every direct law test and failed stationarity on 1 of 153 tests (slow relaxation). It stands as a fail. Twins and long warm-ups are mandatory from now on; trend tests use OLS t(n−2) with Holm.
- **exp-002** (hot-vent pilot, 12 chemistries × D/E/M, plus Δt spot checks) is running. An Opus agent runs `oracle/scripts/exp002.py` and will write the result and media.
- **Engine:** phase 1 (motion + forces on Metal) is committed and validated (ADR-0014). Phase 2 (GPU reactions via spatial colouring, rendering, re-basing) is in progress with an Opus agent.
- **Dashboard:** http://127.0.0.1:8420.

## Next
1. Record exp-002 results honestly (H1/H2/H3); put samples on the dashboard.
2. Commit and validate engine phase 2 (detailed balance on GPU; statistics against the oracle).
3. Preregister exp-003: the random-chemistry pilot sweep on the GPU engine (Track B, ~100–200 chemistries, twins, outcome classifier).
4. M3: compartment detector (§11.3) and benchmark against Cabaret.
5. Queued low priority: exp-001b relaxation bracket.

## Traps
- `.git` writes, port binding and Metal GPU access all need the sandbox disabled.
- numba's cache is keyed by a source hash. If results look stale, clear `oracle/ark_oracle/__pycache__`.
- Detached long runs must be launched outside the sandbox, or they die when the shell exits.
- Engine replay is bit-exact only on the same device (fast-math).
