# Current state — 2026-12-19 08:10

## Where we are
- **Spec v0.2.3** (ADR-0010…0015). Oracle (Python, CPU) and engine (Rust/wgpu, Metal) both implement it and are validated against each other. The engine does 3.6k full steps/s at 10⁴ atoms and 217 at 10⁶.
- **Experiments:**
  - exp-001: FAIL 6/7 (slow relaxation; ADR-0013).
  - exp-002: H1(c) FAIL → found the Δt-kinetics flaw → v0.2.3. Drive raises entropy and bond turnover in 12/12; vent rims seen.
  - exp-002b: PASS (Δt invariance; caveat for network chemistries).
  - **exp-003 RUNNING:** random-chemistry map pilot, 120 chemistries × D/E twins on the GPU, many hours. The engine agent launched it detached; run dirs are runs/exp-003-*. When all 240 runs are done, run the analysis command recorded in engine/tools (see the agent's report in lab/LOG.md), then record the result and P1–P4 in the README.
- **M3 started:** a compartment detector (§11.3) is being built by an Opus agent in oracle/ark_oracle/compartments.py.
- **Dashboard:** http://127.0.0.1:8420.

## Waiting for the owner
exp-004's launch was blocked by the automated permission check. To start it (about 1–1.5 h, CPU only, resumable):
```
cd /Users/admin/Documents/GitHub/ark/oracle && mkdir -p ../runs/exp004-logs && NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 nohup .venv/bin/python scripts/exp004.py run --workers 8 > ../runs/exp004-logs/run.log 2>&1 < /dev/null &
```
Afterwards: `NUMBA_NUM_THREADS=4 .venv/bin/python scripts/exp004.py analyze`

## Next
1. When exp-003 is done: analyse, record honestly, put samples on the dashboard.
2. M3: detector, then preregister exp-004 (can v0.2.3 make compartments? Track A designed amphiphile chemistries plus detector scans of exp-003 runs). §12 predicts no; a no means v0.3 candidates (angle stiffness, bond excluded volume), each with an ADR.
3. Low priority: exp-001b relaxation bracket.

## Traps
- `.git` writes, port binding, Metal access and detached runs all need the sandbox disabled.
- Commit with explicit paths while agents are editing other folders.
- Do NOT cargo build/test in engine/ while exp-003 runs (runner uses target/release/ark-engine). After it finishes: cargo test, regenerate DB fixtures at p_att ≤ 0.2.
- numba's cache is keyed by a source hash. Engine replay is bit-exact per device only.
