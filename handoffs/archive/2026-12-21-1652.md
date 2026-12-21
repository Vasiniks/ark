# Current state — 2026-12-21 16:52 EST

## Where we are
- **Spec v0.6 is current** (docs/spec/spec-v0.6.md) = v0.4 + the catalysis cap (ADR-0025, arm F) + light (ADR-0024), adopted as a pair.
  - exp-015: with both, 3 of 6 self-catalysed chemistries store (1007, 1016, 1043), all replicated; the control 1034 also stores.
  - exp-016 row 4: with the cap and no light, 0 of those 3 store. Light alone failed its own bar (exp-014, 1 of 6).
  - Engine and oracle label such runs v0.6 since f2b0a60. Older F + light runs say v0.5-draft in the engine and v0.6-draft-FL in the export; the laws are the same.
- **exp-017 row 3:** no organisation on the blind seed-2 runs (O1–O3, and the patch ratio C).
- **The stock is small:** 18–56 far stored bonds per 10⁴ atoms. In 1016 and 1043 about 80% of losses are the light-coupled Break, the reverse of the making reaction (STRATEGY "Stock budget").
- **Owner principles:** report in plain goal terms, with no experiment numbers or statistics; keep laws simple and natural.
- **Process:** ADR-0020. Ember reviews every major decision; preregister before running.
- **Dashboard:** http://127.0.0.1:8420, a background task of the lead session. It stops when the session restarts: `python3 tools/dashboard/server.py --port 8420`.

## Running
- **exp-018 (density 0.2 and 0.8 against 0.4).** The six start states were launched at 16:50 (runs/exp-018-init.stdout, about 25 min).

## Next
With PY=oracle/.venv/bin/python, unsandboxed:
1. `$PY engine/tools/exp018.py build`, then `pilot`, then `smoke`. Put the pilot report into the README Deviations.
2. `nohup caffeinate -i $PY engine/tools/exp018.py run --set main --jobs 4 >/dev/null 2>&1 &` (12 runs, about 3 h).
3. `$PY engine/tools/exp018.py analyze --jobs 4`. Run seed 2 only for what fires.
4. Decide the row, get an Ember result review, update STRATEGY, status, LOG and this file.
5. If row 4: composition (drawn chemistries whose storing partners are abundant and unsaturated). No law change.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- ProcessPoolExecutor is blocked in the sandbox. Run `analyze --jobs 4` unsandboxed.
- A session restart kills the dashboard and the loop timer, but not detached runs.
- Far zone = 14.3σ from a vent centre (r_e 9.6 + 4.7), not 12.7σ.
- The z in result files comes from a t with few effective samples. Do not recover an SE as effect / z.
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- Commit with explicit paths. Use `date` for log times.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks.
- macOS photo analysis can steal the GPU. Use caffeinate. `ps` is blocked in the sandbox.
