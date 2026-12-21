# Current state — 2026-12-21 17:59 EST — PAUSED by the owner

**Do not start or resume runs until the owner says so.** No loop timer is set.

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

## Paused
- **exp-018 main (density 0.2 and 0.8 against 0.4)** was frozen at 17:59 with SIGSTOP. 0 of 12 runs are finished.
  - Runner 89625. Engines 89629–89632: 1007 and 1016 at density 0.2, F9 and F0, each at about 2.6–2.7 of 3.0 million steps.
  - The other 8 runs have not started.
  - No main result has been looked at. Only the step counters were read.
- **To resume** (unsandboxed):
  1. Check that the processes still exist: `ps -o pid,stat,command -p 89625,89629,89630,89631,89632`.
  2. If they do: `kill -CONT 89629 89630 89631 89632 89625`, then `nohup caffeinate -i -w 89625 >/dev/null 2>&1 &`. The old caffeinate was stopped so the Mac can sleep.
  3. If they are gone (a reboot, for example): the four partial runs are lost. Run `nohup caffeinate -i $PY engine/tools/exp018.py run --set main --jobs 4 >/dev/null 2>&1 &`, which starts all 12 again.
  4. Restart the loop timer. About 2.5 h of GPU time is left.
- The steps_per_sec of these four runs may include the pause. Do not use it as a speed measurement.

## Next (after resuming)
With PY=oracle/.venv/bin/python, unsandboxed:
1. When main is done: `$PY engine/tools/exp018.py analyze --jobs 4`, then `$PY engine/tools/exp019.py exp018`. **Take the row and the seed-2 list from the second command**; it applies the patch rule that was changed before any analysis.
2. Run seed 2 only for what fires. Decide the row, get an Ember result review, update STRATEGY, status, LOG and this file.
3. **exp-019 (free partners)** is preregistered with amendment A1, and its tool is built (e633f31, selftest 81/81). Six drawn chemistries: 1115, 1103, 1041, 1102, 1095, 1094. No law change. Exports are built; the smoke has not been run.
   - `$PY engine/tools/exp019.py smoke`, then `run --set main --jobs 4` (12 runs, about 3 h), then `analyze --jobs 4`.
   - It does not depend on exp-018's row.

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
