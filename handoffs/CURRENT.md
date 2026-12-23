# Current state — 2026-12-22 09:23 EST

> **PAUSED by the owner, 2026-12-22 20:28.** The exp-021 runner (pid 99587) and its four engines are suspended with SIGSTOP; the loop is stopped. Segment 2 of the 1095 worlds is at about 84%.
> - To resume in the same session: `kill -CONT $(pgrep -f 'exp021.py run|ark-engine run .*exp-021')`, sandbox off.
> - If those processes are gone: `$PY engine/tools/exp021.py run --jobs 4`. It restarts the unfinished segment from its beginning.
> - About 5.5 h of running are left after the pause. Do not resume without the owner's word.

## Where we are
- **Spec v0.6 is current** (docs/spec/spec-v0.6.md) = v0.4 + the catalysis cap (ADR-0025, arm F) + light (ADR-0024), adopted as a pair.
  - exp-015: with both, 3 of 6 self-catalysed chemistries store (1007, 1016, 1043), all replicated; the control 1034 also stores.
  - exp-016 row 4: with the cap and no light, 0 of those 3 store. Light alone failed its own bar (exp-014, 1 of 6).
  - Engine and oracle label such runs v0.6 since f2b0a60. Older F + light runs say v0.5-draft in the engine and v0.6-draft-FL in the export; the laws are the same.
- **exp-017 row 3:** no organisation on the blind seed-2 runs (O1–O3, and the patch ratio C).
- **The stock is small:** 18–56 far stored bonds per 10⁴ atoms. In 1016 and 1043 about 80% of losses are the light-coupled Break, the reverse of the making reaction (STRATEGY "Stock budget").
- **Laws are frozen at v0.6 (owner, 2026-12-21).** We don't steer with new rules; a new law needs the owner's approval (ADR-0026).
- **Owner principles:** report in plain goal terms, with no experiment numbers or statistics; keep laws simple and natural.
- **Process:** ADR-0020. Ember reviews every major decision; preregister before running.
- **Dashboard:** http://127.0.0.1:8420, a background task of the lead session. It stops when the session restarts: `python3 tools/dashboard/server.py --port 8420`.

## Deadline
**exp-021 result by 2026-12-23 12:00 (ADR-0027).** ADR-0026 is closed: "no, within limits" (docs/reports/2026-12-22-stored-energy.md). The owner chose "longer" and gave at least 24 h of autonomy from 12-22 09:14, with no questions.

## Running
- **exp-021**, launched 09:21, detached, about 16 h. Log: runs/exp-021.stdout. `$PY engine/tools/exp021.py status`. If it stopped: run `$PY engine/tools/exp021.py run --jobs 4` again; finished segments are kept (check first that no ark-engine is still running).

## Known so far
- **exp-018 (density):** not a lever on the stock. Row 2 fires as written (O2 in 1007 at 0.2) but does not beat the swap null.
- **exp-019 (free partners):** 1115, 1103 and 1095 hold ≥ 300 on both seeds (about 1570, 400, 1076). Row 2 fires as written (O3 in 1102), a bond count.
- **Swap null** (docs/reviews/2026-12-22-swap-null.md): added after seed 1, before seed 2; the report must say so. It overshoots by about 0.25% per 100 storage bonds in 1095 (replace_check.py).
- **exp-020 (larger world): row 3.** Same stock, no patches. A repeated lead in molecule size (smaller than chance), not claimed; the seed-1 test was weak there.
- What the report must state: docs/reviews/2026-12-22-exp-018-019-result.md.

## Next
With PY=oracle/.venv/bin/python, unsandboxed:
1. `$PY engine/tools/exp021.py analyze` when all 24 segments are OK. Rows are in its README. Ember review of the result, then record.
2. Follow its row: row 2, confirm with a new seed; rows 3 and 4, breadth (screen many drawn chemistries), with its own preregistration and review.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- ProcessPoolExecutor is blocked in the sandbox. Run `analyze --jobs 4` unsandboxed.
- A session restart kills the dashboard and the loop timer, but not detached runs that are running. Runs frozen with SIGSTOP did not survive one (2026-12-21).
- Far zone = 14.3σ from a vent centre (r_e 9.6 + 4.7), not 12.7σ.
- The z in result files comes from a t with few effective samples. Do not recover an SE as effect / z.
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- Commit with explicit paths. Use `date` for log times.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks.
- macOS photo analysis can steal the GPU. Use caffeinate. `ps` is blocked in the sandbox.
