# Current state — 2026-12-21 01:30 EST

## Where we are
- **Spec v0.4** = v0.3 plus ADR-0023 kinetic locks (arm A). ADRs 0001–0024.
- **exp-013 (Track B on v0.4): DONE, row 5, storage does not carry over** (Ember: accept row 5 with changes, R1–R5 applied; docs/reviews/2026-12-21-exp-013-result.md).
  - Locks persist bond by bond (far S(100) 0.33–0.78, against 0 at G₁ = 0), but 0/6 chemistries store. The largest excess is about 4 bonds, against a 10-bond floor.
  - **Diagnosis: supply-limited.**
    - Only 1–4% of far atoms are energised, so coupled Forms are rare.
    - Detailed balance cuts plain Forms 10²–10⁴×, so the far stock freezes rather than grows.
- **ADR-0024 light: PROPOSED** (docs/adr/0024-light.md; Ember: agree with changes, R1–R8 applied).
  - One rule: the §6.7 Flip move is accepted and booked at a uniform T_L = T_v = 3 instead of the local T(x).
  - Motion and chemistry stay cold, so there is a drive everywhere.
  - With light off it is v0.4 bit for bit.
- **Owner principles (2026-12-20):** report in plain goal terms, with no experiment numbers or statistics; keep laws simple and natural, not engineered (STRATEGY).
- **Process:** ADR-0020. Ember reviews every major decision; preregister before running.
- **Dashboard:** http://127.0.0.1:8420.

## Next
1. **ADR-0024 implementation** (Opus agent, in progress; not committed).
   - Oracle and engine `law_light` / `T_L`, Q_light ledger line, run label v0.5-draft.
   - Tests: nesting, equilibrium at T_L = 1, dilute-gas stationary fraction, ledger loop, Σ_env, GPU nesting and agreement, overflow.
   - Review the diff, rerun the tests, then commit.
2. **exp-014 prereg draft:** lab/experiments/exp-014-light-trackB/README.md (uncommitted draft).
   - Light × lock on exp-013's six chemistries. The light-off arms reuse exp-013's D9/D0 runs, so only 12 new runs are needed.
   - Next: build engine/tools/exp014.py by adapting exp013.py (Opus), get an Ember prereg review, commit, smoke, pilot (1003 and 1007), then the main set.
3. After exp-014: row 2/3 → accept ADR-0024 and write spec v0.5; row 5 → a design question.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times.
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks; restore with git checkout if it changes. The oracle suite has 250 tests.
- The full oracle suite takes about 3.7 min. Split it into parallel chunks.
- macOS photo analysis can steal the GPU. Use caffeinate.
- `ps` is blocked in the sandbox. Check detached runs through their stdout logs.
- exp012e analyze takes about 50 s, run as `oracle/.venv/bin/python engine/tools/exp012e.py analyze [--out DIR]`. It accepts partial sets.
