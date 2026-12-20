# Current state — 2026-12-20 16:20 EST

## Where we are
- **Spec v0.4** (docs/spec/spec-v0.4.md) = v0.3 plus **ADR-0023 kinetic locks, arm A**, accepted 2026-12-20. ADRs 0001–0023.
  - A drawn kinetic angle χ_t (CHEM group 5) gives ΔG_ab = 9·max(0, cos(χ_a+χ_b))⁸ on Form/Break, and the max over the two bonds on Swap.
  - The excitation channel (§6.7) is the route around a lock. G₁ = 0 nests v0.3 bit for bit.
- **exp-012e (Track A storage proof): DONE, row 2.** Ember: accept row 2 with changes, R1–R4 applied (docs/reviews/2026-12-20-exp-012e-result.md).
  - Persistence S(100): A 0.81, F 0.86.
  - Far excess over the G₁ = 0 twin: A 0.031 per X (z 11), F 0.050 (z 12). The last-500 τ values pass too.
  - Carrier delivery is shown: 49–69% of far births are coupled.
  - With the lock, the drive-made X–A excess reaches more than 40σ into the bulk; unlocked, about 2σ.
  - Limits: in catalyst crowds (20% C) arm A leaks (S 0.06). An E* < B carrier stores weakly (S 0.63, excess 6× lower); the ADR R2 wording is corrected.
- **Process (ADR-0020, docs/STRATEGY.md).** Every major decision gets an Ember review in docs/reviews/. Each experiment needs a preregistration, an outcome→action table, a budget and a pilot.
- **Dashboard:** http://127.0.0.1:8420 (`python3 tools/dashboard/server.py --port 8420`, run outside the sandbox).
- **Owner:** gave multi-day autonomy on 2026-12-20 with no check-ins expected.

## Next
1. **exp-013 pilot RUNNING** (launched 16:19, about 1.5 h; runs/exp-013-pilot.stdout). The prereg and amendments R1–R5 and A2–A4 are in lab/experiments/exp-013-storage-trackB/README.md.
   - Then run `oracle/.venv/bin/python engine/tools/exp013.py analyze --pilot` and commit pilot-diagnostics.json.
   - Stop rule: zero far coupled primary-pair Forms in D9 for both chemistries → stop and diagnose.
   - Otherwise write the R3 power note in Deviations, then launch detached: `nohup caffeinate -i oracle/.venv/bin/python engine/tools/exp013.py run --set main --jobs 4 >/dev/null 2>&1 &`. That is 16 more runs, about 3 h.
2. After the main set: `analyze`, then a seed-2 replicate for any storing chemistry (A4), then the row decision, Ember result review, and STRATEGY update.
3. Once driven organisation is found, the condensate detector and exp-011a come back.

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
