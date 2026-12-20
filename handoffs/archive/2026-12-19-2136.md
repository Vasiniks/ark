# Current state — 2026-12-19 21:36 EST

## Where we are
- **Spec v0.2.3**, unchanged. ADRs 0001–0020.
- **Process (ADR-0020, docs/STRATEGY.md).** Every major decision gets an Ember review in docs/reviews/. Experiments state the decision they inform, an outcome→action table, a budget and a pilot. Reanalyse saved runs before rerunning, and keep both the CPU and the GPU busy.
- **Diagnosis.** The hot-vent drive is the likely bottleneck, not compartments.
- **Compartments.**
  - Amphiphile vesicles: 2D micelles only (exp-007 to 007c).
  - Bending law: rejected (ADR-0017).
  - Prior bond scale: rejected (ADR-0019, exp-009, best arm 3/48).
  - Covalent-ring route: parked.
- **exp-010a** (snapshot reanalysis): sham gate failed, so it was not interpreted. Fell back to 010b.
- **exp-010b** (GPU, direct reach): preregistered and reviewed, commit 6d413f6. The **pilot is running** (`runs/exp-010b-c{1111,1075}-{D,E,M}`, log `runs/exp-010b-pilot.log`).
- **Dashboard:** redesigned, served at http://127.0.0.1:8420 (`python3 tools/dashboard/server.py --port 8420`, run outside the sandbox).
- **Owner:** on 2026-12-19 at 21:35, gave autonomy for the next few days with no check-ins expected.

## Next
1. Pilot → `python3 engine/tools/exp010b.py analyze --pilot` and apply the window-stopping rule (README). Then `run --set main` and `run --set long` (concurrent, about 1.5 GPU-h), then `analyze`. Apply the 6-row table exactly; the extension runs only on row 6.
2. Ember review of the 010b interpretation, then act on the row:
   - **011a:** vent geometry, equal area, no spec change.
   - **012:** energy-carrier law. ADR-0005 path, Track A first.
   - **§3.5 prior review.**
3. Keep the CPU busy while the GPU runs. Candidates:
   - the §3.5 prior review (why 90% clusters), using exp-003 data;
   - verifying the UNVERIFIED citations.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times.
- The full oracle suite takes about 3.7 min. Split it, or run it in the background.
- macOS photo analysis can steal the GPU. Use caffeinate.
- Single-cluster detailed-balance test: TVD 0.019 against a 0.02 tolerance at seed 1 (correlated samples, not a bug).
