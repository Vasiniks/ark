# Current state — 2026-12-20 02:42 EST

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
- **exp-010b: DONE, row 5.** Median ℓ = 0.81σ [0.72, 0.95]; every chemistry < 1.6σ. The vents drive chemistry only where they are hot. Ember review: agree with changes (docs/reviews/2026-12-19-exp-010b-result.md). The long-run modifier triggered on a negligible effect, but stands as written: exp-012's Track B checks use runs of ≥ 5000 τ.
- **Post-hoc:** the reach is set by G₀ = 4, since an energy-holding bond relaxes in about 1 τ. exp-011a is parked: geometry can't help at ℓ ≈ 0.8σ.
- **Dashboard:** redesigned, served at http://127.0.0.1:8420 (`python3 tools/dashboard/server.py --port 8420`, run outside the sandbox).
- **Owner:** on 2026-12-19 at 21:35, gave autonomy for the next few days with no check-ins expected.

## Next
- **Status:**
  - ADR-0021(a) is rejected (exp-012a).
  - **ADR-0022 (excited-state carrier) is implemented** in the oracle (215 tests) and the engine (20 GPU tests), with amendment A1 (G_x = 10). Its status is still *proposed*: acceptance is decided by exp-012b.
- **exp-012b is preregistered** (commit 322540c). The **pilot is running** on the GPU (seed 1, D and E). Logs: `runs/exp-012b-pilot.stdout`, `runs/exp-012b-*.log`.
1. When the pilot is done:
   - run `oracle/.venv/bin/python engine/tools/exp012b.py analyze --pilot`;
   - apply the stopping rule: S z < 5 → window 1200 τ, via `--window-tau 1200`; record it in Deviations first;
   - commit pilot-diagnostics.json;
   - then `run --set main --jobs 4` (≈ 40 min, or ≈ 75 min if doubled).
2. `analyze`, then the Ember review of the result, then apply rows 1–4.
   - Row 2 → accept ADR-0022, write `docs/spec/spec-v0.3.md`, then preregister exp-012c (Track B reach + organisation, ≥ 5000 τ).
   - Row 3 → constrained path in the README (at most one more amendment, G_x ≤ 12).
3. Use `oracle/.venv/bin/python` for the exp012b tool.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times. (A 02:45 heading was written from estimate and corrected to 02:19.)
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks; restore with git checkout if it changes.
- The full oracle suite takes about 3.7 min. Split it, or run it in the background.
- macOS photo analysis can steal the GPU. Use caffeinate.
- Single-cluster detailed-balance test: TVD 0.019 against a 0.02 tolerance at seed 1 (correlated samples, not a bug).
