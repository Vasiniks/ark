# Current state — 2026-12-20 05:05 EST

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
- **Spec v0.3 is current:** v0.2.3 plus the excited-state carrier (ADR-0022 + A1), accepted with limits.
  - exp-012b, Track A: carrier reach 7.1σ, use detected at distance, but no storage.
- **exp-012c (Track B on v0.3) is preregistered** (e0b63ea); its review is docs/reviews/2026-12-20-exp-012c.md.
  - The **pilot is running**: 1109 and 1015 × D, E, then the D0 reruns. Started 04:07; expect it done around 05:45.
  - Log: runs/exp-012c-pilot.stdout. Tool: `oracle/.venv/bin/python engine/tools/exp012c.py`.
1. When the pilot is done:
   - run `exp012c.py analyze --pilot` and check that the D0 reruns' final hashes equal exp-010b-long;
   - apply the stopping rule (G1 fails → row 1; S_x z < 2 in both → row 2, skip main);
   - commit pilot-diagnostics.json.
2. `run --set main --jobs 4` (about 3.1 h, detached with caffeinate).
3. Then `analyze`, the Ember review of the result, and the rows. Row 6 → exp-013 + condensate detector; row 5 → storage design question.
4. **Oracle tests:** run in parallel chunks with `ARK_TEST_REPORT=$TMPDIR/ark-tests/cN.json`, then merge into lab/tests.json (see LOG 2026-12-20 04:2x). Currently 215 pass.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times. (A 02:45 heading was written from estimate and corrected to 02:19.)
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks; restore with git checkout if it changes.
- The full oracle suite takes about 3.7 min. Split it, or run it in the background.
- macOS photo analysis can steal the GPU. Use caffeinate.
- Single-cluster detailed-balance test: TVD 0.019 against a 0.02 tolerance at seed 1 (correlated samples, not a bug).
