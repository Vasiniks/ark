# Current state — 2026-12-20 09:51 EST

## Where we are
- **Spec v0.3** (v0.2.3 + ADR-0022 excited-state carrier, accepted with limits). ADRs 0001–0022.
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
- **exp-012c: DONE, row 5, "drive without organisation at 5000 τ."** Ember: accept row 5 with caveats (docs/reviews/2026-12-20-exp-012c-result.md).
  - The v0.3 carrier reaches ℓ_x 9.77σ [8.49, 11.01], 8–12σ in all 8 chemistries.
  - Use at distance is 1e-5 per atom per τ.
  - Organisation is 0/8 (far-zone changes < 0.6%, well powered).
- **Diagnosis** (STRATEGY "Diagnosis: storage"). Uphill products break back over ≤ G₀ = 4, which gives about 0.5–1 τ. Storage needs bond barriers of about 11–12 kT that survive catalysis.
1. **ADR-0023, kinetic locks:** proposed and reviewed. Oracle (62d9d04, 250 tests) and engine (ed27473, GPU 26/26) are ported behind `--law-kinetic-lock` / `--kinetic-lock-arm A|F`.
2. **exp-012e, the Track A storage proof, is RUNNING.** The chain main → crowd → control started at 11:38 and should end around 14:50. Logs: runs/exp-012e-{main,crowd,control}.stdout and runs/exp-012e-chain.log.
   - Then run `oracle/.venv/bin/python engine/tools/exp012e.py analyze` and apply the rows:
     - 2 → accept arm A;
     - 3 → accept arm F;
     - 5 → reject, record D.
   - Then an Ember result review, then the ADR-0023 status update, spec v0.4 if accepted, and Track B (exp-013 candidate).
3. The README has implementation notes and D1 (crowd set cut to 4 runs).
4. **Oracle tests:** run in parallel chunks with `ARK_TEST_REPORT=$TMPDIR/ark-tests/cN.json`, then merge into lab/tests.json. Currently 215 pass.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times. (A 02:45 heading was written from estimate and corrected to 02:19.)
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks; restore with git checkout if it changes.
- The full oracle suite takes about 3.7 min. Split it, or run it in the background.
- macOS photo analysis can steal the GPU. Use caffeinate.
- Single-cluster detailed-balance test: TVD 0.019 against a 0.02 tolerance at seed 1 (correlated samples, not a bug).
