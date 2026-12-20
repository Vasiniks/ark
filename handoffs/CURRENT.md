# Current state — 2026-12-20 01:20 EST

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
- **exp-012a: done, row 4** (commit pending this entry). ADR-0021 option (a) is rejected. B8 gives 2.23σ and A8 0.72σ; catalysis limits carrier lifetime.
1. **ADR-0022, the excited-state law.**
   - Draft the spec section. Requirements R-x1–R-x4 are in ADR-0021 Outcome. The key one: decay must not be catalysed.
   - Get an Ember review before any code. This is a law change, so it waits for the review regardless of time.
2. Implement it in the oracle (Opus agent). Tests: detailed balance with excitation, the dead universe at uniform T, ledger closure including E*.
3. Port it to the engine. Then exp-012b: a Track A reach proof with the exp-010b pipeline, then Track B at ≥ 5000 τ.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times.
- The full oracle suite takes about 3.7 min. Split it, or run it in the background.
- macOS photo analysis can steal the GPU. Use caffeinate.
- Single-cluster detailed-balance test: TVD 0.019 against a 0.02 tolerance at seed 1 (correlated samples, not a bug).
