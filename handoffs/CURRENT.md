# Current state — 2026-12-19 23:12 EST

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
1. **ADR-0021, energy carrier.** Compare:
   - (a) no new law: a higher bare barrier G₀ with stronger catalysis κ₀, so that uncatalysed bonds are long-lived carriers;
   - (b) an excited-state law.

   Get an Ember review. Spec and law changes wait for the review.
2. **exp-012 preregistration.**
   - Track A existence proof: a designed chemistry where a carrier reaches ℓ ≥ 4.7σ. Measure it with the exp-010b pipeline (`engine/tools/exp010b.py` and the rxn histogram).
   - Then Track B checks at ≥ 5000 τ (long-run modifier).
3. Keep the CPU busy. The §3.5 prior review is optional, low value now.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- Commit with explicit paths.
- Use `date` for log times.
- The full oracle suite takes about 3.7 min. Split it, or run it in the background.
- macOS photo analysis can steal the GPU. Use caffeinate.
- Single-cluster detailed-balance test: TVD 0.019 against a 0.02 tolerance at seed 1 (correlated samples, not a bug).
