# exp-012a: Can kinetic stability alone carry the drive beyond the vents? (no new law)

- Preregistered: 2026-12-19 (committed before running) · Spec: v0.2.3 laws, with §9 constants overridden per arm · Track B (the 12 random chemistries of exp-010b)
- Ember review: docs/reviews/2026-12-19-exp-012a.md (ADR-0020), **agree with changes**. R1 (Stage 2 timing), R2 (labelling, in ADR-0021), R3 (tie-break) and R4 (exp-009 numbers, in ADR-0021) were applied before any run.
- Runner and analysis: `engine/tools/exp012a.py`. It reuses exp-010b's histogram, observable, fit and statistics unchanged; differences are listed under Measurements.

## Question
exp-010b measured reach ℓ = 0.81σ at G₀ = 4. If uncatalysed chemistry is made kinetically slow, so that bonds hold energy for longer, does the reach exceed ℓ_S = 4.7σ? Two variants: with catalysis kept as fast as now, and without.

## Decision informed
ADR-0021, option (a) "no new law, kinetic stability" versus option (b) "excited-state law".
- If an arm qualifies, its constants become spec v0.2.4 (after an Ember review), and no law is added.
- Otherwise ADR-0005 counts a new carrier law as shown to be needed.

## Outcome → action
"Qualifies" means all of the following for that arm:
- G1 passes;
- the source is detected (z ≥ 3) in ≥ 9 of 12 chemistries;
- the median source S is ≥ 2.5 kT/τ (¼ of exp-010b's 9.9; a long carrier that carries almost nothing does not count);
- ℓ_lo ≥ ℓ_S = 4.7σ.

| # | Outcome | Action |
|---|---|---|
| 1 | G1 fails in an arm | Fix the pipeline once and re-analyse (Deviations). If it can't be fixed, that arm does not qualify. |
| 2 | **A8 qualifies** | Run A6 on the 12 chemistries. Adopt **A6** if it qualifies, else **A8**. ADR-0021(a) → spec v0.2.4 after an Ember review. Then run Stage 2 under the adopted constants. |
| 3 | A8 does not, **B8 qualifies** | Adopt **B8** (barrier only; catalysed floor 4). ADR-0021(a), variant B → spec v0.2.4 after an Ember review. Then run Stage 2. |
| 4 | No arm qualifies and no arm is ambiguous | ADR-0021 option (a) is rejected, and option (b), the excited-state law, is shown to be needed. Write its ADR with the ℓ ratios of A8 and B8 against base as design input, then a Track A existence proof. |
| 5 | The best non-qualifying arm is ambiguous (eligible, ℓ_lo < ℓ_S ≤ ℓ_hi) | Run the extension: exp-010b's 12 extension chemistries for that arm. Apply the same rule to all 24. Still ambiguous → row 4. |

"Best arm" is the one with the larger median ℓ among eligible arms (G1 and both source conditions met). **Tie-break:** if the two medians differ by < 0.1σ, the best arm is the one with the larger ℓ_hi; if that also ties within 0.1σ, it is A8, which keeps the catalysed floor. Rows 2 and 3 come before row 5.

**Stage 2** (rows 2 and 3 only): the exp-010b long-run modifier.
- Chemistries 1109 and 1015, D and E. They start from the exp-003 700 τ final states, not from any exp-012a burn-in state. Philox counters continue at step 700,000, run seed 1.
- 4300 τ continuation under the adopted constants, to **5000 τ total**, with the same observation as exp-010b's long runs.
- Windows: early (900, 1900] τ, which skips a 200 τ burn-in under the new constants; late (4000, 5000] τ.
- Purpose: the first organisation check at long times. Its result is descriptive here and feeds the v0.2.4 Track B preregistration.
- A "growing organisation" flag needs **both** |z| > 3, with SEs from 10 blocks of 100 τ, **and** a practical effect size: |Δ_late − Δ_early| ≥ 0.25 for mean molecule size, ≥ 1 for distinct molecules, or ≥ 2 atoms for largest molecule. This follows exp-010b D2 and the TEMPLATE.

## Hypothesis (predictions, mine, recorded to be checked)
- If decay were purely barrier-limited, ℓ ∝ e^{ΔG₀/2}: A8 and B8 would give ≈ 0.8·e² ≈ 6σ.
- exp-009 says otherwise. G₀ 4 → 7 at κ₀ 3 cut turnover only 4.5×, because catalysis sums over neighbours in dense clusters and saturates (Λ ≥ G₀ clamps the barrier at 0).
- **Predictions:**
  - B8: ℓ ≈ 1.5–3σ (turnover down about 6–10×, ℓ up about √8).
  - A8: shorter than B8, about 1–2σ, because κ₀ = 7 keeps catalysed decay fast wherever catalysts are dense.
  - A6: not run (row 2 not reached).
  - **Row 4 is the most likely outcome. Row 3 is possible.**
- Source: a higher barrier slows equilibration inside the vent too. At T_v = 3 the uncatalysed relaxation rate drops by e^{−4/3} ≈ 0.26, which is still ≈ 1/τ against a vent residence time of ≈ 60 τ. So S should stay within 2× of base.

## Setup
**Arms** (§9 overrides; everything else is exp-010b's physics):

| Arm | G₀ | G₀ₛ | κ₀ | Catalysed floor G₀ − κ₀ (one ideal catalyst) | Run |
|---|---|---|---|---|---|
| base | 4 | 3 | 3 | 1 | not rerun: exp-010b main, ℓ = 0.81σ |
| **A8** | 8 | 7 | 7 | 1 | yes |
| **B8** | 8 | 7 | 3 | 5 | yes |
| A6 | 6 | 5 | 5 | 1 | row 2 only |

- κ₀ enters through the export's catalysis table λ_c(a, b) = κ₀·max(0, cos(ψ_c − φ_a − φ_b))⁸ (§3.4). The table is rescaled by κ₀/3 exactly, and G₀ and G₀ₛ are written into the export's physics.
- The engine already reads G0 and G0s from the export (sim.rs:478). config.json records all three values.
- **Chemistries:** the exp-010b main set and its weights:
  - gas: 1111, 1103;
  - T1: 1024, 1042, 1071;
  - T2: 1044, 1007, 1050;
  - T3: 1088, 1062, 1005, 1075.

  The extension uses exp-010b's extension list (row 5 only).
- **Starting states:** the exp-003 700 τ final states, read only. Philox counters continue at step 700,000, run seed 1.
  - **D:** from `runs/exp-003-c<s>-D/final_state`, T_v = 3. **Burn-in of 200 τ**, then a 300 τ window (12 × 25 τ blocks).
    - The burn-in lets the carrier profile reach the new steady state. That takes a few τ_relax = ℓ²/D: about 22 τ at ℓ = ℓ_S, and about 90 τ at ℓ = ℓ_L.
    - A descriptive check compares ℓ̂ between the first and second halves of the window.
  - **E:** from `runs/exp-003-c<s>-E/final_state`, T_v = 1, for 300 τ with no burn-in.
    - Barriers do not change the equilibrium distribution (§6.4), so the E state is already stationary under any arm. The E twin stays an exact null.
- No M (reactions-off) runs: they were descriptive only in exp-010b, and their density baseline does not depend on G₀.
- Observation: exp-010b's flags, `--rxn-hist-width 0.4 --rxn-hist-bins 141 --hist-every 25000 --profile-every 1000 --n-obs 1000`.
- Run ids: `runs/exp-012a-<arm>-c<s>-{D,E}`, `runs/exp-012a-<arm>-long-c<s>-{D,E}`.

## Compute budget
At exp-010b throughput: about 5000 steps/s in aggregate with 3–4 concurrent jobs. Higher barriers only change acceptance, not the step cost.

| Part | Steps | GPU wall |
|---|---|---|
| Pilot: 2 chemistries × 2 arms × (500 + 300) τ | 3.2 M | ≈ 11 min |
| Main: the other 10 × 2 arms × 800 τ | 16 M | ≈ 53 min |
| A6 (row 2 only) | 9.6 M | ≈ 32 min |
| Extension, one arm (row 5 only) | 9.6 M | ≈ 32 min |
| Stage 2 (rows 2 and 3): 2 × (D, E) × 4300 τ | 17.2 M | ≈ 60 min |

- Expected path (row 4): ≈ 1.1 h. Worst case: ≈ 3.1 h, under 4 h.
- Analysis on the CPU: seconds.
- Disk: about 150 MB in `runs/`, which is git-ignored.

## Pilot and stopping rule
**Preconditions** (before the pilot):
- Override check: an A8 D export run for 1 τ must record G0 = 8, G0s = 7 and κ₀ = 7 in config.json.
- Its λ table must equal 7/3 × base to float64 rounding.
- A run at explicit G0 = 4, G0s = 3, κ₀ = 3 must reproduce the plain-export hash over 20,000 steps.

**Pilot:** chemistries 1111 and 1075 under A8 and B8, D and E.
- `analyze --pilot` writes `pilot-diagnostics.json`, containing only the per-arm sources S, their z, and the E baseline. There is no ℓ and no G1.

**Stopping rule** (as in exp-010b):
- In an arm, if either pilot source has z < 5, that arm's window becomes 600 τ; if z < 2.5, 1200 τ. Recorded in Deviations first.
- If a pilot source is **negative** (z < −3), the burn-in becomes 400 τ for that arm. A negative source at the vent means the state has not yet relaxed.

## Measurements
Identical to exp-010b (its README, sections Measurements and Pass/fail, all constants), with three differences:
1. **Window.** D's window starts after the burn-in. The cumulative histogram is differenced against the snapshot at the burn-in's end. The stored-bond boundary term uses the radial profile at the window's start.
2. **Per arm.** Every quantity is computed separately for each arm: the 12 per-chemistry ℓ_c (0 if the source is undetected), the weighted median, the bootstrap CI (10,000 replicates, seed 10103 + arm index), G1, and source detection.
3. **Comparison against base** (descriptive): ℓ ratios A8/base and B8/base per chemistry, with base from exp-010b's result.json, and the median of those ratios.

**Descriptive** (not decision inputs):
- gross turnover D/E by r;
- turnover split into Form, Break and Swap;
- the mean catalytic lowering Λ at accepted events by region, from the per-type-pair histogram and λ table where possible, otherwise omitted;
- the stationarity check (first-half vs second-half ℓ̂);
- the pooled-profile fit.

**Outputs:** `result.json`, `media/ell_by_arm.png`, `media/release_profiles.png`, `pilot-diagnostics.json`.

## Pass / fail thresholds (numeric, fixed now)
- ℓ_S = 4.7σ, ℓ_L = 9.4σ: unchanged from exp-010b and computed by its `thresholds`.
- Source detected: z ≥ 3. Eligible: detected in ≥ 9/12, and median S ≥ 2.5 kT/τ.
- G1: 99% two-sided, both statistics.
- Median CI: 95% percentile, chemistry bootstrap.
- Stage 2 flag: |z| > 3 and the effect-size floors given under Outcome → action.

## Looked at before preregistration (disclosure)
- exp-009's turnover table: G₀ 7 cut turnover by 4.5× at κ₀ 3. It motivated the B8 arm and the predictions.
- exp-010b's full result.
- No run with overridden constants has been made in a vented world.

## Implementation notes (fixed before running; from building `exp012a.py`)
1. **Median S threshold.** The threshold stays at 2.5 kT/τ, applied to the stratum-weighted median S. The "9.9" quoted above is exp-010b's weighted mean; its weighted median is 11.5. Both are reported.
2. **Boundary term.** exp-010b had no explicit boundary correction; all data come from the window's blocks. The stored-bond term at the window's start and end is reported as descriptive only.
3. **Bootstrap seeds.** A8 uses 10104, B8 10105, A6 10106.
4. **Extension eligibility.** With 24 chemistries, "9 of 12" becomes 18 of 24.
5. **Row gap.** If the best arm neither qualifies nor is ambiguous, the row is 4, whatever the other arm shows.
6. **E window.** E's window always equals D's window, because the blocks are resampled together. The stopping rule lengthens both.
7. **Mean Λ at events.** Omitted (the "where possible" clause): the histogram does not record which catalysts were present.
8. **Qualifying on the extension.** An arm that qualifies only on the 24-chemistry extension goes to row 2 (A8) or row 3 (B8), as if it had qualified on the main set.
9. **Precheck passed** (`runs/exp-012a-precheck/precheck.json`).
   - The A8 config records G0/G0s/κ₀ = 8/7/7, and B8 records 8/7/3.
   - λ equals κ₀/3 × base exactly, and matches the oracle's table at κ₀ = 7 to within 2.2e-16.
   - An explicit base export is hash-identical to the plain export over 20,000 steps (pos 86794b9c…, bonds 95e9dbbb…).
   - Accepted events in 1 τ for c1111: base 8292, A8 6020, B8 919.
   - The selftest passes 64/64, and the exp-010b analysis reproduces exactly after the shared-code refactor.

## Deviations (added after running; never edit the sections above)

- **D1. The pilot stopping rule fires for B8** (2026-12-19 23:46, `pilot-diagnostics.json`).
  - A8 pilot sources: S = 1.44 (z 5.5) and 5.74 (z 12.2). Both z ≥ 5, so A8 keeps the 300 τ window.
  - B8 pilot sources: S = 1.03 (z 4.97) and 1.84 (z 4.15). Both z < 5 and neither < 2.5, so **B8's window becomes 600 τ**, for D and E (implementation note 6). The burn-in stays 200 τ: no source is negative.
  - The B8 pilot runs are rerun at the new window.
  - Extra compute is about 7 M steps (≈ 25 min). The worst case stays under 4 h.
  - Not interpreted: pilot sources only. Both arms' pilot sources sit below exp-010b's base values for the same chemistries (S = 4.82 for 1111 and 6.0 for 1075). This bears on the median-S eligibility rule, which is decided on all 12 chemistries.

## Result

Analysed 2026-12-20 01:18, `python3 engine/tools/exp012a.py analyze`, giving `result.json`. Ember review: docs/reviews/2026-12-20-exp-012a-result.md, **agree**, with no changes.

Runs: pilot 8/8, main 24/24 (A8) and 24/24 (B8), no failures. A8 ran a 300 τ window and B8 a 600 τ window (D1), each after a 200 τ burn-in.

| Arm | G₀/G₀ₛ/κ₀ | G1 | Sources detected | Median S (kT/τ) | Median ℓ (95% CI) | ℓ ratio vs base (median per chemistry) | S ratio vs base |
|---|---|---|---|---|---|---|---|
| base (exp-010b) | 4/3/3 | pass | 12/12 | 11.5 | 0.81σ [0.72, 0.95] | 1 | 1 |
| **A8** | 8/7/7 | pass | 12/12 | 6.1 | **0.72σ [0.50, 1.79]** | **0.97** | 0.71 |
| **B8** | 8/7/3 | pass | 12/12 | 3.9 | **2.23σ [1.59, 3.60]** | **3.2** | 0.44 |

- **Decision (as fixed): row 4.** Both arms are eligible, and neither qualifies nor is ambiguous: ℓ_hi < ℓ_S = 4.7σ in both.
  - ADR-0021 option (a), kinetic stability without a new law, is **rejected**.
  - Option (b), an excited-state carrier law, is shown to be needed (ADR-0005).
- **Predictions.** All held:
  - B8: predicted 1.5–3σ, measured 2.23σ.
  - A8: predicted shorter than B8, measured 0.72σ.
  - Row 4: predicted as most likely, and it was the outcome.
- **Most-reaching chemistries in B8:** 1050 at 6.2σ and 1042 at 5.3σ. Both are cluster chemistries. No chemistry reaches ℓ_L.
- **Interpretation** (reviewed):
  - **Catalysis, not the bare barrier, limits how long stored energy survives.**
    - Raising barriers and catalysis together (A8) leaves the reach unchanged, at 0.97× base.
    - Raising barriers alone (B8) gives 3.2× base. That is not the e² ≈ 7.4× a purely barrier-limited decay would give: the carrier lifetime rose about 10× instead of about 55×. The catalytic sum Λ (§6.3) still clamps barriers in dense regions.
    - The longer reach also costs source strength (0.44×), because the vents equilibrate more slowly.
  - **Design constraint for the excited-state law:** its decay must not be lowered by catalysis.
- Stage 2 was not run, because it applies only to rows 2 and 3. The exp-010b long-run modifier carries over to the ADR-0021(b) Track B checks.

