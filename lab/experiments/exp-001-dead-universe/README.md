# exp-001: Dead universe (equilibrium control)

- Preregistered: 2026-12-18, before any code exists · Spec version: v0.1 · Track: control

## Question
With no energy source (all temperatures equal), does the v0.1 universe behave as equilibrium statistical mechanics says it must?

## Hypothesis
If the oracle implements spec v0.1 correctly, there is no net flux in any reaction channel, no entropy production beyond fluctuations, exact conservation, and bond statistics that match the Boltzmann prediction.

## Setup
- Oracle (Python, CPU), float64.
- **Run set A (analytic check):** one type, valence 1 (dimers only), B chosen so that about half the atoms are bonded at equilibrium; N = 2,000, density 0.1; 3 seeds; Δt = 0.005 and 0.0025.
- **Run set B (general check):** 3 random chemistries (chemistry seeds 1, 2, 3; §3.5 prior), N = 4,000, density 0.4; 2 run seeds each.
- All T = T₀ = 1. Length: until observables are stationary (at least 2×10⁵ steps for set A, 10⁵ for set B), then measure over an equal-length window.

## Measurements and pass/fail thresholds
1. **Atom conservation**: per-type counts are identical at every check. Threshold: exact.
2. **Ledger closure** (§8.2): |U_recomputed − U_booked| ≤ 10⁻⁹·max(1, |U|) at every check.
3. **Bond state given distance** (set A): for unbonded/bonded pairs with free valence within r_react, the measured P(bonded | r), binned in r, matches 1/(1 + exp((U_b(r) − U_nb(r))/kT)) within statistical error (χ²/dof < 2) at Δt = 0.0025. The Δt = 0.005 deviation is reported.
4. **Detailed balance of fluxes**: for every move type and type pair, forward and reverse event counts in the measurement window agree within 3σ (Poisson).
5. **Entropy production**: the mean rate is consistent with zero (|mean| < 3 standard errors).
6. **Determinism**: two runs with the same seeds are bit-identical in all state after 10⁴ steps.
7. **No spurious structure**: the largest-molecule size and the number of distinct molecule hashes are stationary in the window (no trend beyond 3σ).

**Pass** = all seven. A failure means a bug in the code or the spec, not a discovery. It is fixed and the experiment rerun, with the failure recorded under Deviations.

## Amendment A1 — 2026-12-19, before any run or any code result

Reason: the adversarial review of spec v0.1 (ADR-0010) found that the v0.1 potential collapses, that random chemistries freeze, and that measurements 4 and 5 are tautological. The experiment now targets **spec v0.2**. The original text above is kept for the record; where it conflicts, this amendment governs.

**Setup**
- Set A: one type, valence 1, Track A table with ε = 0 and B = −1.04 (about half the atoms bonded at density 0.1). N = 2,000; 3 seeds; Δt ∈ {0.002, 0.001, 0.0005}; 2×10⁵ steps of equilibration, then 2×10⁵ steps of measurement.
- Set B: 3 random chemistries (chemistry seeds 1, 2, 3; §3.5 v0.2 prior); N = 4,000; density 0.4; 2 run seeds; Δt = 0.001; 2×10⁵ steps of equilibration, then 2×10⁵ steps of measurement.

**Checks (all must pass)**
1. **Atom conservation**: exact.
2. **Ledger closure** (§8.3): within tolerance at every check.
3. **P(bonded | r)** (set A), for pairs within r_react where neither atom is bonded to a third atom: fit the deviation from 1/(1 + exp(U_b(r) − U_nb(r))) against Δt and extrapolate to Δt → 0. Pass if the extrapolated χ²/dof < 2 and the logit error at each Δt is ≤ 30·Δt.
4. **Distance-binned flux balance**: per type pair and r-bin (width 0.1σ), Form vs Break counts; for Swap, each (broken pair, formed pair, r-bin) channel vs its reverse. Use one aggregate χ² over all channels with ≥ 20 events, with block-bootstrap variance (20 blocks). Pass if p > 0.001.
5. **No collapse**: the maximum number of atoms within 1σ of any atom stays ≤ 8 throughout. (Replaces the v0.1 entropy check, which is tautological at uniform T.)
6. **Determinism**: same seeds → bit-identical state after 10⁴ steps.
7. **Stationarity**: in the measurement window, U, bond count, largest molecule and distinct hashes show no linear trend beyond 3 block-bootstrap standard errors. A chemistry where some type-pair channel with bonds has < 100 Break events in the window is reported "not equilibrated" for that channel (inconclusive, not fail), and the count of such channels is reported.

## Deviations

### D1 — 2026-12-19: attempt A1 FAILED (4/7). Recorded in result-A1.json, plots in media/A1/
Spec v0.2.1 with Euler–Maruyama, 17 runs in 830 s.
- Passed: 1 conservation (0 violations in 12,217 checks); 2 ledger (max relative error 2.5e-13); 5 no collapse (max 7 atoms within 1σ); 6 determinism (identical hashes).
- **Failed 3.** The Δt → 0 extrapolation passes (χ²/dof 0.95). The finite-Δt logit error is 0.028 / 0.055 / 0.096 at Δt 0.0005 / 0.001 / 0.002, about 55·Δt, against the 30·Δt limit. This is the expected first-order invariant-measure bias of Euler–Maruyama. The threshold was a guess and was too tight.
- **Failed 4.** Set A χ² per channel is 6.2 / 2.7 / 1.4 at Δt 0.002 / 0.001 / 0.0005; the correct null is ≈ 1.18 ((20/19)·F(1,19), so the preregistered sum-χ² statistic was also mis-specified). The excess over the null scales about as Δt² and vanishes as Δt → 0. Set B at Δt 0.001 gives 1.4–1.8. Interpretation: Euler motion is not exactly reversible, so the combined chain carries small motion–reaction cycle currents. Reaction moves alone are exact (frozen-position unit test).
- **Failed 7.** Five of six set-B runs still relax in the window: U falls by 150–245 kT over 2×10⁵ steps and the largest molecule drifts by about ±10. One run had one channel with fewer than 100 Break events (inconclusive). Interpretation: slow equilibrium relaxation (coarsening), not driving. U falls, whereas integrator heating would raise it.
- **Verdict:** no evidence of a law or bookkeeping bug. The integrator bias is too large for the precision we want, and the runs were too short. Response: ADR-0012 (Leimkuhler–Matthews integrator, spec v0.2.2) and amendment A2 below.

## Amendment A2 — 2026-12-19, after A1 failed and before any v0.2.2 run
Spec v0.2.2 (Leimkuhler–Matthews motion). Same run sets as A1, except set B gets 5×10⁵ equilibration steps.
- Check 3: extrapolated χ²/dof < 2, AND logit error at Δt = 0.001 ≤ 0.02 (Euler gave 0.055; LM is predicted to be at least 3 times smaller).
- Check 4: per channel, D²/Var with 20-block variance; compare the sum against a Monte Carlo null of independent (20/19)·F(1,19) variables, 10⁵ draws. Pass if p > 0.001 for set A at Δt = 0.001 and for set B. Also report χ² per channel against Δt for set A, which must decrease toward the null.
- Check 7: reaction equilibrium is required. n_bonds and every type-pair bond count show no trend beyond 3 SE in the window. U may only trend downward (relaxation); an upward U trend is a fail. Largest-molecule and distinct-hash trends are reported, not failed.
- Checks 1, 2, 5 and 6 are unchanged.

## Amendment A2.1 — 2026-12-19 03:20, while A2 runs and before any A2 result is seen
Reason: the oracle agent measured the check-7 trend test (3 bootstrap SE, 20 blocks) at a 1.35% false-positive rate per test on independent noise. A2's check 7 runs about 130–150 tests (every type-pair bond count), so true equilibrium would fail with about 83% probability. That is a multiplicity error in the preregistration.

Change: each check-7 trend test gives a two-sided p-value from the block t-statistic (t distribution, 19 dof). The pass/fail tests (n_bonds, every type-pair bond count, upward U) are corrected with Holm–Bonferroni at family-wise α = 0.01 per run set (A, B). Reported-only trends are unchanged. Nothing else changes. The analysis is applied with `--analyze-only` to the A2 runs.

### D2 — 2026-12-19 04:15: attempt A2 (with A2.1) FAILED, 6/7. Recorded in result.json, plots in media/
Spec v0.2.2 (LM), 17 runs, about 26 minutes.
- **Pass 1:** 15,817 conservation checks, no violations.
- **Pass 2:** ledger max relative error 9.1e-15.
- **Pass 3:** extrapolated χ²/dof 0.85; logit error 0.0057 / 0.0097 / 0.0085 at Δt 0.0005 / 0.001 / 0.002 (Euler gave 0.028 / 0.055 / 0.096). No visible Δt bias remains.
- **Pass 4:**
  - Set A at Δt 0.001: χ²/channel 0.80, p 0.99.
  - Set B: χ²/channel 1.22 against a null of 1.18, p 0.04.
  - Set A at Δt 0.0005 / 0.001 / 0.002: 0.90 / 0.80 / 1.17 (Euler gave 1.4 / 2.7 / 6.2). The trial's Δt 0.0005 excess was a short-block artefact.
- **Pass 5:** at most 7 atoms within 1σ. **Pass 6:** identical hashes.
- **FAIL 7, one test.** Run B-c3-s2, type 0–0 bond count rises by about 11 (mean 272) over the window, p = 5.6e-5, Holm-adjusted 0.007.
  - In the same run, n_bonds is flat, Form/Break for 0–0 is 3240 vs 3242, and U falls by 169 kT (t = −7.7).
  - Interpretation: slow equilibrium relaxation (coarsening shifting bond composition), not driving. Not equilibrated within 700 τ.
- **Methods finding:** A2.1's bootstrap-SE t(19) trend test is miscalibrated (family-wise false-positive rate 3.5%, not 1%). OLS slope SE with t(18) is calibrated (0.95%) and gives the same verdict here. Future trend tests use OLS t(18).
- **Decision:** ADR-0013. No further amendment to exp-001. The result stands as a fail on check 7.
