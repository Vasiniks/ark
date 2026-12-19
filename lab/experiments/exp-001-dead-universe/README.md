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

## Deviations
(none yet)
