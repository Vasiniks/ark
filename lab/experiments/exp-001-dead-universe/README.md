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
(none yet)
