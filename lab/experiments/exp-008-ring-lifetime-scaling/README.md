# exp-008: Does covalent ring lifetime follow τ_ring ≈ e^{|B|+G₀}/(k·n)?

- Preregistered: 2026-12-19 15:54 EST, before any run · Spec v0.2.3 (no law change) · Oracle · Track A (labelled, hand-designed single-type rings) · tests the kinetic estimate in ADR-0018

## Setup
- **Pre-built closed rings** of one type with valence 2, ε = 0, catalysis off, uniform T = 1. Rings are regular polygons of bond length r₀.
- **Grid:** ring size n ∈ {12, 24} × bond energy B ∈ {−4, −6, −8} × G₀ ∈ {4, 6}: 12 conditions.
- **Per condition:** 40 rings placed far apart in one box (to measure first-break times), N = 40n, density 0.1, so rings rarely meet. G0s = G₀ + 4 to suppress swaps.
- **Run length:** at most 400 τ or until every ring has broken. Breaks are checked every 0.1 τ: the bond table is read every 100 steps and the first break of any of a ring's original bonds is recorded.

## Measurement
For each condition, the mean first-break time of the 40 rings, with censoring at the run end (exponential MLE).

## Prediction (fixed now)
log τ_break = (|B| + G₀) − log(k n) + c.
- **Pass:** a log-linear fit of log τ_break on (|B| + G₀) has slope 1.0 ± 0.2, and doubling n halves τ_break within a factor 1.5, across the uncensored conditions.
- k is measured, not assumed: the Break attempt rate per bond from the event counters.

## Consequence (fixed now)
- **Pass:** the scaling is a usable design rule. The next ADR proposes prior constants (B₁ and/or G₀) such that a meaningful fraction of drawn chemistries can hold rings of n ≈ 20 for ≥ 100 τ, weighing turnover. It is then tested as a Track B sweep.
- **Fail:** ring breakage is not simple first-order kinetics (e.g. strain or collective effects). Investigate before any prior change.

## Deviations
(none yet)
