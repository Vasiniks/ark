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
### D1 (2026-12-19, before the full runs): choices the plan left open
- **Code.** A new initial-state kind `init = {"kind": "rings", "n_ring": 40, "ring_size": n, "bond_length": 1}` (`world.initial_rings`): regular n-gons with side r₀ = 1 (circumradius 1/(2 sin(π/n))), centred on a 7 × 6 grid of sites (ring r at column r mod 7, row r div 7), each rotated by a Philox (run seed, INIT) angle. N = 40n, L = √(N/0.1) (L = 69.3 for n = 12, 98.0 for n = 24). The closest atoms of two rings start > 5σ apart. Test: `test_amphi.py::test_prebuilt_rings_init`. No law or spec change; the v0.2.3 hash test is unchanged. Script: `oracle/scripts/exp008.py`.
- **Chemistry.** Designed (Track A, labelled): one type, valence 2, ε = 0, B = B_cond (explicit table), λ = 0, bending law off (the default), no vents (T = 1 everywhere). Overrides: G0 = G₀ and G0s = G₀ + 4. All other constants are at spec v0.2.3 defaults (k_s = 40, r_react = 1.5, p_att = 0.1, Δt = 0.001, LM).
- **Seeds.** One run per condition, with run seed = condition index 1…12 (n = 12 first, then B = −4, −6, −8, then G₀ = 4, 6). I use distinct seeds because, with one shared seed, two conditions with the same |B| + G₀ would give the *same* first-break times: the acceptance threshold e^{−(|B|+G₀)} and the random streams would be identical. They would not be independent replicates.
- **Run length.** Every run goes the full 400 τ (400,000 steps); there is no early stop. Runs are cheap (about 4 min each), and first-break times are not affected by what happens after all rings have broken.
- **First-break detection.** This is the preregistered measurement. A read-only observer reads the bond table every 100 steps. Ring r's first-break time is the first check at which any of its n original bonds (k, k+1 mod n) is missing, so the time is rounded up to the next 0.1 τ. A ring whose original bonds are all present at 400 τ is censored at 400 τ.
- **Secondary measurement.** A second read-only observer runs the same test at every step, giving exact step resolution. It counts rings whose first break healed (the bond re-formed) before the next 100-step check. This is reported as a diagnostic only. The verdict uses the preregistered 100-step times.
- **Estimator.** τ̂ = (Σ_i t_i, including censored times) / (number of first breaks). The 95% CI uses the χ²(2m) interval, via the Wilson–Hilferty approximation.
- **k (Break attempt rate per bond).** The event counters do not record per-bond attempts. k is therefore measured as two read-only factors:
  - The pair-move proposal rate per atom per step, from the cumulative counter `totals[T_PAIR_PROP] / (N · steps)` (expected p_att/2 = 0.05).
  - At every 100-step check, over every original bond of every still-intact ring, the mean of [r_ij < r_react]·(1/|N_i| + 1/|N_j|). Here |N_i| is the number of atoms within r_react, which is exactly the list the Break partner is drawn from.
  - k = (pair-move proposal rate per atom per step)/Δt × that mean, in proposals per bond per τ. If the ring holds |N| = 2, then k = 0.05/0.001 × 1 = 50 /τ.
- **"Uncensored conditions" (the pass rule).** These are the conditions with at least 10 observed first breaks out of 40, so log τ̂ has a standard error ≤ 0.32. Sensitivity fits are also reported: all conditions with ≥ 1 break; conditions with 40/40 broken; n = 12 only; n = 24 only; G₀ = 4 only; G₀ = 6 only.
- **Slope test (primary).** A weighted least-squares fit of log(τ̂·k·n) on (|B| + G₀), with weights = the number of first breaks (Var log τ̂ ≈ 1/m), over the included conditions. Pass if the slope is in [0.8, 1.2]. As secondary fits I also report: log τ̂ = c + a(|B| + G₀) + b·log n without k; and the slope-1 fit, which gives c.
- **n test.** For each (B, G₀) pair with both n = 12 and n = 24 included, the ratio τ̂(12)/τ̂(24) of the raw τ̂ values. Pass if the geometric mean of these ratios is in [2/1.5, 2·1.5] = [1.33, 3.0]. Each pair's ratio is reported as well.
- **Verdict.** Pass = slope test passes and n test passes.
- **Plot.** `media/tau_break_vs_barrier.png`. Left panel: τ̂ against |B| + G₀ for every condition, with 95% CIs, with the slope-1 prediction (fitted c) for each n. Right panel: τ̂·k·n against |B| + G₀, with the slope-1 prediction lines for fitted c and for c = 0, and the free WLS line.
- **Disclosure.** Before writing this section I ran a 20 τ smoke test of all 12 conditions (prefix exp-008-quick; deleted). In it, log(τ·k·n) rose with |B| + G₀ at slope ≈ 0.96 over 7 conditions, k ≈ 38–45 /τ, and the n = 12 / n = 24 ratios were 1.7–3.7. The full runs are 20× longer. All choices above were fixed after seeing the smoke test, apart from the pass rules, which are the preregistered ones.

## Result (2026-12-19)
Runs: `exp-008-n{12,24}-B{4,6,8}-G{4,6}`, 400 τ each, run seeds 1–12. The invariants held: 4812 ledger, atom and bond checks, 0 violations. The oracle suite passes (183 tests, including the new ring-init test). Data are in `result.json`; the plot is `media/tau_break_vs_barrier.png`.

| n | B | G₀ | \|B\|+G₀ | first breaks / 40 | τ̂_break (τ) [95% CI] | k (/bond/τ) | post-hoc prediction (τ) |
|---|---|---|---|---|---|---|---|
| 12 | −4 | 4 | 8 | 40 | 4.07 [3.1, 5.7] | 39.1 | 3.6 |
| 12 | −4 | 6 | 10 | 40 | 23.3 [17.5, 32.6] | 37.7 | 26.2 |
| 12 | −6 | 4 | 10 | 40 | 25.2 [18.9, 35.3] | 37.8 | 24.9 |
| 12 | −6 | 6 | 12 | 38 | 152 [113, 214] | 37.4 | 184 |
| 12 | −8 | 4 | 12 | 29 | 317 [227, 473] | 37.5 | 184 |
| 12 | −8 | 6 | 14 | 13 | 972 [603, 1828] | 37.5 | 1360 |
| 24 | −4 | 4 | 8 | 40 | 1.11 [0.8, 1.6] | 44.8 | 1.8 |
| 24 | −4 | 6 | 10 | 40 | 11.0 [8.2, 15.3] | 39.8 | 13.3 |
| 24 | −6 | 4 | 10 | 40 | 13.6 [10.2, 19.0] | 39.7 | 12.9 |
| 24 | −6 | 6 | 12 | 39 | 74.9 [56, 105] | 38.6 | 95 |
| 24 | −8 | 4 | 12 | 39 | 112 [84, 157] | 38.6 | 95 |
| 24 | −8 | 6 | 14 | 17 | 717 [469, 1232] | 38.3 | 703 |

- **Slope test: pass.** All 12 conditions have ≥ 10 first breaks, so all 12 enter the fit. Fitting log(τ̂·k·n) on |B| + G₀ gives a slope of **1.003 ± 0.041** (c = −0.69 ± 0.44). Sensitivity fits:
  - 40/40-broken conditions only: 1.01 ± 0.08
  - n = 12: 0.96 ± 0.07; n = 24: 1.05 ± 0.04
  - G₀ = 4: 1.09 ± 0.05; G₀ = 6: 0.98 ± 0.03
  - Free fit without k: log τ̂ = c + a(|B|+G₀) + b log n, with a = 1.02 ± 0.04 and b = −1.19 ± 0.22.
- **n test: pass.** τ̂(12)/τ̂(24) per (B, G₀) is 3.67, 2.12, 1.86, 2.02, 2.84 and 1.36 (in the order B4G4, B4G6, B6G4, B6G6, B8G4, B8G6). The geometric mean is **2.20**, inside [1.33, 3.0]. One pair, B4G4 at 3.67, falls outside the band on its own. Its n = 24 value is the fastest condition (τ ≈ 1 τ) and lies below every model line.
- **Verdict: PASS.** Ring first-break kinetics are simple first-order: the barrier counts one-for-one in kT, and the rate scales with the number of bonds. In the six conditions I inspected, the sorted first-break times look exponential, with no lag and no clustering.
- **k.** The pair proposal rate is exactly 0.050 per atom per step. The neighbour factor ⟨[r<r_react](1/|N_i|+1/|N_j|)⟩ is 0.75–0.80, because a floppy ring often brings a third atom within r_react, so |N| ≈ 2.6. That gives **k ≈ 37–40 per bond per τ**. n24-B4G4 reads 44.8 because its average is dominated by the first checks, which include the regular t = 0 polygon. The k ratio between n = 24 and n = 12 is 1.02–1.15, so the n effect is the bond count, not a change in k.
- **The constant c ≈ −0.69 (rings break ~2× faster than e^{|B|+G₀}/(k n)).** This is explained post hoc and is not part of the preregistered test. Breaking a stretched bond releases its spring energy, so ΔE_break = |B| − k_s(r−r₀)²/2 + U_nb(r).
  - I sampled the bond lengths and neighbour counts of intact rings from the snapshots: 7236 bonds for n = 12 and 10248 for n = 24, with r = 1.030 ± 0.155. These do not depend on B or G₀.
  - From them, the exact acceptance gives an enhancement of 1.8–2.0 over e^{−|B|}, i.e. c = −ln 2.
  - The resulting **parameter-free** τ predictions (last column) fall inside the 95% CI in 10 of 12 conditions. The two misses are n12-B8-G4 (observed 1.7× slower than predicted) and n24-B4-G4 (1.6× faster). For 12 independent 95% intervals, two or more misses has p ≈ 0.12.
  - At equal |B| + G₀, theory says (B = −8, G₀ = 4) and (B = −6, G₀ = 6) are identical once |B| ≥ 6, because the stretch release saturates. The data agree within noise, except the n12-B8-G4 excess.
- **Detection resolution.** The secondary every-step check found 5 rings across all 480 whose first break healed before the next 100-step check (all at G₀ = 4). τ̂ from exact step times differs from the preregistered τ̂ by ≤ 5%; most of that is the 0.05 τ mean rounding at short τ.
- **Consequence (as fixed):** the scaling is a usable design rule:

  τ_ring ≈ e^{|B|+G₀} / (2·k·n), with k ≈ 38 /τ at density 0.1, T = 1.

  For a ring of n = 20 to last ≥ 100 τ, this needs e^{|B|+G₀} ≥ 100 · 2 · 38 · 20 ≈ 1.5·10⁵, so **|B| + G₀ ≳ 12 kT**. At ≥ 1000 τ it needs ≳ 14.3 kT. The next ADR proposes the prior constants (B₁ and/or G₀) from this rule, weighing turnover, and tests them as a Track B sweep.
- **Caveats.**
  - These are isolated rings: ε = 0, no catalysis, no crowding, uniform T = 1.
  - In a drawn chemistry, catalysis lowers G₀ locally and Swap opens additional routes. With crowding, |N| grows and k falls.
  - Each condition is one run of 40 rings, not independent seeds.
