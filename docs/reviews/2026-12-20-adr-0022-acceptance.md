# Review: ADR-0022 acceptance after exp-012b (2026-12-20)

- Reviewer: Ember (independent). Routed here by exp-012b Deviation D1, which says there is no automatic acceptance.
- Evidence given:
  - the exp-012b README, result.json, result_components.json, pilot diagnostics and media;
  - ADR-0021 and ADR-0022;
  - the prior reviews;
  - exp-010b and exp-012a;
  - STRATEGY;
  - exp012b.py.
- **Verdict: accept with limits.**

## Findings
**(a) D1 is a legitimate use of the preregistered 3a path.**
- Commit 38af0c7, which defines the split, precedes caa6d96, which computes it.
- The split is a natural decomposition of the preregistered observable and is exact.
- The two-channel misspecification is supported by the data:
  - S_x/S = 0.22;
  - the bond channel relaxes within about 2σ;
  - √(D_X·τ_eff) = 8.1σ, against a total-fit ℓ of 0.65σ.

**(b) The carrier reach is supported by two independent estimators.**
- ℓ_x = 7.10σ [6.42, 7.84] (K0 flux fit).
- λ_excess = 7.42σ [6.58, 8.16] (exponential fit to the excess excited fraction).
- The H_x lag-1 autocorrelation of −0.40 makes the block bootstrap conservative.
- h_E = 0 confirms that the null twin is exact.
- K0 is slightly misspecified for a pure carrier, but the two estimators agree to within 0.3σ.

**(c) Reach without detectable use.**
- P_far = 0.15 [0.09, 0.22]. Most energy is still released within ℓ_S, because the bond channel carries 78% of the source.
- The X–A excess at [5, 15)σ is null: −5.3e-5 [−2.1e-4, 1.1e-4].
- The product decays in about 1 τ. This is judged a Track A design limit, not a law failure.

**(d) R-x1 to R-x4 are met.**
- R-x1: flips are immune to catalysis, and coupled moves use Λ̂ = max.
- R-x2: τ_eff = 101 τ.
- R-x3: source z = 38.
- R-x4: catalysed coupled use is active (0.0077/τ).

## Required conditions
| # | Condition | Response |
|---|---|---|
| R1 | The acceptance states "reach without detectable use", including P_far | Applied in the ADR-0022 status and Outcome |
| R2 | Spec v0.3 keeps the τ_eff split (flip against coupled) as a validation item | Applied in spec-v0.3 §6.7 validation note |
| R3 | A further Track A use test (~1 h) before the ≥ 5000 τ Track B runs, with a kinetically stable product and X–A excess as the primary statistic | **Modified, then re-reviewed (see below).** "λ_C(X,A) = 0 for Break only" is impossible: catalysis is symmetric (§6.3; the same λ lowers both directions), and the excess of a product with a ~1 τ lifetime is bounded by rate × lifetime. Under ADR-0020's rule to reanalyse before rerunning, the use question is first answered from existing data as **use flux** (D2: net coupled X–A Form rate at d ≥ ℓ_S, driven minus the null twin, from xpair). Product persistence (kinetic storage) is a separate question for exp-012c. |
| R4 | The exp-012c preregistration includes the H_x/H_b split and P_far as decision-relevant | Recorded in STRATEGY and the handoff |

## Optional advice
- Use 200 τ bootstrap blocks for Track B, since the 100 τ blocks are about one τ_eff. Adopted for exp-012c.

## Round 2 (modified R3, D2, spec header)
- (1) **The modified R3 is acceptable, and required.**
  - The original design is impossible: catalysis is symmetric (§6.3), and Λ̂ is shared.
  - The product lifetime is about 1 τ by construction, so standing excess is bounded below the CI width.
  - Reanalysing first has the higher value of information.
- (2) **D2 is a valid measure of use.** It is zero at equilibrium by detailed balance, it is exactly the R-x4 definition, and it measures the use *rate*, not storage.
- (3) **The spec header and the ADR Outcome are correct.**
  - Minor: §8.3 should state the identity on U_total. Fixed.
