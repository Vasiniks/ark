# exp-018: Does density raise the stored stock, or bring organisation?

- **Preregistered:** 2026-12-21 (commit before running).
- **Spec:** v0.6. Density is changed as a world condition; no law and no other constant changes.
- **Track:** B.
- **Ember review:** docs/reviews/2026-12-21-exp-018.md, verdict pending.

## Question
The three feedback chemistries that store hold only 18–56 far stored bonds per 10⁴ atoms, and nothing else organises (exp-017). Does making the world denser or thinner raise the stock, or make the far zone organise?

## Decision informed
The standard density for the organisation work, and whether the next lever is density or composition (STRATEGY).

## Why density
- The stored bond is made when an excited atom meets a free partner. In 1016 and 1043 the reverse of that same reaction causes about 80% of the losses. So changing its speed should not change the stock, but changing how often free partners meet should.
- Density is the plainest knob: it needs no new law and does not touch the drawn chemistry.
- **It may fail.** A denser world also forms more ordinary bonds, which uses up the partner's free valence (the partner is already 48–79% saturated).

## Outcome → action
Rows are applied in order; the first that matches decides.

| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails (ledger, config, start-state protocol) | Stop and debug. |
| 2 | An organisation effect at density 0.2 or 0.8 in ≥ 1 chemistry, and it repeats on seed 2 | Study what forms there first. That density becomes the working condition. |
| 3 | No organisation, but the stock at 0.2 or 0.8 is ≥ 2× the 0.4 stock in ≥ 2 of 3 chemistries | Adopt that density for the organisation work (ADR), then test a larger world there. |
| 4 | Neither | Density is not the lever. Next: composition, by picking drawn chemistries whose storing partners are abundant and unsaturated. No law change. |

## Hypothesis
Row 4. The stock per far atom rises with density, but by less than 2×, because the partner saturates. It falls at 0.2.

## Setup
- **Chemistries:** 1007, 1016, 1043.
- **Densities:** 0.2 and 0.8 are new (L = 223.6 and 111.8 at N = 10⁴). 0.4 is reused from exp-015: F9 and F0, seeds 1 and 2.
- **Start states:** the exp-003 protocol at each new density: random start, v0.2.3, 4 vents (R = 8, T_v = 3) centred at L/4 and 3L/4, 700 τ, run seed 1. One start state per chemistry and density.
- **Arms:** F9 (G₁ = 9) and F0 (G₁ = 0), both with cap and light. 3000 τ, all else as exp-015.
- **Seed 2:** only if row 2 or row 3 would fire on seed 1, and only for the chemistries and density that fire it.

## Pilot and stopping rule
- **Pilot:** the 6 start-state runs, then a 25 τ smoke of F9 at each density for 1007.
- **Reported from the pilot:** speed, ledger closure, largest molecule, and the partner's saturation at each density.
- **Stop for a chemistry and density** if the largest molecule holds > 50% of the atoms (a gel). "Far stored bonds" and O2 then mean something else, so it is reported and not scored.

## Measurements
- **Stock S(ρ):** [F9 − F0] far stored-pair bonds per 10⁴ far atoms, 15 late blocks of 100 τ (1500–3000 τ), AR(1)-corrected SE. The far zone is d ≥ 4.7σ from the vent edge, as before.
- **Organisation:** O1, O2, O3 (exp-013 decision versions) as [F9 − F0] relative to F0 at the same density, and the patch ratio C of exp-017.
- **Budget:** births and losses of the stored pair by channel, S(100), partner saturation, density of free excited partners.

## Thresholds
- **Stock (row 3):** S(ρ)/S(0.4) ≥ 2, and the difference S(ρ) − S(0.4) has z ≥ 3.5 (independent runs, SEs added in quadrature), and at least 10 more bonds. On seed 2 the ratio must again be ≥ 2 against the seed-2 0.4 stock.
- **Organisation (row 2):** |Δ| ≥ 0.02 relative and |z| ≥ 3.8 for O1–O3; C ≥ 1.5 with CI lower bound > 1. The seed-2 repeat needs the same metric, the same sign and the same size floor; no z is required.
- The same organisation contrast is computed at 0.4 for reference. If it fires there too, it is not a density effect and does not count for row 2.

## Compute budget
- Start states: 6 × 700 τ, about 0.4 h.
- Main: 12 runs × 3000 τ. At 4 jobs that is 3 batches, about 2.5–3.5 h (0.8 will be slower, 0.2 faster; the pilot measures it).
- Seed 2 only if a row fires.

## Deviations (added after running; never edit the sections above)

## Result
