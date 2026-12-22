# exp-020: Does the answer change in a world with four times the atoms?

- **Preregistered:** 2026-12-22, committed before any run. This is the one follow-up of ADR-0026.
- **Spec:** v0.6. No law, constant or density changes. **Track:** B.
- **Reviews:** the choice, docs/reviews/2026-12-22-exp-018-019-result.md; this draft, see "Review" below.

## Question
Three drawn chemistries hold a large stock of stored energy, and nothing in them is organised beyond bond counts (exp-019). Is that because 10⁴ atoms are too few?

## Why 1095 and not 1115 (the ADR's default)
ADR-0026 lets the strategy review replace the default.
- 1095 has the second-largest stock (1076 per 10⁴ far atoms) and the largest share of its ceiling (15%).
- Its molecules are the largest by far (up to 89 atoms in the far zone, against 13 in 1115), so a small world limits it most.
- It has the only left-over against the swap null (−6.2% and −7.3%). About 2.8 points of that are a flaw of the null (`replace_check.py`: per bond, random placement overshoots as much without locks as with them). The rest is unresolved.
- The review's first idea, a chemistry with both many free partners and self-catalysis, does not exist among the 26 drawn chemistries that can store: those with λ_self ≥ 1.5 have meet ≤ 106, and the best of them (1007) is already tested.

## Setup
- **World:** N = 4 × 10⁴, density 0.4, L = 316.23, 16 vents: the 1095 start state repeated 2 × 2. Vent spacing, vent share and far zone are unchanged.
- **Arms:** F9 and F0. **Seeds:** 1 and 2. 3000 τ, late window 1500–3000 τ. Four runs.
- The four copies start identical and drift apart through their own random numbers. Bonds that never break stay common to all four, so the four parts are not fully independent. The share of bonds still in common at 1500 τ is reported. The copies are correlated: the SE comes from time blocks of one world, not from four independent worlds.

## Measurements and thresholds
As exp-019 with A1 and A2, at N = 4 × 10⁴. Seed 1 decides with the z bars, seed 2 repeats without them.
- **Stock:** S, reported against 1072.8 and 1079.0.
- **Organisation beyond composition (A2):** C (A1.2), or O2 with |F9 − swap null| ≥ 2% of F0, |z| ≥ 3.8 on seed 1, the same sign on seed 2 and ≥ 2%, **in both versions**.
- The version with storage bonds carries the known flaw of the null (about −2.8%), so it cannot decide alone. The version without them does not depend on where stored bonds are placed.
- The preregistered exp-019 row (O1, O3, O2, C without the null) is computed and reported too.
- **Detectable:** at 10⁴ atoms the left-over's SE was 0.9–1.3% (without storage bonds). With 4 times the atoms it should be about half that at best, so an effect of about 2.5% can reach z 3.8. The SE actually found is reported.

## Prediction
- S within 5% of 1076 on both seeds.
- C between 1.0 and 1.15.
- Left-over without storage bonds between −2% and +1%, not significant. Left-over with them between −2% and −5%.
- So: row 3.

## Outcome → action

| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Debug. If it cannot be fixed by 2026-12-23 22:00, the report rests on exp-018 and exp-019 and says so. |
| 2 | Organisation beyond composition (the A2 rule above: C, or O2 beyond the swap null in both versions) on both seeds. O1 and O3, or the exp-019 row without the null, never give row 2 here | The answer becomes "yes, in one chemistry, and only in a larger world". The report describes what forms, from the saved runs. |
| 3 | None. This includes O2 passing in one version only, which is reported as a lead | The answer is "no, within limits", now up to 4 × 10⁴ atoms, with the smallest detectable effects. |
| 4 | Passes on seed 1 only | The answer is "not repeated", counted as row 3 and stated. |

No further run follows, whatever the row. The report is due 2026-12-24 18:00.

## Compute budget
At most 6 GPU hours (ADR-0026). The speed test (two copies at about 1000 steps/s each) gives 1.6 h for all four runs, so both seeds are run.

## Known limits
- One chemistry, chosen after its results at 10⁴ atoms were seen. The larger runs are new data.
- The start state has no structure larger than the old world.
- Run time per atom is unchanged. Slower processes than 3000 τ are not tested.

## Review
Ember, 2026-12-22, before launch: **agree with changes**. It rebuilt the tiled start states independently and they match, and found no fixed atom number, box or vent count in the analysis.
- Row 2 names the A2 rule and excludes O1 and O3: done.
- The copies are correlated, so the SE is from time blocks only: added.
- Let the version without storage bonds decide alone, because of the null's flaw: **not done**. A2 asks for both versions, and dropping one would make a "yes" easier. One version alone is reported as a lead (row 3).

## Deviations (added after running; never edit the sections above)

## Result
