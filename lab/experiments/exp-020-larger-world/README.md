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

**Row 3 (2026-12-22; 4 of 4 runs, all checks pass): no organisation beyond composition by the preregistered rule, with a repeated lead in molecule size. The prediction on the lead was wrong.**

| | Seed 1 | Seed 2 | Predicted |
|---|---|---|---|
| Stock S per 10⁴ far atoms | 1053 ± 7 | 1033 ± 4 | 1076 ± 5%: held |
| C (different molecules) | 1.06 [1.05, 1.07] | 1.06 [1.05, 1.06] | 1.0–1.15: held |
| C in F0 | 1.05 [1.00, 1.09] | 1.06 [1.02, 1.09] | |
| O2 with storage bonds: F9 / null / left over | +20.8% / +31.7% / **−10.9%** ± 0.7% (z −5.4) | +25.5% / +31.8% / **−6.4%** ± 0.4% (z −6.0) | left over −2% to −5%: **failed** |
| O2 without: F9 / null / left over | −9.2% / −2.1% / **−7.0%** ± 0.5% (z −3.2) | −4.2% / −1.8% / **−2.3%** ± 0.3% (z −3.9) | −2% to +1%, not significant: **failed** |
| Row of exp-019 without the null | none fires | none fires | |

- **Why row 3.** A2 needs |z| ≥ 3.8 on seed 1 in both versions. The version without storage bonds has z −3.2. The version with them passes on both seeds: this is the "one version only" case, reported as a lead.
- **It is a near miss, and the test was weak there.** The blocks of seed 1 drift slowly (n_eff 3.6), so only an effect of about 18% could have reached the bar in that version. On seed 2 the figure is 2.2%. A miss here is not evidence of no effect.
- **Direction.** Molecules are *smaller* than the same bonds placed at random would make them. Nothing larger is being built.
- **Molecules and clusters:** largest far molecule 98 and 107 atoms (F0 91 and 95; about 89 in the small world). Largest cluster of stored bonds 15.
- **Bonds in common between the four copies at 1500 τ:** 2.5% and 2.4% in F9, 0.2% in F0. The copies had come apart.

### Exploratory (zero runs, after the result)
- **Flaw of the null** (`replace_check.py`): putting the storage bonds back at random overshoots by 1.9% and 1.7% in F9, and by the same amount per bond in F0. That explains about 2 of the 10.9 and 6.4 points. It says nothing on the version without storage bonds.
- **All four 1095 pairs, old and larger world.** Left over without storage bonds: −1.1, −3.5, −7.0, −2.3% (mean −3.5% ± 1.3% from the spread between runs, t = 2.7 on 3 df, p ≈ 0.07). With them: −6.2, −7.3, −10.9, −6.4% (mean −7.7% ± 1.1%, t = 7.0, p ≈ 0.006), of which 2–3 points are the null's flaw. All eight have the same sign.
- **Runs differ more than their block errors say:** −7.0% ± 0.5% against −2.3% ± 0.3%. The error from time blocks of one world is too small for O2. Molecule size also still creeps up by 2–4% over the late window in all four runs (`o2_table.py`).
- **Reading.** A small real effect is likely in the version with storage bonds: they join fewer large molecules than chance would. A dull cause is possible (which atoms lose their ordinary bonds is not random) and was not tested. Not claimed.
