# exp-021: Eleven times longer, lit against dark

- **Preregistered:** 2026-12-22, committed before any run beyond the smoke. **Decision:** ADR-0027.
- **Spec:** v0.6. No law or constant changes. **Track:** B.

## Question
Given much more time, does a lit world keep building, beyond what the same world does when its energy is switched off?

## Setup
- **Chemistries:** 1007 (self-catalysed, small stock, largest molecules still growing at 3000 τ) and 1095 (large stock, many kinds of molecules, the open lead). Both were chosen after seeing their first 3000 τ; everything after that is new.
- **Start:** the final states of the four saved runs with locks (exp-015 and exp-019, seeds 1 and 2), at 3000 τ.
- **Arms:** *lit*, continued unchanged. *Dark*, the same state and laws with vents at T = 1 and light at T_L = 1, so the world must run down to equilibrium.
- **Length:** 30,000 τ more, in three segments of 10,000 τ (p1, p2, p3). 2 chemistries × 2 seeds × 2 arms = 8 worlds, 10⁴ atoms.
- A snapshot every 50 τ. Every segment is checked: ledger, atom counts, bond table, configuration.

## Measures (blocks of 1000 τ; segment means)
| Measure | Meaning |
|---|---|
| size | bond-weighted molecule size in the far zone (O2) |
| kinds | number of different molecules, monomers included |
| repeats | chance that two molecules of ≥ 8 atoms are the same kind. A molecule that gets copied, or that wins, would raise it. |

- **Growth** = p3 / p2 − 1. z from the AR(1)-corrected errors of the ten blocks in each segment.
- **Lit grows:** growth ≥ 5% with z ≥ 3 on **both** seeds. For repeats, p3 must also be ≥ 0.005 on both seeds; it is about 0.0003 at 3000 τ, i.e. practically nothing repeats.
- **Ahead of dark:** the lower of the two lit growths is at least 5 points above the higher of the two dark ones.
- Reported, not deciding: the *level* lit against dark. Stored bonds alone make molecules larger (exp-019), so a level difference is no news. Also the largest molecule, the stored bonds, and the course over time.

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop, debug, rerun that segment. |
| 2 | In at least one chemistry a measure grows in the lit world and is ahead of dark | **Time matters.** Describe what grows from the snapshots, and confirm it with a new seed from the original start state, at the same length. |
| 3 | A measure still grows in the lit world, but not ahead of dark | Slow settling, not building. Time is not what is missing. Earlier size comparisons at 3000 τ were made on moving ground; say so in the report. Next: breadth. |
| 4 | Nothing grows any more | The worlds have levelled off. Time up to 33,000 τ is not what is missing. Next: breadth. |

**Breadth** means screening many more drawn chemistries under the same laws for the rare one that keeps building. This experiment then says how long each has to run.

## Prediction
- Row 4, or row 3 on size in 1007. Repeats stay near zero everywhere.
- In the dark the stored bonds decay, and in 1095 molecules shrink towards the size without stored bonds.

## Noise, known before the runs
Within 1000 τ, size scatters by about 12% between snapshots in 1007 and 4% in 1095. A 5% change over 10,000 τ may be missed in 1007 (z < 3). If z decides, the row is reported with the smallest growth that could have passed.

## Budget
Smoke: about 5,400 steps per second for four runs side by side, so 12.4 h for all eight worlds. All worlds finish a segment before the next starts. If time runs out, the longest finished segment is analysed and reported as such.

## Smoke (2026-12-22, passed)
100 τ in one piece equals 50 + 50 τ bit for bit, so the segments do not disturb the run. All checks pass in lit and dark.

## Known limits
- Two chemistries, 10⁴ atoms, two seeds. The seeds share a chemistry and an original start state.
- Three measures. Something new in shape or movement could be missed; snapshots are kept for a later look.
- Six tests (two chemistries × three measures) with no correction. The rule asks for both seeds and for a lead over both dark worlds, and row 2 needs a confirmation run.

## Review (Ember, before launch): agree with changes
It checked in the engine code that dark leaves no source on and changes no law, and that the analysis follows the rule.
- **Power of size, estimated from the saved runs:** the error of a growth is about 5.6% in 1007 and 1.8% in 1095. So only growth above roughly 17% in 1007 and 5% in 1095 can reach z 3. Accepted and stated here; thresholds are unchanged. The smallest growth that could have passed is reported with the result.
- **Repeats** can only pass if they rise about 16-fold. Intended: smaller changes are counting noise.
- **Missing snapshots** now stop the analysis instead of being averaged over: done.
- **A third chemistry instead of a second seed:** not done. Runs of one chemistry differed by more than their block errors in exp-020, so one seed cannot carry a result.
- A lower z for row 3: not done, to keep one bar.

## Deviations (added after running; never edit the sections above)

## Result
