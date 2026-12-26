# exp-024: Does chemistry 1007 keep building while it is lit?

- **Preregistered:** 2026-12-25, committed before any run beyond the smoke. **Decision:** ADR-0030.
- **Spec:** v0.6. No law or constant changes. **Track:** B. **Machine:** the PC only (RTX 5070).

## Question
In exp-021 the molecules of 1007 were still growing after 33,000 τ in both lit worlds and in neither dark one. One seed missed the bar. Was that real, or luck in small worlds?

## Setup
- **Chemistry** 1007, **9 × 10⁴ atoms** at the usual density, 36 vents at the usual spacing. Seeds 21 and 22, each with its own start lattice.
- **Route** as before: 700 τ under the v0.2.3 laws with hot vents, then v0.6.
- **Arms:** *lit*; *dark* = the same 700 τ state and laws with vents at T = 1 and T_L = 1.
- **Length:** 33,000 τ after the switch, in segments of 3000, 10,000, 10,000 and 10,000 τ. The last three are exp-021's p1, p2, p3. A snapshot every 100 τ. The engine runs them in pieces of 1000 τ, each continuing exactly from the last.
- Tool: `engine/tools/bigworld.py --exp 024`.

## Measure and rule (exp-021's, unchanged)
- **Size:** bond-weighted molecule size in the far zone.
- **Growth** = p3 / p2 − 1, z from the AR(1)-corrected errors of ten blocks of 1000 τ in each segment.
- **Lit grows:** growth ≥ 5% with z ≥ 3. **Ahead of dark:** the lower lit growth is at least 5 points above the higher dark one.
- Only size decides, because only size was the lead. Kinds, repeats and the largest molecule are reported.

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop, debug, rerun that segment. |
| 2 | Both lit worlds grow, ahead of dark | **The lead is real:** energy keeps 1007 building. Describe what grows, and plan a longer run that asks whether it ever stops. |
| 3 | Both lit worlds grow, not ahead of dark | Slow settling that needs no energy. The lead is closed. |
| 4 | One lit world grows | Not reproduced. The lead is closed as "not shown"; no more seeds. |
| 5 | No lit world grows | The lead is closed. If the smallest growth that could have passed is above 10% in either lit world, say "could not tell" instead. |

## Prediction
Row 3 or 5: size rises slowly in lit and dark alike. The largest molecule is larger than in the 10⁴ worlds (330 and 445 atoms there), because nothing but the number of atoms limits it.

## Noise, estimated before the runs
exp-021's error of a growth in 1007 was about 5.6% at 10⁴ atoms. Nine times the atoms should give about 2%, so growth from about 6% can pass.

## Budget
Two stages of 0.7 M steps and four worlds of 33 M: 133 M steps, about 11 h at the measured 3390 steps/s, one world at a time (two at once are no faster in total). Every world finishes a piece of 1000 τ before any starts the next, so a stop of the machine costs one piece. If the time box ends first, there is no verdict, and the finished segments are reported as such.

## Known limits
- One chemistry, two seeds, one world size. A "no" says nothing about other chemistries.
- The bar is the same as in exp-021 so that the two can be read together. The noise is lower, so row 2 is easier to reach here than there if the effect is real.
- exp-021 ran on the Mac. Its numbers are context, not part of any test here.

## Smoke (2026-12-25, passed)
At full size, 2 τ each: the 700 τ stage's first steps, lit and dark. All checks pass, and 2 τ in one piece equals 1 + 1 τ bit for bit. The start states equal those of exp-022's builder, and 25 τ from them gives the same bits as exp-023's runs (`selftest`). The size measure equals the old code's. Speed 3390 steps/s.

## Review (Ember, before launch): agree with changes
docs/reviews/2026-12-25-larger-worlds.md. Nothing to change here; it recomputed the noise as 2.2%.
