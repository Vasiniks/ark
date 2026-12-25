# exp-023: Does the PC give the same physics as the Mac?

- **Preregistered:** 2026-12-25, committed before any run beyond the smoke. **Decision:** ADR-0029.
- **Spec:** v0.2.3 laws to 700 τ (as exp-003), then v0.6, frozen. **Track:** B. **Device:** RTX 5070, Vulkan, Windows.

## Question
Do worlds run on the PC have the same statistics as the same worlds run on the Mac, with and without energy, within the spread between seeds?

## Known before the runs
- Engine tests 29/29, `validate` on n4000 and n4000v, bit-for-bit repeats and zero ledger error at 10⁴, 10⁵ and 10⁶ atoms (docs/research/2026-12-25-pc-port.md).
- The oracle on the PC agrees with the Mac's to rounding.
- Long GPU runs cannot match bit for bit (ADR-0014), so they are compared as statistics.

## Setup
- **Different from the handoff's step 4:** it asks for the Mac's saved start states (the starter pack). That pack is not on the PC. Every world is rebuilt here from the oracle's start lattice instead. This also tests the 0–700 τ stage and gives a real spread between seeds. The cost: the start state adds to the spread.
- **Chemistries:** 1069, 1082, 1088 (named in the handoff; lit and dark twins exist), 1095 and 1115 (the Mac has two seeds of the energy taken from the light, over 3000 τ).
- **Seeds:** 11, 12, 13. The Mac used 1 (and 2), so no world shares its noise.
- **Stage 1:** 700 τ driven, exp-003's setup.
- **Stage 2:** from this run's own 700 τ state, v0.6 on by exp-022's code. Lit and dark, 1500 τ, for the first three; lit, 3000 τ, for 1095 and 1115.
- For 1095 and 1115 the exp-022 quantities are read from the first 1500 τ of the longer run, over the Mac's window.
- **The Mac's numbers** are the committed result files of exp-003, exp-022 and exp-019. All measurements reuse those experiments' code.
- **Tool:** engine/tools/exp023.py. 10⁴ atoms, density 0.4, two worlds at a time.

## Measurements, and the largest shift that still counts as the same
| From | Quantity (window) | Allowed |
|---|---|---|
| exp-003, 5 worlds (500–700 τ) | bonds | 1% |
| | mean molecule size | 2% |
| | kinds of molecule | 5% |
| | largest molecule | 10% |
| | bond breaks per τ | 3% |
| | entropy production | 5% |
| exp-022, 8 worlds (700–1500 τ) | molecule size (weighted) | 5% |
| | kinds | 5% |
| | molecules of ≥ 8 atoms | 7% |
| | repeats, only where the Mac has ≥ 0.005 | 15% |
| exp-019, 2 worlds (0–3000 τ) | energy taken from the light | 3% |

The limits are set by what would matter: the findings so far rest on differences of 20% or more, and on energy budgets good to a few per cent.

## Rule
For each quantity, in logs: the shift is the mean over worlds of Mac minus PC. Its error comes from the spread between seeds (pooled variance, Student t), not from the errors inside a run.
- **Same:** the 95% interval of the shift lies inside the allowed range, and the worlds do not scatter more than seeds do (F test, p ≥ 0.001).
- **Different:** the whole interval lies outside the allowed range, or the scatter test gives p < 0.001.
- **Unclear:** anything else.

A shift that is significant but inside the range counts as the same and is reported.

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A run check fails | Stop, debug, rerun what it touched. |
| 2 | Any quantity different | No PC result counts. Find the cause: first the Mac's start states on the PC, then kernel by kernel against the oracle. |
| 3 | None different, some unclear | Three more seeds (14–16), once. What is still unclear is named in ADR-0029, and no PC result may rest on it until it is settled. |
| 4 | All the same | The PC is accepted for experiments (ADR-0029). |

In every case a comparison never mixes machines.

## Prediction
Row 4 or row 3. If unclear, the repeats or the largest molecule, which have the widest spread.

## Budget
15 runs of 700 τ, 18 of 1500 τ and 6 of 3000 τ: about 1 h 45 min on the GPU. Row 3 adds the same again once. Time box: result by 2026-12-25 20:00. Disk: about 1 GB.

## Known limits
- Differences smaller than the allowed range are not excluded.
- One density, one size. Larger worlds are covered by the engine tests and the ledger only.
- The Mac has one seed for most quantities. The rule assumes its seeds spread as much as the PC's.
- Rebuilt start states test the statistics of the whole chain. They cannot show that the same state evolves the same way; the engine tests do that for short runs, against the oracle.

## Smoke (2026-12-25, passed)
Chemistry 1001 (not in the comparison): the whole chain runs, checks are clean, a repeated run is bit for bit the same. On made-up data the rule passes equal machines in 60 of 60 cases, and calls a 10% shift different in 59 of 60.

## Review (Ember, 2026-12-25): agree with changes
docs/reviews/2026-12-25-exp-023.md. Its one required change rested on a misreading of the Mac's window and was not made; the reason is given there.

## Deviations (added after running; never edit the sections above)

## Result
