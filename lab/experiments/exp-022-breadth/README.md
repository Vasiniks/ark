# exp-022: Breadth: does energy flow make any random chemistry repeat its large molecules?

- **Status: DRAFT for review, 2026-12-23.** It runs only if exp-021 ends in row 3 or 4. Nothing beyond start states and a smoke before it is committed as preregistered.
- **Spec:** v0.6, frozen. Only the drawn chemistry changes. **Track:** B.

## Question
Across 120 random chemistries under the same laws, is there one that makes the same large molecules again and again **because energy flows through it**?

Copies of a large molecule are the first thing heredity would need. Size alone can come from slow settling (exp-021), and variety from random joining.

## Known before the runs (exploratory, saved states only)
"Repeats" is the chance that two molecules of 8 or more atoms are the same kind.
- **Some drawn chemistries do repeat large molecules** (saved_states.py; v0.2.3, 700 τ): 1069 (0.16), 1014 (0.09), 1012 (0.07; one kind 62 times), 1053, 1072 (0.07). **Their twins without vents do so too** (0.14, 0.08, 0.06, 0.09, 0.04), so it comes mostly from the bond energies. None of these has been run under v0.6.
- **The 13 chemistries run under v0.6 were picked for storage.** Among those with at least 30 such molecules the highest is 0.017 at the standard density (0.034 at half density), both in 1016. Storage bonds do not raise repeats there.
- **Repeats are a steady measure** (noise.py, 1500–3000 τ). Where they are above 0.005, the means of 100 τ blocks scatter by 4–7%, are not positively correlated, and two seeds of 1016 agree within about 3% late in the run. They are close to level by 1500 τ. In 1095 and 1043 they are below 0.0005 and noisy.

## Setup
- **Chemistries:** all 120 with saved start states (1001–1120). No selection. 1007 and 1095 are run again like the others.
- **Arms:** *lit* (v0.6 as specified) and *dark* (same state and laws, vents T = 1, light T_L = 1), as in exp-021.
- **Start:** the exp-003 driven final state at 700 τ, with the v0.6 laws switched on (the same route as exp-019). 10⁴ atoms, density 0.4, run seed 1.
- **Screen:** 1000 τ each. Measured over the second half (500–1000 τ), a snapshot every 25 τ, five blocks of 100 τ.
- **Confirmation:** every candidate (at most the 8 with the largest lit − dark), lit and dark, run seed 2, 3000 τ, measured over 1500–3000 τ. Both seeds share the start state.

## Rule
A chemistry is a **candidate** if, lit against dark:
- repeats in lit ≥ 0.005, from ≥ 30 molecules of ≥ 8 atoms;
- repeats at least **twice** those in dark, with z ≥ 5;
- more molecules of ≥ 8 atoms that have a twin. Otherwise repeats could rise only because light breaks up the rest.

It is **confirmed** if the same rule holds in the confirmation run.

Why twice: small shifts are certain somewhere among 120, because light changes how many bonds there are. A chemistry where energy makes the copies should not be close.

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop, debug, rerun what it touched. |
| 2 | At least one confirmed chemistry | **Energy flow makes copies there.** Study that chemistry: which molecule, which reactions make it, and does its presence speed up its own making? Each with its own preregistration. |
| 3 | Candidates, none confirmed | Passing effect or chance. Report them; otherwise as row 4. |
| 4 | No candidate | In 120 random chemistries under these laws, energy flow does not make large molecules repeat. Time (exp-021) and breadth are then both not what is missing at this scale. Write it up as the answer. No law is added; what comes next is the owner's decision. |

**Also reported, not deciding:** in how many of the 120 energy flow raises or lowers repeats by more than 20%, and the same for size and kinds. That is the map under v0.6.

## Prediction
Row 4. Energy flow changes repeats by more than 20% in many chemistries, more often down than up, because light and storage bonds add variety.

## Budget
- Screen: 240 runs × 1000 τ, about 17 h at 4,000 steps/s in total. Confirmation: at most 16 runs × 3000 τ, about 3.5 h.
- **Over 4 h, because** the question is how rare something is, and the dark twins are what makes any one answer readable. The twins cost half.
- **Time box:** result within 30 h of launch. Chemistries run in seed order, both arms together, so a stop leaves whole pairs of an arbitrary subset.
- Disk: about 2 GB.

## Known limits
- 1000 τ is short. Something that builds slowly would be missed; exp-021 looked for that in two chemistries only.
- If nothing is found in 120, the true share can still be up to about 2.5% (95%).
- 10⁴ atoms and one density. Copies must be exact (same graph of atom types and bonds).
- Repeats show copies, not copying. Row 2 only opens that question.

## Review
(pending)

## Deviations (added after running; never edit the sections above)

## Result
