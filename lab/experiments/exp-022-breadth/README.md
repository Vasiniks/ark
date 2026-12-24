# exp-022: Breadth: does energy flow make any random chemistry repeat its large molecules?

- **Preregistered:** 2026-12-23, committed before any run beyond the smoke. **Decision:** ADR-0028. exp-021 ended in row 4, which sends us here.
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
- **Start:** the exp-003 driven final state at 700 τ, with the v0.6 laws switched on (the same route as exp-019). 10⁴ atoms, density 0.4, run seed 1.
- **Step 1, lit:** all 120 under v0.6 as specified, 1500 τ.
- **Step 2, dark:** the same state and laws with vents T = 1 and light T_L = 1 (as in exp-021), only for chemistries whose lit world passes the lit part of the rule. The others cannot become candidates, so their twins would decide nothing.
- **Measured** over the whole world, in the last 800 τ, a snapshot every 25 τ, eight blocks of 100 τ. Whole world, not far zone: copies count wherever they are, and light reaches everywhere.
- **Step 3, confirmation:** every candidate (at most the 8 with the largest lit − dark), lit and dark, run seed 2, 3000 τ, measured over the last 1500 τ. Both seeds share the start state.

## Rule
A chemistry is a **candidate** if, lit against dark:
- repeats in lit ≥ 0.005, from ≥ 30 molecules of ≥ 8 atoms (the lit part);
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
| 4 | No candidate | In 120 random chemistries under these laws, energy flow does not make large molecules repeat. Breadth is then not what is missing at this scale, and time was not in the two chemistries tried (exp-021, with a close call on size in 1007 that must be reported with it). Write it up as the answer. No law is added; what comes next is the owner's decision. |

**Also reported, not deciding:** among chemistries with a dark twin, how often energy flow raises or lowers repeats by more than 20%; size and kinds; and the drift of repeats from the first to the second half of the window. A candidate whose repeats still drift by more than 20% is flagged, and the 3000 τ confirmation decides.

## Prediction
Row 4. 10–30 lit worlds repeat enough to need a twin. In most of them the twin repeats at least as much, because light and storage bonds add variety.

## Budget
- Step 1: 120 × 1500 τ, about 12.5 h at 4,000 steps/s in total. Step 2: about 1–3 h. Step 3: at most 3.5 h.
- **Over 4 h, because** the question is how rare something is.
- **Time box:** result within 30 h of launch. Chemistries run in seed order, so a stop leaves an arbitrary subset.
- Disk: about 2 GB.

## Known limits
- 1500 τ is short. Something that builds slowly would be missed; exp-021 looked for that in two chemistries only.
- If nothing is found in 120, the true share can still be up to about 2.5% (one-sided 95%).
- Chemistries where energy flow *lowers* repeats below 0.005 get no dark twin, so that side is not counted.
- 10⁴ atoms and one density. Copies must be exact (same graph of atom types and bonds).
- Repeats show copies, not copying. Row 2 only opens that question.

## Smoke (2026-12-23, passed)
Two chemistries, lit and dark, 25 τ: all run checks pass, a repeated run is bit for bit the same, and step 1 should take about 12.2 h.

## Review (Ember, 2026-12-23, on the first draft): agree with changes
- **Dark twins only where they can decide:** done. The first draft ran all 240; this finds the same candidates.
- **500 τ may be too little settling time:** done. The time saved goes into 1500 τ runs with 700 τ of settling. Drift inside the window is reported.
- **Stop if a snapshot is missing:** done.
- **Say whether repeats are far-zone or whole-world:** done (whole world).
- **Shuffled atom types as a control:** not done. The dark twin has the same atoms and answers the same doubt.
- **A new start state for the confirmation:** not done, to keep it simple. If row 2 fires, the study that follows starts from new states.

## Deviations (added after running; never edit the sections above)

- The owner paused the runs 2026-12-23 10:07–23:20 (processes suspended, then continued from the same step). The 30 h time box is moved by the pause, to 2026-12-25 03:15. A second pause, 2026-12-24 00:31–02:08, moves it to 04:50.

## Result
Analysed 2026-12-24 13:37 (result-s1.json). All 148 runs pass every run check. Running time 15.5 h, without the pauses.

**Row 4: no candidate.** Energy flow does not make large molecules repeat in any of the 120 chemistries, by the rule. Step 3 was not needed.

- **28 of 120** lit worlds repeat enough to need a dark twin. In all of them the dark twin repeats about as much, or more.
- **Lit / dark:** median 0.97, highest 1.14 (1088, z 1.3); the bar was 2 with z ≥ 5. The largest z on the positive side is 1.3.
- **The test could have seen it.** With the errors of these runs, a doubling would have had z ≥ 6 in every pair.
- **Strongest repeats** (lit, dark): 1069 (0.164, 0.169), 1053 (0.096, 0.094), 1014 (0.094, 0.089), 1012 (0.064, 0.064). They come from the bond energies.
- **Energy lowers repeats** by more than 20% in four: 1082 (0.58, z −11), 1037 (0.61, z −5.5), 1092 (0.70, z −8.7) and 1071 (0.80, z −1.4, so not clear). It raises them by more than 20% in none.
- **Drift:** lit repeats in 1060 (+26%) and 1088 (−26%) still moved by more than 20% inside the window. Neither is a candidate.

### What the screen could not judge
- 16 of the 120 have fewer than 30 molecules of ≥ 8 atoms. Eight of those have repeats ≥ 0.005, the highest being 1009 (0.117, from 26 molecules) and 1102 (0.115, from 8). They were excluded by the rule and have no dark twin.
- With none found among the 104 that could be judged, the true share can still be up to about 2.8% (one-sided 95%), for this start, length and size.

### Prediction
Row 4: held. 10–30 twins needed: 28. In most of them the twin repeats at least as much: 19 of 28.

### Review (Ember): agree with changes
docs/reviews/2026-12-24-longer-and-wider.md. Row 4 stands. A recount with separate code gives the same repeats. The answer: docs/reports/2026-12-24-longer-and-wider.md.
