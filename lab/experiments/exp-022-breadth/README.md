# exp-022: Breadth: is there a rare drawn chemistry that keeps building?

- **Status: DRAFT, 2026-12-22. Not preregistered, no runs.** It goes ahead only if exp-021 ends in row 3 or 4. Run length and thresholds are filled in from exp-021, then Ember reviews it, then it is committed, then it runs.
- **Spec:** v0.6, frozen. Only the drawn chemistry changes. **Track:** B.

## Question
Under the same laws, does any of many random chemistries make large molecules of the same kind again and again **because energy flows through it**?

Why this measure: copies of a large molecule are the first thing that heredity would need. Size alone can come from slow settling, and variety alone can come from random joining.

## What the saved worlds already say (exploratory, zero runs: saved_states.py, saved_states.json)
"Repeats" is the chance that two molecules of 8 or more atoms are the same kind.
- **Repeats do occur in some drawn chemistries.** After 700 τ under the older laws (v0.2.3), the highest of 120 are 1069 (0.16), 1014 (0.09), 1012 (0.07; one kind 62 times), 1053 and 1072 (0.07).
- **In those, the twin without vents has them too** (0.14, 0.08, 0.06, 0.09, 0.04). So they come mostly from the bond energies, not from energy flow. A dark twin is needed for every chemistry.
- **The chemistries studied so far under v0.6 are poor in repeats**: among those with at least 30 such molecules, 0.017 at most at the standard density and 0.034 at half density (both 1016), and near zero in 1007 and 1095. They were picked for storage, not for this. The chemistries with the most repeats have never been run under v0.6.
- These are single snapshots, and the 120 were ranked after looking. Nothing here is a result.

## Design sketch
1. **Screen:** the 120 drawn chemistries with saved start states (1001–1120), each lit and dark, same start state. At about 4,000 steps/s in total, 500 τ each takes about 8 h.
2. **Score:** repeats lit minus dark, averaged over the late part of the run. Size and kinds are reported.
3. **Confirm:** the few highest, with a new seed and a longer run. Only the confirmation counts, because the best of 120 is high by chance.

## Open before preregistration
- Run length (exp-021 says how long worlds take to level off).
- Threshold for the score, from the noise between seeds in saved runs.
- Whether a composition effect can fake repeats when one atom type dominates. The dark twin has the same atoms, so the difference should be safe; check it.
