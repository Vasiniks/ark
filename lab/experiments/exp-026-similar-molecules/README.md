# exp-026: Do similar molecules, not only exact copies, gather or take over where energy flows?

- **Preregistered:** 2026-12-27, committed before any lit world was measured this way. **Decision:** ADR-0032.
- **Spec:** v0.6. No new runs: the saved worlds of exp-024 and exp-025. **Machine:** the PC only.

## Question
exp-022 and exp-025 looked for exact copies. A molecule that is copied with errors gives a family of similar ones, and those measures would miss it. Is there such a family in a lit world and not in its dark twin?

## Measure (`engine/tools/similar.py`)
- A **fragment** is an atom with its bonded partners: its type and the sorted types of its neighbours. A molecule is the collection of its fragments.
- **Likeness** of two molecules = shared fragments / all fragments of both. **Relatives** have a likeness of at least 0.6. In a molecule of ten atoms that allows one lost atom (0.73) or one changed outer atom (0.67), not a changed inner one (0.54 or less).
- The 0.6 was set on the states *before* lit and dark part. There, two random large molecules are relatives in 0.8% (1095), 3.3% (1007) and 19% (1016) of cases. At 0.5 it is 2–26%, too many to see a rise.
- "Large" is at least 8 atoms, as before.

| Measure | What it is | Passes if |
|---|---|---|
| **Family** | Chance that two large molecules of the world are relatives | lit ≥ 1.5 × dark, z ≥ 5 |
| **Neighbours** | Relatives closer than 20 σ, over the number expected if the molecules were dealt out over the same places (far zone) | lit ≥ 1.25, lit / dark ≥ 1.25, z ≥ 5 |
| **Spot** | The one molecule with the most relatives around it, against 500 deals (finds a single place) | p ≤ 0.002 at 3 or more of 5 times in lit, and there the score is at least twice the dark world's highest |

z: leaving out each of 25 regions in turn, with all snapshots of a world taken together.

**The control.** Every world is also compared with *the same bonds at random*: each dark snapshot gets lit's number of bonds of every type pair, placed at random (exp-027's README describes it). A chemistry with few atom types makes similar molecules by counting alone, and energy changes the counts.

## What it can see (self-test, before any lit world was measured)
Families were planted in the common start states: copies of one molecule of 10–12 atoms, each with one outer atom changed or lost. Two such copies are relatives of each other in 36–55% of cases.

| Chemistry | Family: share of the large molecules needed | Neighbours: share that must sit in patches 20 σ wide | Spot: relatives in one place found in most of 20 trials |
|---|---|---|---|
| 1095 | 15% | 2% | 6 |
| 1007 | 40% (small worlds 30%) | 10–15% | 12 (small worlds 6) |
| 1016 | cannot pass | 30% | 6 |

- The first pass marks (2 for family, 1.5 for neighbours) could not be reached in 1016 by any planted family. They were lowered to 1.5 and 1.25 for this reason, before any lit world was measured. The control guards against the false alarms that this invites.
- 1016 has few kinds of molecules, and a fifth of all pairs are relatives anyway. There, only neighbours and spots can tell.
- Neighbours and spots are the sensitive measures, family is a coarse one.

## Worlds
| Experiment | Chemistries | Seeds | Snapshots |
|---|---|---|---|
| exp-025, 10⁶ atoms | 1095, 1007, 1016 | 31 | 1600, 1700 … 3000 τ; spot at 1000, 1500 … 3000 τ |
| exp-024, 9 × 10⁴ atoms | 1007 | 21, 22 | 24,000, 25,000 … 33,000 τ; spot at 25,000, 27,000 … 33,000 τ |

1115 has almost no large molecules and is left out, as in exp-025.

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A planted family is not found by the self-test | Fix the measure before looking at any lit world. |
| 2 | Family or neighbours passes against both dark and the control, or spot passes | **A lead.** Not claimed. Show which molecules, and repeat with a new seed under its own plan. |
| 3 | Family or neighbours passes against only one of the two | Against dark only: energy changed how many bonds of each type there are, not how they are arranged. Against the control only: the control disturbs molecules that are the same lit and dark. Report, no lead. |
| 4 | Nothing passes | Similar molecules are not favoured either. The paper's blind spot shrinks to cycles and compositions. |

## Prediction
Row 4. In exp-025 energy changed almost nothing about large molecules. Neighbours will be a little above 1 in lit and dark alike, because atoms of a kind stick together.

## Known limits
- Three chemistries, picked from small worlds for what they had shown. In 1007, 300 atoms can hang together; two such giants are hardly ever relatives.
- A cycle of reactions, or a composition without common fragments, would still be missed.
- These worlds were analysed before, with other measures, so we knew that little differs between lit and dark.
