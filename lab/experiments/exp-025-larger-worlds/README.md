# exp-025: What does a world of a million atoms do that a small one cannot?

- **Preregistered:** 2026-12-25, committed before any run beyond the smoke. **Decision:** ADR-0030.
- **Spec:** v0.6. No law or constant changes. **Track:** B. **Machine:** the PC only (RTX 5070).

## Question
All worlds so far were 158 σ wide (one test: 316 σ). Two kinds of organisation could have been missed there: patterns larger than the box, and a molecule that gets copied somewhere and spreads locally. Does either appear in a world 1581 σ wide while energy flows, and not in its dark twin?

## Setup
- **10⁶ atoms**, 400 vents at the usual spacing, usual density. Route and arms (lit, dark) as in exp-024.
- **Chemistries** 1095, 1007, 1115, 1016, in this order: the largest variety, the open lead, the largest stock of stored energy, and the third chemistry whose storage was replicated. All were chosen from small worlds. One seed (31) each.
- **Length:** 3000 τ after the switch, a snapshot every 100 τ. The last 1500 τ (15 snapshots) are judged. The engine runs in pieces of 500 τ, each continuing exactly from the last.
- **Pilot:** 1095 first, for speed and file size only. No threshold changes after it.
- Tool: `engine/tools/bigworld.py --exp 025`.

## Measures
"Large" means at least 8 atoms.

**Patterns.** For the centres of large molecules, and for stored bonds: how uneven is their density at wavelengths over 160 σ, 80–160 σ and 40–80 σ? It is the power of the density waves divided by that of the same molecules put at random places, so larger molecules alone do not count. The waves of the vent lattice itself are left out.
- **Pass:** lit ≥ 1.2, lit / dark ≥ 1.5, z ≥ 3.5. z comes from the number of independent waves, and all snapshots of a world count as one.

**Local copies.** Among pairs of large molecules closer than 20 σ (far zone only): how many are the same kind, over the number expected if the kinds were dealt out at random?
- **Pass:** lit ≥ 2, lit / dark ≥ 2, z ≥ 5 (leaving out each of 25 regions in turn), and at least 30 same-kind pairs per snapshot.

Reported, not deciding: size, kinds, repeats, the largest molecule and the most copies of one kind near each other, against the 10⁴ worlds of exp-023 where they exist (1095, 1115, same machine).

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop, debug, rerun. |
| 2 | Local copies pass in a chemistry | **First sign of copying.** Repeat that chemistry with a new seed, lit and dark, before any claim; meanwhile look at which molecules and how they multiply. |
| 3 | Only patterns pass | Repeat with a new seed, lit and dark. If it holds, describe the pattern and what sets its size. |
| 4 | Nothing passes | World size up to 100 times is not what is missing under these laws. Write it up. No larger world, no more chemistries at this size without the owner. |

A repeat passes only if the same measure passes again (for patterns: in the same band).

## Prediction
Row 4. Energy enters evenly (light) or at the vents and is spent within about 10 σ, so nothing should couple regions 160 σ apart.

## False alarms
24 pattern tests at z ≥ 3.5 and 4 copy tests at z ≥ 5: well under 1% together if the errors are right, and any hit has to repeat. On made-up worlds the rules gave 0 false alarms in 40 pairs for patterns (20 of them with lit molecules three times larger) and 0 in 40 for copies; a planted wave and planted copies were found (`selftest`).

## Budget
Four stages of 0.7 M steps and eight worlds of 3 M: 27 M steps, about 10 h at the measured 740 steps/s, one world at a time. About 6 GB of snapshots. The world pairs run in the order above. If the time box ends first, the finished pairs are judged and the others are reported as not run.

## Known limits
- 3000 τ is short: diffusion crosses about 100 σ or less in that time, so slower or larger patterns would be missed. Longer runs at this size cost hours per 1000 τ.
- One seed per chemistry; that is why every hit needs a repeat.
- Large molecules keep each other at a distance, so their centres are spread more evenly than at random (power about 0.6 in the smoke). A weak pattern in them, below about twice the dark level, would be missed. Stored bonds do not have this limit.
- "Far zone" goes by a molecule's centre. The outer atoms of a very large one can still touch the edge of a vent; a hit in copies is checked for this first.
- Copies are found by exact kind. A family of similar molecules would be missed; snapshots are kept.

## Smoke (2026-12-25, passed)
At full size, 2 τ each, lit and dark. All checks pass, and 2 τ in one piece equals 1 + 1 τ bit for bit. A snapshot takes 24 MB and one second to measure. Speed 710–770 steps/s.

## Review (Ember, before launch): agree with changes
docs/reviews/2026-12-25-larger-worlds.md. The tool now names the outcome row itself. The vent lookup was also tested in a box of this size. Two limits were added above.

## Deviations (added after running; never edit the sections above)
- Paused 2026-12-26 15:05 to 17:23 while the owner used the PC. It went on from the last finished piece; about one minute of computing was lost. ADR-0030 moves the time box by the length of the pause, to 2026-12-27 04:18.
- Paused again 2026-12-26 20:07 to 20:29 for the same reason; the first piece of 1016 (lit) started again from its beginning, about eight minutes lost. Time box: 2026-12-27 04:40.
- Stopped 2026-12-26 about 21:38 because the PC ran low on memory (other programs; the engine itself uses 0.4 GB). Started again at once from the last finished piece, under two minutes lost.
- Finished pieces are measured while others still run. Only the number of pieces is printed; no result is looked at before all worlds are complete.
