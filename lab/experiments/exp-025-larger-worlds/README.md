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
- Added after the result, deciding nothing: how weak a wave each pattern test could still pass (`engine/tools/exp025_compare.py`), and how all atoms are spread over time (`engine/tools/exp025_atoms.py`).

## Result
**2026-12-26 22:46. Row 4: nothing passes.** No pattern wider than the old worlds in any of the four chemistries, and no local copies in the three that make enough large molecules to tell. All 48 pieces pass their checks, one engine build (sha e2e3131a…), 9.8 GPU hours.

**Patterns: lit over dark** (pass: at least 1.5, and lit at least 1.2). In brackets the lit value itself; 1 is random.

| Chemistry | Large molecules: over 160 σ | 80–160 σ | 40–80 σ | Stored bonds: over 160 σ | 80–160 σ | 40–80 σ |
|---|---|---|---|---|---|---|
| 1095 | 0.77 (0.49) | 0.86 (0.63) | 0.99 (0.86) | 0.56 (0.53) | 0.66 (0.62) | 0.86 (0.88) |
| 1007 | 1.08 (0.76) | 0.98 (0.90) | 0.95 (1.80) | 0.98 (0.95) | 1.02 (0.98) | 1.00 (0.99) |
| 1115 | no real test | no real test | no real test | 0.64 (0.62) | 0.75 (0.70) | 0.75 (0.72) |
| 1016 | 0.96 (0.59) | 0.97 (0.90) | 0.96 (1.50) | 0.98 (0.96) | 0.97 (0.99) | 1.01 (1.00) |

**Local copies: same-kind neighbours over chance** (pass: lit at least 2, and twice the dark value)

| Chemistry | Lit | Dark | Same-kind pairs per snapshot, lit |
|---|---|---|---|
| 1095 | 0.96 | 0.98 | 22 |
| 1007 | 1.23 | 1.22 | 17 |
| 1115 | no test: almost no large molecules | | 0 |
| 1016 | 1.09 | 1.10 | 2867 |

**Single spots (added after the result; `engine/tools/exp025_spots.py`).** The planned copy rule has a blind spot. It leaves out each region in turn, so it can never pass when all copies sit in one place, however many there are, and one place is what the question asks about. The self-test had planted its copies everywhere, so it missed this. A direct search for the kind that is most crowded together, against kinds dealt out at random over the same places, at five times from 1000 to 3000 τ:

| Chemistry | Lit: smallest p of five | Dark: smallest p of five | Same-kind neighbours it can find |
|---|---|---|---|
| 1095 | 0.40 | 0.37 | 3 of a rare kind, 8 of the commonest |
| 1007 | 0.15 | 0.14 | 3 of a rare kind, 8–12 of the commonest |
| 1016 | 0.010 | 0.015 | 3 of a rare kind; the commonest (1571 in the world) not even reliably at 32 |

- 1095 and 1007 show nothing. In 1016 some common molecules sit slightly closer together than chance, lit and dark alike, so energy does not cause it. The planned measure says the same (1.09 and 1.10).
- 1115 has almost no large molecules (180 in a million atoms), so copying was not tested there.

**What the planned tests could see**
- Copies spread over the world: 1095 and 1007 would have passed from about 2.5 to 4 times chance (planted copies), 1016 from a little over 2 times. The scripts are in `checks/`.
- Patterns over 160 σ: a single wave of 11–14% in the large molecules (not 1115), of 7–12% in the stored bonds of 1095 and 1115, 23–32% in those of 1007 and 1016. At 40–80 σ only strong ones, 23% and more.
- The stored bonds of lit 1095 and 1115 are spread *more* evenly than at random (0.5–0.7). Probably because so many atoms carry one that there is little room for unevenness; not tested. "Stored bonds do not have this limit" under Known limits was therefore wrong for these two.

**Against the small worlds** (lit, 10⁴ atoms, three seeds, same span, per atom): size, bonds and stored bonds agree within 2% in 1095 and 1115. The largest molecule is larger (96 against 51 atoms in 1095), as more atoms give more chances. 1115 has fewer large molecules (1.8 against 2.4 per 10⁴ atoms); looked at afterwards, not explained.

**Not at rest after 3000 τ**
- Molecules still grow: 1007 by 14% (lit) and 11% (dark) within the judged half, the others by 0–4%.
- In all but 1115 the atoms slowly gather into denser clumps, and the large molecules with them (`atoms.json`; the power at 40–80 σ rises from about 4 to between 6 and 18). Lit and dark do it about equally; 1095 a third more when lit, which is below the bar. This looks like ordinary condensation.

**How far this goes:** four chemistries picked from small worlds, one seed, 3000 τ, exact copies of molecules of 8 or more atoms, spec v0.6. The verdict is about patterns and copies, not about worlds at rest.

**Prediction** (row 4): right.

**Reviews (two, Ember): agree with row 4.** docs/reviews/2026-12-26-exp-025-result.md. Six snapshots and the spot search were also recomputed with separate code: identical, the direct wave sums within 1%.
