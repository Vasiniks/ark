# Review: exp-024, exp-025, ADR-0030 and the vent grid (Ember, before launch)

- **Date:** 2026-12-25. **Verdict:** agree with changes.
- **Given:** both READMEs, ADR-0030 and 0028, the tool (`engine/tools/bigworld.py`), exp-021's plan, tool and result, and the engine diff. The reviewer read the code and recomputed exp-021's noise and the number of independent waves (150, 462 and 1836 in the three bands). It ran nothing on the GPU.

| Point | Answer |
|---|---|
| The exp-025 tool lists hits but does not name the outcome row, so copies and patterns could be mixed up | **Done.** `row_025` applies the table, first match first. The self-test now reaches every row of both tables. |
| The grid's 0.05 σ margin may be too small for 32-bit rounding in a wide box (it estimates 0.15 σ) | **The estimate is not right:** at 1581 σ, 32-bit positions are 0.00012 σ apart, and the lookup and the distance err by a few of these steps. The margin is over 100 times that, so it stays. **The gap in testing was real:** the grid had only been tested in small boxes. New test `vent_grid_matches_loop_large_box`: about 10⁶ atoms, 400 vents, grid against loop. |
| Bonds of one molecule must move together in the null for patterns | Checked by the reviewer, correct. No change. |
| Are exp-024's segments comparable with exp-021's? | Yes: 700 τ, then 3000 τ of v0.6, then p1 to p3. No change. |
| "Far zone" uses the centre of a molecule; the edge of a very large one can still reach a vent | Added to exp-025's known limits. |
| Noise at nine times the atoms | It gets 2.2% against the README's "about 2%". No change. |

Found while answering, by us: centres of large molecules are spread more evenly than at random, so a weak pattern in them would be missed. Added to exp-025's known limits before any run.
