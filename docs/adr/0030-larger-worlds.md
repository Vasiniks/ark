# ADR-0030: Settle the open lead and go to much larger worlds, under the frozen laws

- Date: 2026-12-25 · Status: **accepted** (process; no spec change; Ember: agree with changes, answered in docs/reviews/2026-12-25-larger-worlds.md)
- Trigger: the owner chose two of the four open routes on 2026-12-25: settle the open lead (chemistry 1007), and much larger worlds. The paper and new laws were not chosen now.

## Decision
1. **exp-024** asks the open lead again: does 1007 keep building larger molecules while it is lit? New worlds, nine times larger, two new seeds, the same length and the same rule as exp-021.
2. **exp-025** runs four chemistries in worlds of a million atoms, lit and dark, and looks for what a small world cannot show: patterns larger than the old worlds, and local groups of copies.
3. **Vents keep their spacing.** The engine took at most 16 vents; 10⁶ atoms need 400. It now finds vents through a lookup grid. This changes no law: every result is bit-identical to looping over all vents (test `vent_grid_matches_loop`), and worlds with up to 16 vents still run the old code path.

## Why a larger world instead of more small ones for the lead
In exp-021 two worlds with the same settings differed as much as lit and dark did. Molecule size there hangs on a few very large molecules. A world of 9 × 10⁴ atoms averages over nine times as many of them, and it also shows whether the box limited the largest one. Extending the four old worlds would be chasing a threshold (ADR-0028), so all worlds here are new.

## Rules
1. Laws stay frozen at v0.6 (owner). Only chemistry (already drawn), start state, world size, run time and sources-off vary.
2. Nothing here starts before the PC is accepted (ADR-0029).
3. **Time box:** both results by 2026-12-27 02:00, at most 24 GPU hours; a pause for the owner's own use of the PC moves the date by its length. (Set before any run, from the measured speeds: about 11 h and 10 h, one world at a time. The reviewed draft said 2026-12-26 20:00 and 22 hours; the second check of the PC, exp-023b, took the evening.) This is over the 4 h guideline because the owner asked for exactly these two, and both need size and length at once.
4. The outcome tables in the two READMEs decide what follows. No new chemistry, seed or measure is added to rescue a result.
