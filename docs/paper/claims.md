# Where every number in the paper comes from

Written by `docs/paper/claims.py`, which checks all of this again and fails if something does not match.

- **Recomputed:** the script reads the result file, computes the number and finds it in the paper.
- **Quoted:** the number exists in the repository only as text. The script checks that the source still says it.

| Section | What the paper says | Source | How |
|---|---|---|---|
| abstract | energy was turned over in all 120 random chemistries we tried | lab/experiments/exp-003-chemistry-map-pilot/result.json | recomputed |
| abstract | did not make large molecules repeat in any of the 104 chemistries, out of 120, that could be judged, which leaves room for at most about 2.8% that do | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| abstract | it reached less than one atom diameter beyond the hot spots | lab/experiments/exp-010b-drive-reach-direct/result.json | recomputed |
| abstract | carried about ten diameters | lab/experiments/exp-012c-carrier-trackB/result.json | recomputed |
| abstract | of which, in the best chemistries, most are still there a hundred time units later | lab/experiments/exp-019-free-partners/result.json | recomputed |
| abstract | energy did not favour them either | lab/experiments/exp-026-similar-molecules/result.json | recomputed |
| abstract | The loop filled the store faster, but again we found nothing built, though fewer than half of these chemistries made enough large molecules | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| abstract | runs eleven times longer than before | docs/DECISIONS.md | quoted |
| abstract | two-dimensional | docs/spec/spec-v0.6.md | quoted |
| 3.1 | valence, from 1 to 4 | docs/spec/spec-v0.6.md | quoted |
| 3.1 | A chemistry has 3 to 8 types | docs/spec/spec-v0.6.md | quoted |
| 3.1 | from −4 to +4 k_BT₀ | docs/spec/spec-v0.6.md | quoted |
| 3.1 | seeds, 1001 to 1120 for the main set | lab/experiments/exp-022-breadth/README.md | quoted |
| 3.4 | can hold 3 to 7 k_BT₀ | docs/spec/spec-v0.6.md | quoted |
| 3.4 | About 10% of the pairs of types | docs/spec/spec-v0.6.md | quoted |
| 3.4 | On 2026-12-21 the laws were frozen | docs/DECISIONS.md | quoted |
| 3.4 | Light had failed the test that we had set for it by itself (3 of 6 chemistries that store; it was 1) | lab/experiments/exp-014-light-trackB/README.md | quoted |
| 3.4 | was raised, after an estimate and before any run with vents under that law | docs/adr/0022-excited-state-carrier.md | quoted |
| 3.5 | number of far stored bonds per 10⁴ far atoms | lab/experiments/exp-019-free-partners/README.md | quoted |
| 3.5 | at least 4.7 σ from a vent's edge, about 90% of the area | lab/experiments/exp-018-density/README.md | quoted |
| 3.5 | changed one of three quantities by at least 2% with z ≥ 3.8 | lab/experiments/exp-018-density/README.md | quoted |
| 3.5 | at least 1.5 times as often as chance | lab/experiments/exp-018-density/README.md | quoted |
| 3.5 | at least 8 atoms are the same kind | lab/experiments/exp-022-breadth/README.md | quoted |
| 3.6 | in one chemistry, over 16 worlds on each side. Eight of nine quantities agreed within limits set in advance | lab/experiments/exp-023b-check-1095/result.json | recomputed |
| 3.6 | (Apple M2 Pro) | docs/adr/0029-second-machine.md | quoted |
| 3.6 | (Nvidia RTX 5070) | docs/adr/0029-second-machine.md | quoted |
| 3.6 | after 33,000 τ with energy (left) | lab/experiments/exp-024-open-lead/README.md | quoted |
| 3.6 | 44 σ wide, from worlds of 90,000 atoms | lab/experiments/exp-024-open-lead/README.md | quoted |
| 4 | Each of the 35 experiments has a file | lab/experiments/exp-* | recomputed |
| 4 | In all 35 the plan was committed to the repository before the result | git log | recomputed |
| 4 | for 700 τ under the first laws or, in the first test of longer times, for 3000 τ in a lit world | lab/experiments/exp-024-open-lead/README.md | quoted |
| 4 | So the twin is a world that runs down | lab/experiments/exp-021-longer/README.md | quoted |
| 5.1 | Six of seven checks of this passed | lab/experiments/exp-001-dead-universe/result.json | recomputed |
| 5.1 | failed in 1 of 153 tests | docs/adr/0013-m2-gate.md | quoted |
| 5.1 | 168,240 checks of atoms, bonds and energy found no violation | lab/experiments/exp-003-chemistry-map-pilot/README.md | quoted |
| 5.2 | In the first survey of 120 random chemistries | lab/experiments/exp-003-chemistry-map-pilot/result.json | recomputed |
| 5.2 | raised the production of entropy in 120 of 120 chemistries, by 45 to 453 k_B per τ | lab/experiments/exp-003-chemistry-map-pilot/result.json | recomputed |
| 5.2 | Twelve chemistries stayed a gas and 108 formed clusters, with vents and without, and not one changed its class | lab/experiments/exp-003-chemistry-map-pilot/result.json | recomputed |
| 5.2 | In 12 chemistries the median reach was 0.81 σ (95% interval 0.72 to 0.95) | lab/experiments/exp-010b-drive-reach-direct/result.json | recomputed |
| 5.2 | diamonds and bars are medians with 95% intervals | lab/experiments/exp-012c-carrier-trackB/README.md | quoted |
| 5.2 | In about half the chemistries at least one measure of organisation shifted | lab/experiments/exp-003-chemistry-map-pilot/README.md | quoted |
| 5.2 | the molecules were mostly smaller | lab/experiments/exp-003-chemistry-map-pilot/README.md | quoted |
| 5.3 | This part reached 7.1 σ (6.4 to 7.8) | lab/experiments/exp-012b-carrier-trackA/result_components.json | recomputed |
| 5.3 | the reach of all energy together, stayed at 0.65 σ | lab/experiments/exp-012b-carrier-trackA/result.json | recomputed |
| 5.3 | In eight random chemistries the reach was 9.8 σ (8.5 to 11.0) | lab/experiments/exp-012c-carrier-trackB/result.json | recomputed |
| 5.3 | None of them was better organised for it | lab/experiments/exp-012c-carrier-trackB/result.json | recomputed |
| 5.3 | in the worst case a change of 13% would have been missed | lab/experiments/exp-012c-carrier-trackB/README.md | quoted |
| 5.3 | in runs of about 5000 τ | lab/experiments/exp-012c-carrier-trackB/README.md | quoted |
| 5.4 | 81% of the locked bonds far from the vent were still there 100 τ later | lab/experiments/exp-012e-storage-trackA/result.json | recomputed |
| 5.4 | the same law stored nothing, in 0 of 6 | lab/experiments/exp-013-storage-trackB/result.json | recomputed |
| 5.4 | With light everywhere, 1 of 6 chemistries stored | lab/experiments/exp-014-light-trackB/result.json | recomputed |
| 5.4 | 3 of 6 chemistries of this kind stored, and all three did so again with a second seed | lab/experiments/exp-015-catalysis-cap/result.json | recomputed |
| 5.4 | With the cap but without light, none of these three did | lab/experiments/exp-016-nolight-gate/result.json | recomputed |
| 5.4 | a property of about 5% of the chemistries drawn | docs/spec/spec-v0.6.md | quoted |
| 5.4 | in worlds of 10⁴ atoms, under four versions of the laws | lab/experiments/exp-014-light-trackB/README.md | quoted |
| 5.4 | two more missed the bar narrowly | lab/experiments/exp-014-light-trackB/README.md | quoted |
| 5.5 | The stocks of these three chemistries were small, 19 to 47 stored bonds per 10⁴ far atoms | lab/experiments/exp-018-density/result.json | recomputed |
| 5.5 | at twice the usual density the stock was 0.56, 0.77 and 1.18 times as large | lab/experiments/exp-018-density/result.json | recomputed |
| 5.5 | at half of it 1.14, 0.83 and 0.80 times | lab/experiments/exp-018-density/result.json | recomputed |
| 5.5 | In a world four times as large, chemistry 1095 held nearly the same stock per atom, 1053 and 1033 on two seeds | lab/experiments/exp-020-larger-world/result.json | recomputed |
| 5.5 | / 1115 / 1572 / 1566 / 87% / | lab/experiments/exp-019-free-partners/result.json | recomputed |
| 5.5 | / 1095 / 1073 / 1079 / 86% / | lab/experiments/exp-019-free-partners/result.json | recomputed |
| 5.5 | / 1103 / 383 / 411 / 75% / | lab/experiments/exp-019-free-partners/result.json | recomputed |
| 5.5 | at half the usual density, molecules were 12% and 15% *smaller* with the lock | lab/experiments/exp-018-density/result.json | recomputed |
| 5.5 | In chemistry 1102, bonds held 6.4% and 7.8% more energy per atom | lab/experiments/exp-019-free-partners/result.json | recomputed |
| 5.5 | By the rule as we had written it, the answer would have been yes | docs/reports/2026-12-22-stored-energy.md | quoted |
| 5.5 | what is left of it does not pass our bar | docs/reviews/2026-12-22-swap-null.md | quoted |
| 5.5 | more than a thousand stored bonds per 10⁴ far atoms | lab/experiments/exp-019-free-partners/README.md | quoted |
| 5.5 | Stock per 10⁴ far atoms, first seed / Second seed / Still there after 100 τ | lab/experiments/exp-019-free-partners/README.md | quoted |
| 5.5 | by 3.5% ± 1.3% over four pairs of worlds (7.7% ± 1.1% with the stored bonds counted in, of which 2 to 3 points come from a flaw | lab/experiments/exp-020-larger-world/README.md | quoted |
| 5.6 | the median pocket lasted 5 τ, the time between two pictures, and there were as many without energy | lab/experiments/exp-004-first-compartment/result.json | recomputed |
| 5.6 | in 48 random chemistries, at most 3 had a ring that lasted 100 τ, against the 20% that we had asked for | lab/experiments/exp-009-prior-bond-scale/result.json | recomputed |
| 5.6 | Even with the attraction between atoms doubled, it opened within 15 τ | lab/experiments/exp-007c-attraction-strength/README.md | quoted |
| 5.7 | by 29.5% and 8.2%, and those of the twins had not | lab/experiments/exp-021-longer/result.json | recomputed |
| 5.7 | Now both lit worlds passed the rule for growth, by 14.1% and 23.2% | lab/experiments/exp-024-open-lead/result.json | recomputed |
| 5.7 | the twins grew as well, by 18.1% and 23.2% | lab/experiments/exp-024-open-lead/result.json | recomputed |
| 5.7 | No measure passed our rule for growth | lab/experiments/exp-021-longer/result.json | recomputed |
| 5.7 | were continued to 33,000 τ, eleven times | lab/experiments/exp-021-longer/README.md | quoted |
| 5.7 | in worlds nine times larger | lab/experiments/exp-024-open-lead/README.md | quoted |
| 5.8 | We ran all 120 random chemistries under the final laws | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | In 28 chemistries molecules repeated enough to need a twin | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | The median ratio of lit to dark was 0.97 and the highest 1.14 | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | In four chemistries energy lowered the repeats by a fifth or more; in none did it raise them that much | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | Of the 120, 16 made too few large molecules to judge | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | For the other 104, finding none means that up to about 2.8% of such chemistries could still do it (one-sided 95% limit) | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | without, in 28 chemistries. | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | for the 28 chemistries in which they are common enough to compare | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | None passed (Figure 4) | lab/experiments/exp-022-breadth/result-s1.json | recomputed |
| 5.8 | (z ≥ 5) | lab/experiments/exp-022-breadth/README.md | quoted |
| 5.8 | this size and runs of 1500 τ | lab/experiments/exp-022-breadth/README.md | quoted |
| 5.8 | in worlds of 90,000 atoms, averaged over four spans | lab/experiments/exp-024-open-lead/README.md | quoted |
| 5.9 | / 1095 / 0.99 / 0.96 / 0.98 / | lab/experiments/exp-025-larger-worlds/result.json | recomputed |
| 5.9 | / 1007 / 1.08 / 1.23 / 1.22 / | lab/experiments/exp-025-larger-worlds/result.json | recomputed |
| 5.9 | / 1016 / 1.01 / 1.09 / 1.10 / | lab/experiments/exp-025-larger-worlds/result.json | recomputed |
| 5.9 | / 1115 / 0.75 / | lab/experiments/exp-025-larger-worlds/result.json | recomputed |
| 5.9 | per atom matched those of the small worlds within 2% | lab/experiments/exp-025-larger-worlds/compare.json | recomputed |
| 5.9 | are found at least 19 times in 20 | lab/experiments/exp-025-larger-worlds/spots.json | recomputed |
| 5.9 | Nothing passed. In the two | lab/experiments/exp-025-larger-worlds/result.json | recomputed |
| 5.9 | a million atoms, 1581 σ wide, for 3000 τ | docs/reports/2026-12-26-larger-worlds.md | quoted |
| 5.9 | distances of 40 σ and more | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 5.9 | the pass mark was 1.5 | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 5.9 | the pass mark was 2, and twice the value of the twin | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 5.9 | In 1095 the clumping of the atoms was about a third stronger with energy | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 5.9 | In 1016 some common molecules lie slightly closer together than chance | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 5.10 | Relatives were rarer with energy, 0.31 to 0.94 times as common as in the twin | lab/experiments/exp-026-similar-molecules/result.json | recomputed |
| 5.10 | near each other about as often as chance has it, 0.94 to 1.17 times | lab/experiments/exp-026-similar-molecules/result.json | recomputed |
| 5.10 | relatives are 1.21 times as common as random placement makes them | lab/experiments/exp-026-similar-molecules/result.json | recomputed |
| 5.10 | at least 60% of all the pieces of both | lab/experiments/exp-026-similar-molecules/README.md | quoted |
| 5.10 | where we had asked for 1.5 | lab/experiments/exp-026-similar-molecules/README.md | quoted |
| 5.11 | drew 10,000 new chemistries from the same distribution and selected the 34 that have both, about 1 in 300 | lab/experiments/exp-027-stock-and-feedback/screen.json | recomputed |
| 5.11 | In 21 of the 30 the stock was 300 or more per 10⁴ far atoms | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | We ran 30 of them; the time | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | could be judged in 12 of the 30 only | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | stored bonds lay together 1.31 times as often as under random placement | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | was there after 75 τ instead of 300 τ (medians) | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | by a factor of 1.21 (95% interval 1.04 to 1.23, 27 chemistries) | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | from 2.39 in the first 500 τ to 1.14 in the last 500 τ | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 5.11 | Swaps were about 10% of the losses | lab/experiments/exp-027-stock-and-feedback/routes.json | recomputed |
| 5.11 | In the three with large stocks, the atoms of the locked bond do not catalyse it strongly | lab/experiments/exp-019-free-partners/README.md | quoted |
| 5.11 | among the 26 of our random chemistries that have a pair able to store, none combines many free partners with strong self-catalysis | docs/reports/2026-12-22-stored-energy.md | quoted |
| 5.11 | in worlds of 10⁴ atoms for 2000 τ, in three versions | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 5.11 | where 1.5 was needed | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 5.11 | speeds that up less | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 5.11 | at least half the greatest possible strength | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 5.11 | an estimate of free partners of at least 300, where the three chemistries of Table 2 have 206 to 1583 | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 5.11 | with a stock of at least 100 in one of the two versions | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 5.11 | the gain by this route cannot be much larger than 10% | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 6 | in the 12 of Section 5.11 that could be judged | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 6 | changes below 14% could have been missed in one of the three | lab/experiments/exp-017-organisation-seed2/result.json | recomputed |
| 6 | a change of about 1% in bonds or bond energy per atom | lab/experiments/exp-017-organisation-seed2/README.md | quoted |
| 6 | (z ≥ 6) in every pair | lab/experiments/exp-022-breadth/README.md | quoted |
| 6 | from a little over 2 to 4 times chance | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 6 | above 160 σ, waves stronger than 7% to 32% | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 6 | At 40 to 80 σ only strong ones, of 23% or more | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 6 | if they were 2% of the large molecules in 1095, 10% to 15% in 1007 and 30% in 1016 | lab/experiments/exp-026-similar-molecules/README.md | quoted |
| 6 | from about 6 to 12 relatives in one place | lab/experiments/exp-026-similar-molecules/README.md | quoted |
| 6 | only if it was 15% to 40% of the large molecules, and in 1016 not at all | lab/experiments/exp-026-similar-molecules/README.md | quoted |
| 6 | copies of molecules of at least 8 atoms. Similar ones | lab/experiments/exp-025-larger-worlds/README.md | quoted |
| 7 | Four of the 34 and a planned repeat | lab/experiments/exp-027-stock-and-feedback/screen.json | recomputed |
| 7 | a stock 1.23 times as large, 1.06 to 1.23) | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 7 | by 4.3% in one test chemistry and 17.0% in another | lab/experiments/exp-002b-dt-invariance/result.json | recomputed |
| 7 | may depend on the time step by up to 20% | lab/experiments/exp-002b-dt-invariance/README.md | quoted |
| 7 | exceeded, by 1.7 hours, in which the last 6 of the 30 were finished. The 24 finished in time | lab/experiments/exp-027-stock-and-feedback/README.md | quoted |
| 8 | and at 30 selected from it | lab/experiments/exp-027-stock-and-feedback/result-a.json | recomputed |
| 8 | looked at 120 chemistries in one distribution | lab/experiments/exp-022-breadth/README.md | quoted |
| 8 | for up to 33,000 τ | lab/experiments/exp-024-open-lead/README.md | quoted |
