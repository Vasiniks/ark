# exp-027: What does a storage bond gain from helping to make itself, and does it build anything?

- **Preregistered:** 2026-12-27, committed before any run beyond the smoke. **Decision:** ADR-0032.
- **Spec:** v0.6. No law or constant changes. **Track:** B, selected; one arm is a hand-made control (see Setup). **Machine:** the PC only (RTX 5070).

## Questions
Chemistries with large stocks of stored energy built nothing (exp-019). Chemistries whose storage bond is catalysed by its own atoms built nothing either, but their stocks were small (exp-017). No chemistry so far had both.
1. **What does self-help do to a stock?** Does it make it larger, or only faster to fill?
2. **Does a chemistry with both build something** that its twin without energy does not?

## Chemistries
`screen.py` draws seeds 2001–12000 from the usual distribution and keeps those with a storage pair (exp-013's rule) that
- is catalysed by its own atoms, λ_self ≥ 1.5 (exp-015's rule), and
- has many free partners, estimated meet ≥ 300 (exp-019's measure; its three large stocks had 206, 856 and 1583).

| Drawn | Can store | Self-catalysed | Many free partners | Both |
|---|---|---|---|---|
| 10,000 | 2734 | 596 | 160 | **34** |

**All 34 are run.** Each has exactly one such pair. They are selected for these traits. Whatever comes out speaks about this kind, about 1 chemistry in 300, and says nothing about how common an effect is in random chemistry.

## Setup
Route as in exp-024: 700 τ under the v0.2.3 laws with hot vents, then v0.6. Density 0.4. Tool: `engine/tools/bigworld.py`.

| World | What it is |
|---|---|
| **lit** | v0.6 as specified |
| **dark** | the same start and laws, vents at T = 1 and T_L = 1 |
| **no self-help** | lit, but the two atom types of the storage pair do not catalyse *this* bond (two entries of the catalysis table set to 0). Everything else is the drawn chemistry. A labelled control, like the lock-off arm of exp-019; never a finding by itself. |

| Stage | Worlds | Atoms | Length | Snapshots | Judged | GPU |
|---|---|---|---|---|---|---|
| a | all 34, three worlds each, seed 41 | 10⁴ | 2000 τ | 25 τ | last 1000 τ | about 7.3 h |
| b | up to four chemistries, lit and dark, seed 51 | 9 × 10⁴ | 3000 τ | 100 τ | last 1500 τ | about 2.3 h |

**Chosen for b:** first the chemistries that pass a measure in a, most passes first, then those with the largest stock. b is the repeat with a new seed, and in larger worlds.

## Why self-help may not help: the prediction from the laws
- A storage bond is loaded by an excited atom (barrier 10) and leaks by plain breaking (barrier 13). A catalyst lowers both by the same amount, so with one catalyst nearby both run up to 20 times faster and their balance stays where it was.
- With several catalysts nearby it gets worse. Loading listens to the best one only, leaking to their sum up to the cap of 3 (§6.3, §6.7). Then the bond leaks up to e^(3 − λ_self) times more, compared with loading.
- An atom catalyses whether it is bonded or not, so a stored bond makes no new catalyst. It only keeps two of them in one place.
- One way out is left: atoms held together meet the next partner more often. If that raises the stock, it shows up as a gain in our measure, and the reasoning above is incomplete.

**So: self-help fills the stock faster and does not make it larger.** If that is right, a storage bond that catalyses itself cannot be the start of anything under these laws, and we can say why.

## Question 1: measure and outcome
- **Stock:** far stored bonds of the self-catalysed pair per 10⁴ far atoms, minus the same in dark, mean of the last 1000 τ.
- **Gain** = stock in lit / stock with no self-help. Used: chemistries with a stock ≥ 100 in at least one of the two. The median over chemistries with a 95% bootstrap interval. With fewer than 5 such chemistries the outcome is *unclear*.
- **Speed:** time to reach half of the final stock, from snapshots every 25 τ.
- A world whose stock over the last 500 τ is more than 10% above its mean over the last 1000 τ is marked "still rising". If more than a quarter are, the gain is reported as unsettled.

| Outcome | Meaning |
|---|---|
| **No gain:** upper end of the interval below 1.1 | As predicted. Self-help is no feedback on the amount. |
| **Gain:** lower end above 1.1 | The reasoning above is wrong. Find out where before anything else is said. |
| **Unclear:** anything else | Report the interval. |

Predicted: median 0.7 to 1.0; faster with self-help in at least 80% of the chemistries.

## Question 2: the control, and the measures
**The same bonds at random.** Stored bonds join atoms. More bonds make larger molecules, and in a chemistry with few types equal chains appear by themselves. That is storage under another name. So each dark snapshot is also given lit's number of bonds of every type pair: surplus bonds are removed at random, missing ones are added at random between free atoms closer than 1.5 σ (if there is no room, 3 σ). Nothing moves. This is exp-019's swap null for the whole world. If more than 10% of the added bonds find no place, the control is marked "short" and a pass in that chemistry does not count.

| Measure | Passes if |
|---|---|
| **Size:** atoms in the molecule of an average bond | lit ≥ 1.15 × control |
| **Copies:** chance that two molecules of ≥ 8 atoms are the same kind | lit ≥ 0.005, ≥ 2 × dark, ≥ 2 × control |
| **Relatives:** the same for similar molecules (likeness ≥ 0.6, exp-026) | lit ≥ 0.02, ≥ 1.5 × dark, ≥ 1.5 × control |
| **Patches:** neighbouring stored bonds (< 2 σ) of *different* molecules, over the same number of bonds on randomly chosen atoms of the scarcer type (exp-019's C) | lit ≥ 1.5, ≥ 1.5 × control |
| b only: **Neighbours**, relatives closer than 20 σ over the number expected by chance | lit ≥ 1.25, ≥ 1.25 × dark and × control |
| b only: **Patterns**, exp-025's waves at 40–80, 80–160 and over 160 σ | exp-025's rule: lit ≥ 1.2, ≥ 1.5 × dark, z ≥ 3.5 |

- Every pass also needs **z ≥ 5** against dark and control (patterns: 3.5). z of the difference from ten blocks of 100 τ in a; from leaving out each of 25 regions in b.
- **Nothing to divide by:** if dark or the control has fewer than 3 equal (or related) pairs per snapshot, the factor counts as met there. Lit then needs at least 10 such pairs per snapshot, and its least value and z decide.
- Copies, relatives and neighbours need at least 30 large molecules in lit. With fewer the world is **not judged** for them. These are counted and reported.
- Reported, not deciding: number of large molecules, largest molecule, spots (exp-026) in b, drift, patches in the first 500 τ, when stocks are still filling and self-help could matter most.

| Row | Outcome (first match decides) | Action |
|---|---|---|
| 1 | A check fails | Stop, debug, rerun what it touched. |
| 2 | A chemistry passes the same measure in a and in b | **The first thing that energy builds here.** Not claimed before it also holds against a world with the lock off and in a separate piece of code. Then study what it is. |
| 3 | A pass in only one of a and b, or in b only, or two different measures | An open lead. Reported as such; its repeat needs its own plan. |
| 4 | No pass, and at least 5 chemistries hold a stock ≥ 300 | Stock and self-catalysis together do not build either, by these measures. With question 1 this answers the paper's open question for this kind. |
| 5 | No pass, and fewer than 5 hold a stock ≥ 300 | The kind we wanted hardly exists even among selected chemistries. Say what limits the stock. |

Predicted: row 4, with at least 10 of the 34 at 300 or more, and patches between 0.9 and 1.3 times the control.

## Stages and time
A stage starts only if the measured speed says that it ends inside ten GPU hours (smoke included). In a, chemistries run in seed order with their three worlds together, so a stop leaves an arbitrary subset.

## False alarms
34 × 4 tests in a and 4 × 8 in b. Factors of 1.15 to 2 with z ≥ 5 should almost never happen by chance, and row 2 needs a new seed. In exp-019 the control was off by up to 6%, always towards *smaller* lit molecules.

## Known limits
- Chemistries with many free atoms make few ordinary bonds, so many worlds may have fewer than 30 large molecules. There only size and patches are judged.
- 2000 and 3000 τ are short.
- One start state per chemistry and seed. The same run seed is used for the three worlds.
- "No self-help" also removes help that the two types give this bond from inside crowds that have nothing to do with storage.

## Smoke (2026-12-27 00:37 and 00:50, passed)
Chemistry 2032, 2 τ each: both sizes, lit, dark and no self-help. All checks pass, and 2 τ in one piece equals 1 + 1 τ bit for bit. The start states of lit and no self-help differ only in the two table entries. 3500 steps/s for one small world, 2700 for a large one, start-up included (long runs: 3390 for one large world, about 8700 in total for two small ones). No result was looked at.

## Deviations (added after launch; never edit the sections above)
- **2026-12-27 01:00, before any result was looked at:** the control does not copy lit's bond numbers snapshot by snapshot. Each dark snapshot gets the *average* change from dark to lit for every type pair, over the judged time. The dark world's own scatter stays, which z needs. The code was committed this way before the first world had finished (8ac6db7).
- **2026-12-27 12:35, before any result was looked at: the cap of ten GPU hours was broken.** Stage a had used ten hours at 10:53 and ran on until 12:34, when the owner's game stopped it: 11.7 hours. The cap was a rule on paper and nothing in the tool enforced it. The worlds ran at about 2400 steps/s each, two at a time, a little over half of the speed that the plan was made with. The cause is not known; other programs were using the PC.
  - **Done:** 30 of 34 chemistries, all three worlds each. 24 of them were complete at the cap, 6 after it. Missing: 10216, 10564, 10733, 11336, the last in seed order.
  - **Used:** all 30. They are the first 30 in seed order and nobody had seen a result. The outcome for the 24 inside the cap is reported next to it.
  - **Stage b is not started.** By the plan it may only start if it ends inside ten hours. More GPU time is the owner's decision. Without b, row 2 cannot be reached, and any pass is row 3.
- **Added after the result, deciding nothing:** `fade.py`, on how the gain changes with time, and `routes.py`, on how stored bonds are made and lost.
- **The "still rising" mark was too coarse.** It asks for the last 500 τ to be 10% above the mean of the last 1000 τ, which means growth of about 22% between the two halves. No world reached that, yet many were still filling (below).

## Result of stage a (2026-12-27 14:31; stage b was not run)
30 chemistries, 90 worlds, no check failed (`result-a.json`).

### Question 1, what self-help does to a stock: **unclear** by the rule
| | All 30 | The 24 inside the cap |
|---|---|---|
| Chemistries used (stock ≥ 100) | 27 | 21 |
| Stock with self-help / without, median [95%] | **1.21 [1.04, 1.23]** | 1.23 [1.06, 1.23] |
| Median time to half of the final stock, with / without | 75 / 300 τ | 75 / 300 τ |
| Faster with self-help | 26 of 27 | 21 of 21 |

- **Faster: yes,** about four times, as predicted.
- **Larger: the prediction (median 0.7 to 1.0) was wrong for these 2000 τ.** The interval lies above 1. It includes 1.1, so neither "gain" nor "no gain" applies.
- **The gain fades with time** (looked at afterwards):

| Time | Stock with / without self-help, median [95%] | Above 1 in |
|---|---|---|
| 0–500 τ | 2.39 [1.92, 2.68] | 27 of 27 |
| 500–1000 | 1.48 [1.18, 1.60] | 24 |
| 1000–1500 | 1.24 [1.07, 1.33] | 22 |
| 1500–2000 | 1.14 [1.03, 1.19] | 20 |

  - From 1000–1500 to 1500–2000 τ the stock with self-help stays level (0.99 [0.98, 1.01]). Without it, it still grows (1.07 [1.01, 1.12]), by more than 5% in 16 of 27. The ratio falls in 24 of 27.
  - This is what "faster, not larger" looks like when the slow worlds have not finished. **It is not shown.** The ratio may also settle a little above 1; in 5 chemistries it is still 1.25 or more.
- **The plan's reasoning had a gap: swaps** (found while checking the review, 2026-12-27 14:34).
  - The plan named loading and plain breaking. A stored bond can also be lost by a swap, a–b + c → a + b–c. Its barrier is lowered by the *average* of the help for the lost and the new bond (§6.3), and self-help acts on the lost one only, unless the new bond is of the same pair. So swaps can speed up less than loading, and then self-help does raise the stock.
  - Counted from the saved events (`routes.py`; whole worlds with their hot vents, all 2000 τ; made minus lost equals the change in bonds exactly in all 90 worlds). Medians over the 27 chemistries:

| Route by which a stored bond is lost | Share without self-help | Loss per bond, with / without |
|---|---|---|
| back into an excited atom | 0.50 | 1.68 |
| plain breaking | 0.44 | 1.59 |
| swap | 0.10 | 1.29 |

  - Swaps do speed up less, but they are a tenth of the losses. If everything else ran faster by one factor, they could keep the stock higher by at most 1 / (1 − 0.10), about 1.1. The last 200 τ show 1.11 [1.02, 1.20]. **So a small lasting gain is possible under these laws, and a large one is not expected.**
- **What would settle it:** take worlds that filled with self-help, switch it off, and run on. If self-help only sets the speed, the stock stays. That needs GPU time and its own plan.

### Question 2, does anything get built: **no pass, row 4**
- 21 of 30 chemistries hold a stock of 300 or more (5 were needed). Prediction (at least 10 of 34): right.
- **No chemistry passes any measure.** Against the same bonds at random, lit molecules are 0.94 to 1.06 times as large. The control found places for its bonds everywhere.
- **Copies and relatives could be judged in 12 of 30 only.** The other 18 have fewer than 30 large molecules, as feared in the limits. For them only size and patches speak.
- **Closest:** patches in 8821, 1.53 in lit and 1.17 in the control, so 1.31 times (1.5 needed), z 11. Its stored bonds sit closer together than chance, more so than in any other chemistry with a stock (others up to 1.10). Not a lead by the rule; written down because it is the only one.
- **Without stage b** there is no repeat and no larger world. Since nothing passed, there was nothing to repeat; whether larger worlds of this kind show more is open.

**How far this goes:** 30 chemistries selected for two traits, about 1 in 300; one start and one seed each; 10⁴ atoms; 2000 τ.
