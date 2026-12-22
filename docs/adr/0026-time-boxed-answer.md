# ADR-0026: A time-boxed answer on stored energy and organisation

- Date: 2026-12-21 · Status: **accepted** (process; no spec change; Ember: agree with changes, docs/reviews/2026-12-21-adr-0026.md)
- Trigger: the owner asked us to make sure we are on the right path, and to reach a result in a set amount of time through careful experimentation, not blind simulation.

## The question
**In drawn chemistry under spec v0.6, does stored energy build any organisation?**
This is the next rung. Energy reaches the whole world (exp-014), and 3 of 6 self-catalysed chemistries store some of it (exp-015). No organisation has been found so far (exp-012c, 013, 017), but the stock was always small.

## Two explanations, and what tells them apart
- **A. The stock is too small.** This is our working guess and it is **untested**. It predicts that something organises once the stock is several times larger.
- **B. Nothing ties stored bonds to place.** A stored bond pulls on its two atoms like any other bond; it only lasts longer. More of them would then just fill bonding slots. This predicts no organisation at any stock.

exp-019 separates them, if it reaches a large stock. The evidence so far (stored bonds do not gather, exp-017) fits both.

## Deadline
**A written answer by 2026-12-24 18:00**, whatever the outcome. At most 20 GPU hours from 2026-12-21 20:36.

| By | Step | What it settles |
|---|---|---|
| 12-22 12:00 | exp-018, density | Is crowding a lever on the stock? Prediction on record: no (stock ratios about 1.0, 1.3, 0.9, estimated from free partners in the start states). It also tests whether free partners explain the stock, which exp-019 relies on. Seed 2 only if a row needs it. |
| 12-22 22:00 | exp-019, free partners | Does a large stock occur in drawn chemistry, and does it organise? |
| 12-23 22:00 | **One** follow-up, at most 6 GPU hours, chosen by the table below | Confirms or closes the answer |
| 12-24 18:00 | Report | The answer, its limits, and what to do next |

## The follow-up is decided by the result

| After exp-019 | Follow-up |
|---|---|
| Organisation found and repeated | Confirm it in a larger world with a new seed, and describe what forms. |
| Large stock, no organisation | Default: the chemistry with the largest stock in a world with 4 times the atoms, both arms, to rule out that the world was too small. A strategy review may replace it with a better test or with none. |
| No large stock | None. Use the births and losses already recorded to say what limits the stock. |

## What counts as a result
- **Yes:** row 2 of exp-018 or exp-019, as preregistered and amended before any result, including the repeat on a second seed. Chains of stored bonds are reported but are not a "yes" by themselves.
- **No, within limits:** no row 2, in at least one chemistry with a large stock (≥ 300 per 10⁴ far atoms, exp-019 A1.1). The report states the stock, world size, run time, far zone (14.3σ from a vent centre), effective sample sizes and the smallest detectable effects.
  - For scale, exp-017 could detect changes of 0.4–0.8% in bonds per atom and 0.4–1.1% in bond energy per atom, but only 2.4–14% in molecule size.
- **Undecided:** no large stock was reached, or a check failed. It must give the reason and the one measurement that would settle it.

A "no" is about these chemistries, sizes and times. It is not a claim about the laws in general.

## Rules until the deadline
1. No run without a written prediction, and an action for each outcome.
2. No new law, constant or side question. New ideas go on a list for after the report.
3. A step that misses its time is cut down or dropped, not extended. The report says so.
4. Thresholds do not move after a result has been seen.

## Owner instruction, 2026-12-21 22:00: the laws are frozen at v0.6
The owner: "we do not steer evolution by creating more rules. we are simply seeing whether super complex emergent complexity can arise from relatively simple systems."
- No law is added to get a result, during this plan **or after it**. If complexity stops at some rung, that is the finding.
- What may vary: which drawn chemistry, the starting state, density, world size and run time.
- This narrows ADR-0005, which allowed a new law when an experiment showed it was needed. A new law now needs the owner's approval. Bug fixes do not.
- Said openly: v0.3 to v0.6 added four pieces of physics (excited states, kinetic locks, light, the catalysis cap) because energy was not carried or kept without them. Any report must state this.

## Consequences
- Larger worlds and day/night wait, unless the table selects them.
- The report feeds the Track B map, the publishable minimum in STRATEGY.

## Addendum 2026-12-22 (before any seed-2 result was read)
Seed 1 showed that row 2 can fire when stored bonds only take the place of ordinary ones. A "yes" therefore also needs an effect beyond the swap null (docs/reviews/2026-12-22-swap-null.md). This was added after seed 1 and makes a "yes" harder, so the report states both the preregistered row and this reading.

## Closed 2026-12-22
Answered two days early, with about 9.5 of 20 GPU hours: **no, within limits**, with one open lead (docs/reports/2026-12-22-stored-energy.md). The follow-up was exp-020 (row 3). What comes next is the owner's decision.
