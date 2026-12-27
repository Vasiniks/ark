# ADR-0031: Draft the paper in the repo

- Date: 2026-12-26 · Status: **accepted, closed 2026-12-26** (process; no spec change; Ember: agree with changes, applied in docs/reviews/2026-12-26-report-and-paper-plan.md)
- Trigger: exp-025 ended in row 4. Under the frozen laws, more time, more chemistries, density and world size have each been tried. The owner is away and gave full autonomy; new laws and anything sent outside the repo wait for them.

## Decision
Write a full draft of a paper about what the project has shown so far, in `docs/paper/`. Nothing is submitted, posted or sent to anyone. The owner did not choose the paper on 2026-12-25; a draft in the repo costs no GPU time and can be dropped without loss, so it does not take the choice away from them.

## Why this and not something else
| Option | Why not now |
|---|---|
| Still larger or longer worlds | exp-025's table rules it out without the owner. |
| More chemistries | 120 were tried at 10⁴ atoms (exp-022). More would narrow a bound, not change the answer. |
| Repeat exp-025 with a better copy rule | The saved snapshots already answered that question. |
| Settle the last open lead (1095's molecules are a little smaller than the same bonds placed at random, exp-020) | It compares worlds with and without locks. The saved million-atom worlds all have locks, so it needs new runs. Either result leaves the answer as it is: smaller molecules are not something being built. The draft reports it as open. |
| New measures on the saved million-atom worlds (similar molecules instead of exact copies, shapes) | Possible without the GPU, but a measure thought up after a "no" needs its own plan, and a hit needs new worlds. Offered to the owner. |
| New laws | Need the owner's word. |
| Wait | The answer is spread over some 30 experiments. Writing it down in one place is needed for any of the owner's choices. |

## What the draft must do
1. **Say what was found:** how far random chemistry gets under strict energy accounting (captured, carried, stored) and where it stops.
2. **Back every number** with a file in this repo. `docs/paper/claims.md` lists each claim, its number and its source; a script checks the numbers against the result files where they exist.
3. **Say what was put in by hand:** the four additions of laws v0.3 to v0.6, the hand-made existence proofs (Track A), the chemistries that were picked, and every plan that had a flaw.
4. **Not claim** that such laws can never lead further, nor anything from entropy production on the PC (ADR-0029).
5. **Compare with the literature honestly,** each reference checked at its source.

## Rules
- **Time box:** a reviewed draft by 2026-12-27 18:00. No GPU runs. At most 2 hours of CPU for figures from saved results.
- While the owner's game runs, computing pauses and writing goes on; the deadline does not move.
- This is writing, not an experiment, so the rule against runs whose every outcome leads to the same action does not apply. The draft is reviewed under ADR-0020 like any headline claim.
- Raw data up to exp-022 exists only on the Mac, so figures use the result files in the repo.

| Outcome | Action |
|---|---|
| A number cannot be traced or does not match its source | Correct it where it stands, log it, and check what else used it. |
| A claim needs a run that was never made | Drop or weaken the claim. List the run for the owner; do not start it. |
| The review finds a wrong claim or number | Correct it and have the changed parts checked again. |
| The draft is complete and an independent review agrees | Stop. The owner decides about submitting, changing or dropping it. |
| The deadline passes first | Commit what exists, marked unfinished, with a list of what is missing. |

**Prediction:** most numbers trace; a few in older texts will not match their files exactly.

## Outcome (2026-12-26 23:19)
**Row 4: the draft is complete and both reviews agree** (docs/reviews/2026-12-26-paper-draft.md). Work on it stops; submitting, changing or dropping it is the owner's decision.
- The prediction was wrong in part: every number traced, and none in the older texts was off. What needed correcting was wording, and four things the draft had left out.
- To do before submitting: decide on authors and on how the AI's part is stated; have a person check it; read six cited works in full (docs/research/2026-12-26-paper-references.md).
