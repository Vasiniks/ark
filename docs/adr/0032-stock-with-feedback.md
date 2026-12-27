# ADR-0032: Similar molecules in the saved worlds, and ten hours on chemistries that have both a stock and feedback

- Date: 2026-12-27 · Status: **accepted** (process; no spec change; Ember: launch after changes, applied in docs/reviews/2026-12-27-exp-026-027-plan.md)
- Trigger: the owner, 2026-12-27: "continue, draft the paper when it's done, maybe new laws but then we lose out on emergence", then "try another 10 hour compute session".

## How we read the owner
- **No new laws now.** They are in doubt about them for a good reason: a law written to get organisation puts in by hand what should emerge. The laws stay frozen at v0.6.
- **Ten GPU hours** are approved. exp-025's limit still holds: no larger world, no more chemistries at a million atoms.
- **The paper is revised** with whatever comes out.

## Decision
1. **exp-026** (processor only): look for *similar* molecules in the saved large worlds. Every measure so far saw only exact copies; the paper calls that its most important blind spot, and one of its reviewers insisted on it.
2. **exp-027** (ten GPU hours): chemistries that hold many free partners **and** a storage bond that its own atoms catalyse. The paper says that this is where we would look first; none of the 120 chemistries has both. Of 10,000 new draws, 34 do, and all 34 are run. Two questions: does self-help make a stock larger or only faster, and does such a chemistry build anything?
3. **Then the paper is updated** and its numbers are traced again.

## Why this and not something else
| Option | Why not now |
|---|---|
| New laws | The owner's doubt above. |
| Larger or longer worlds of known chemistries | Tried (exp-020, 021, 024, 025). |
| 120 more random chemistries | Narrows a bound (at most 2.8% to about 1.4%) and does not touch the open question. |
| The same 34 without energy only | Every world here has its twin anyway. |

## Is picking from 10,000 draws still "drawn, not tuned" (law 7)?
Yes, but it has to be said. No constant is set; the chemistries come from the same distribution. But they are **selected** for two traits, so the result speaks about chemistries of this kind (about 1 in 300), never about random chemistry in general.

## The control that is made by hand
To see what self-help does, each chemistry also runs with two entries of its catalysis table set to zero. Such a table cannot be drawn. It is a labelled control, like the lock-off arm of exp-019, and is used only to compare with; law 7 is about claims of what random chemistry does, and none rests on it.

## What the review changed (docs/reviews/2026-12-27-exp-026-027-plan.md)
The first plan only asked whether these chemistries build something. The review called that a weak bet: by the laws, a stored bond makes no new catalyst. Working that out gave the sharper first question, whose answer matters either way.

## Rules
- **Time box:** both results by 2026-12-27 22:00; at most 10 GPU hours. A pause for the owner's use of the PC moves the date by its length.
  - **2026-12-27 12:35: broken.** Stage a ran for 11.7 hours, because nothing in the tool enforced the cap. No further GPU time is used for exp-027 unless the owner agrees.
- The outcome tables in the two READMEs decide what follows. No measure or threshold changes after launch.
- While `cs2.exe` runs, everything computing stops.

## Outcome (2026-12-27 14:38)
- **exp-026: row 4.** Similar molecules are not favoured by energy. Review: agree.
- **exp-027, stage a: question 1 unclear, question 2 row 4.** 30 of 34 chemistries. Self-help fills a stock faster; it was also larger, but less and less so. Nothing is built. Review: agree. Stage b was not run.
- **The paper** holds both. Review: accept after changes, made.
- **Open:** a short test that switches self-help off in filled worlds. It needs the owner's yes and its own plan.
