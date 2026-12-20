# exp-NNN: title

- Preregistered: YYYY-MM-DD (commit before running) · Spec version: v0.x · Track: A (designed) | B (random)
- Ember review: docs/reviews/YYYY-MM-DD-exp-NNN.md (ADR-0020) — verdict

## Question
## Decision informed
Which ADR, queue item in docs/STRATEGY.md, or route this decides.
## Outcome → action
| Outcome | Action |
|---|---|
If every outcome gives the same action, do not run this experiment.
## Hypothesis
## Setup
Atoms, types, box, temperature, steps, seeds, chemistry (seed or designed table), driving. Reuse of saved runs first.
## Compute budget
Expected hours, and on what (CPU oracle / GPU engine). Over 4 h: say why it can't be smaller.
## Pilot and stopping rule
## Measurements
## Pass / fail thresholds
Every trigger needs a practical effect-size floor as well as a z threshold. Use SEs that are robust to autocorrelation: blocks longer than the observable's correlation time, or a stated estimate of that time (exp-010b D2).
## Deviations (added after running; never edit the sections above)
## Result
Link result.json and media.
