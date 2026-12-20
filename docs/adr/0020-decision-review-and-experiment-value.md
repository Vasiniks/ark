# ADR-0020: Independent review of major decisions; value-of-information gate for experiments

- Date: 2026-12-19 · Status: accepted (process; no spec change)
- Trigger: the owner asked for more strategic, efficient choices, more thought in the processes, and "an Ember agent [to] check every major decision".

## Context
In one day we ran exp-004 through exp-009 on compartments. Each was preregistered and honest. But until now no step asked whether the compartment question was the bottleneck (see docs/STRATEGY.md). Our own reviews also share our framing. An outside check is cheap compared with an hours-long sweep in the wrong direction.

## Decision
1. **Major decisions** are:
   - accepting or rejecting an ADR;
   - any spec change;
   - preregistering an experiment (design, predictions, budget);
   - interpreting a headline result;
   - changing the ranked queue in docs/STRATEGY.md.

   Each gets an **Ember review** (subagent_type `ember`, effort high) before it is adopted.
   - **The reviewer gets** the evidence files (README, result.json, ADR, spec section), not our conclusion. It is asked to find the strongest objection and say whether it would change the decision.
   - **Its answer:** `agree` / `agree with changes` / `object`, with reasons.
   - **Where the review is kept:** in `docs/reviews/YYYY-MM-DD-<topic>.md`, linked from the ADR or README. One LOG line notes it.
   - **If the reviewer objects:** we either fix the decision, or record why we proceed anyway. Proceeding over an objection on a spec or law change is flagged in CURRENT.md for the owner.
   - Bug fixes, tooling and the dashboard are not major and need no review.
   - **Time limit:** a review that has not returned within 30 minutes does not block a reversible decision. We proceed, note "review pending" and revisit when it lands. A spec or law change always waits for its review.
   - **The reviewer's prompt always asks:**
     - (a) Is the claim supported, contradicted or untested by the evidence?
     - (b) What is the cheapest alternative explanation, and what would test it?
     - (c) Are there factual errors against the files?
     - (d) Would the answer change the decision?
2. **Experiment template** gains four required sections:
   - **Decision informed**;
   - **Outcome → action** table;
   - **Compute budget**;
   - **Pilot and stopping rule**.

   An experiment whose outcomes all lead to the same action is not run.
3. **Efficiency rules** (reanalyse before rerunning; keep CPU and GPU both busy; budgets over 4 h need a reason; park a route after 3 negative experiments without a new mechanism) live in docs/STRATEGY.md.

## Consequences
- Each decision takes a few minutes longer.
- Ember has made shallow citations before (docs/research reviewer notes). Its reviews are therefore of reasoning against our own files, not of the literature. Literature claims still need verification.
- First review: docs/reviews/2026-12-19-strategy.md (agree with changes). It added the density-normalised exp-010a, the prior-subgroup and reactions-off checks, and the 011a/011b split.
- Experiments already running (exp-009) keep their preregistration. Their decision still gets reviewed.
