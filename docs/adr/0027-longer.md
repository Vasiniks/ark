# ADR-0027: Longer: does more time change the answer?

- Date: 2026-12-22 · Status: **accepted** (process; no spec change; Ember: agree with changes, answered in the exp-021 README)
- Trigger: after the written answer (ADR-0026) the owner chose to go longer, now, with full autonomy for at least 24 hours.

## Decision
Continue saved worlds to **33,000 τ, 11 times longer than any v0.6 run so far** (exp-021), on the M2 Pro, and compare each with a **dark twin**: the same state and laws, with every heat and light source at background temperature.

## Why time could matter
- In the saved runs the largest molecule was still growing when they stopped: from 142 to 185 atoms and from 161 to 216 in chemistry 1007, and from about 46 to 60 in 1095.
- It also grows without locks (150 to 192 and 154 to 196 in 1007). So growth alone may be slow settling. Only a dark twin can tell settling from building.

## Rules
1. The laws stay frozen at v0.6 (owner). Only run time and the sources change.
2. **Time box:** result by 2026-12-23 12:00, at most 16 GPU hours.
3. Predictions and an action for each outcome are committed before the first run. Thresholds do not move afterwards.
4. **What may follow in the same autonomy window** is fixed by exp-021's table. It gets its own preregistration and review.
