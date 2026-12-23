# ADR-0028: Breadth: 120 random chemistries under the frozen laws

- Date: 2026-12-23 · Status: **accepted** (process; no spec change; Ember: agree with changes, answered in the exp-022 README)
- Trigger: exp-021 ended in row 4 (no growth that passes the rule after 33,000 τ). Its table, fixed before the runs, sends us to breadth.

## Decision
Run all 120 random chemistries with saved start states under v0.6 (exp-022) and ask whether energy flow makes any of them repeat its large molecules. Dark twins only where they can decide. Candidates are confirmed with a second seed and twice the time.

## Why this and not more time
- Two chemistries were run 11 times longer. Repeats stayed near zero in both, lit and dark.
- Molecule size in 1007 came close to the bar for "lit builds". Extending those worlds now, after seeing the data, would be chasing a threshold. It stays an open lead and is reported as one.
- Every v0.6 run so far used 13 chemistries picked for storage. The other 107 have not been tried with light and locks.

## Rules
1. Laws stay frozen at v0.6 (owner). Only the drawn chemistry changes, plus the sources in the dark twins.
2. **Time box:** result within 30 h of launch, i.e. by 2026-12-24 14:00.
3. The outcome table in the exp-022 README decides what follows. If nothing is found, we write the answer; no law is added, and what comes next is the owner's decision.
