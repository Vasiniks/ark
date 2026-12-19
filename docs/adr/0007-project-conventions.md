# ADR-0007: Memory, logging and progress conventions

- Date: 2026-12-18 · Status: accepted

## Decision
- `lab/LOG.md` is an append-only lab notebook; every session adds a dated entry.
- `handoffs/CURRENT.md` is rewritten at the end of every session; old versions go to `handoffs/archive/`.
- Every important decision is an ADR, indexed in `docs/DECISIONS.md`.
- Experiments are preregistered: `lab/experiments/exp-NNN-*/README.md` holds the hypothesis, measurements and pass/fail thresholds, committed before running.
- A master dashboard (`tools/dashboard/`, Python standard library only) serves progress on a local port: milestones, decisions, log, experiments, test status, simulation samples.
- Claude runs autonomously after the owner approved the master plan.
