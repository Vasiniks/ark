# ARK — agent instructions

ARK is an artificial chemistry in continuous 2D space. The research question: how far up the ladder (chemistry → compartments → metabolism → heredity → evolution → multicellularity) can a small, fixed set of abstract physical laws go, with **nothing biological programmed in**?

Read first, every session: `handoffs/CURRENT.md`, then `docs/MASTER_PLAN.md` if you need the big picture.

## The laws of the project (never break these)

1. **No predefined organisms.** No `Cell`, `Membrane`, `Organism`, `Genome` types in simulation code.
2. **No predefined biological behavior.** No reproduction, metabolism, movement or growth rules.
3. **No free matter or energy.** Atoms are conserved exactly. Every energy change is booked in the ledger. Every reaction obeys detailed balance.
4. **Continuous 2D space** on a periodic torus.
5. **Minimal laws, complexity from combinatorics.** A law is added only when an experiment shows it is needed (ADR-0005), and the addition gets its own ADR.
6. **Observation never feeds back.** Code under `observe/` may read simulation state, never write it.
7. **Chemistry constants are drawn, not tuned** (ADR-0004). Hand-designed chemistries are allowed only for labelled existence proofs ("Track A").

## Ownership and autonomy

The owner approves the master plan; Claude runs the project autonomously. **Every important decision gets an ADR** in `docs/adr/` and a line in `docs/DECISIONS.md`. Stop and ask only for things that are outward-facing or hard to reverse and aren't covered by the plan.

## Model routing for subagents

- UI (viewer, dashboards, report pages): `model: fable`, effort high. Keep it plain; no mobile checks.
- Coding (oracle, engine, tests): `model: opus`, effort high.
- Research, lookups, simple tasks: `subagent_type: ember`, effort high.
- Summarize every agent report into `docs/research/` and note it in `lab/LOG.md`.

## Repo map

```
CLAUDE.md              this file
docs/MASTER_PLAN.md    the approved plan
docs/DECISIONS.md      index of all decisions (one line each → ADR)
docs/adr/              decision records NNNN-title.md
docs/spec/             the laws, versioned (spec-v0.1.md …)
docs/research/         agent reports, related-work.md
lab/LOG.md             append-only lab notebook
lab/experiments/       exp-NNN/ — hypothesis written BEFORE running
handoffs/CURRENT.md    current state; rewrite at the end of every session
handoffs/archive/      old handoffs, dated
oracle/                Python reference simulation (CPU, exact, small) — from M2
engine/                Rust + wgpu engine (Metal now, Vulkan/RTX 5070 later) — from M4
viewer/                visualization — later
runs/                  simulation outputs (git-ignored)
```

## Conventions

- **Session end ritual:** append to `lab/LOG.md`, rewrite `handoffs/CURRENT.md` (archive the old one), commit, push.
- **Strategy and review (ADR-0020):**
  - Keep `docs/STRATEGY.md` current: diagnosis, plus the next experiments ranked by value of information per compute hour.
  - Every major decision gets an independent Ember review before adoption, filed in `docs/reviews/`. Major means accepting or rejecting an ADR, a spec change, a preregistration, a headline interpretation, or a queue change.
  - Give the reviewer the evidence files, not the conclusion.
- **Efficiency:**
  - Reanalyse saved runs before rerunning.
  - Pilot before a sweep.
  - Keep the CPU oracle and the GPU engine both busy.
  - Budgets over 4 h need a reason.
  - Don't run an experiment whose every outcome leads to the same action.
- **Experiments:** create `lab/experiments/exp-NNN-name/README.md` from the template *before* any run; commit it; then run. Never edit the hypothesis afterwards — add a "deviations" section instead. Keep negative results.
- **Reproducibility:** a run is fully identified by spec version + chemistry seed + run seed + git commit. RNG is counter-based (Philox) keyed by (seed, step, atom id). No floating-point atomics in reductions.
- **Spec changes** bump the spec version and get an ADR. Code cites the spec section it implements.
- **Tests:** invariant tests (atom conservation, energy ledger closure, detailed balance, determinism) must pass before any experiment result is believed.
- Dev machine: M2 Pro, 16 GB unified memory, Metal. Keep GPU code behind one backend boundary so the RTX 5070 can be added via Vulkan later.
- Dates are absolute (YYYY-MM-DD). Commit messages say what and why.
