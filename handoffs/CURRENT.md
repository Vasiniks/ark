# Current state — 2026-12-25: ARK runs on the PC; the open lead and larger worlds are next

> The PC is accepted: its engine agrees with the exact CPU reference (ADR-0029). Entropy production is still open there, so no result may rest on it. **exp-024 (the open lead) is running** since 2026-12-25 22:15, then exp-025 (larger worlds). Both are due by 2026-12-27 02:00.

## Read first
1. This file, then `CLAUDE.md`, then docs/reports/2026-12-24-longer-and-wider.md (the answer so far).
2. `docs/STRATEGY.md`, `docs/DECISIONS.md` and `docs/spec/spec-v0.6.md` when needed. `engine/README.md` covers the engine.

## Where the project stands
- **Question:** how far can a small, fixed set of physical laws go towards life, with nothing biological programmed in?
- **Answer so far:** worlds can capture, carry and store energy. No sign yet that energy builds anything: no lasting compartments, metabolism, heredity or evolution. Density, a 4 times larger world, 11 times more time and 120 random chemistries were each tried. This is evidence about these laws at this scale, not proof that they never can.
- **Laws are frozen at spec v0.6.** Versions 0.3 to 0.6 added four pieces of physics (excited states, kinetic locks, light, a cap on catalysis). Every report must say so.
- **Open leads, not claimed:** 1007's largest molecules grow only with energy, one of two seeds too weak (exp-021; exp-024 settles it). 1095's molecules are slightly smaller than chance predicts (exp-020).

## The owner's choice (2026-12-25)
Settle the open lead, then much larger worlds, same laws (ADR-0030). The paper and new laws were not chosen now.

**exp-024** (chemistry 1007, 9 × 10⁴ atoms, 33,000 τ, two seeds, lit and dark; about 11 h):
1. `PYTHONUTF8=1 oracle/.venv/Scripts/python.exe engine/tools/bigworld.py --exp 024 run` from the repo root. Stopped? The same command goes on; at most one piece (5 min) is lost. `status` shows progress.
2. Then `--exp 024 measure --jobs 6` and `--exp 024 analyze`. Follow the outcome table in lab/experiments/exp-024-open-lead/README.md.

**exp-025** (four chemistries, 10⁶ atoms, 3000 τ, lit and dark; about 10 h): the same commands with `--exp 025`. Run `--chems 1095` first as the pilot, then `--chems 1007`, `1115`, `1016`.

Each result gets an Ember review, then a plain report to the owner.

## Owner's rules that are not in CLAUDE.md
- **Don't steer.** No law is added to get a result, and a new law needs the owner's approval. Bug fixes don't. What may vary: the drawn chemistry, start state, density, world size, run time, and sources off as a control.
- **Time-box every line of work:** a question, a deadline, a compute cap, predictions, and an action for each outcome, all written before the run.
- **Report in plain goal terms.** No experiment numbers or statistics in messages to the owner.
- **Keep it simple, not engineered.** The UI stays plain.
- **The owner games on this PC.** While `cs2.exe` runs, stop all runs (GPU and CPU); resume when it has been closed for a minute.
- The owner's email and personal details never go into files here (the repo is public) or to outside services. The normal commit identity is approved.

## The PC
- Windows 11, RTX 5070 (Vulkan, not CUDA: ADR-0002), 8 cores, 31 GB RAM. About 20 GB of free disk, so watch snapshots.
- Python: `oracle/.venv/Scripts/python.exe` with `PYTHONUTF8=1`. Rust: `~/.cargo/bin/cargo`. Engine: `cd engine && cargo build --release`.
- Tests: oracle `pytest`; engine `cargo test --release -- --test-threads=2` (2.5 min).
- Worlds of 10⁴ atoms: two at a time. Larger ones: one at a time. More is slower in total.
- Low memory can make the harness stop background jobs. Long runs therefore go in short pieces, and the same command continues them.
- The comparison's engine binary is kept as `runs/bin/ark-engine-exp023.exe` (not in git).

## Only on the Mac
`runs/_packed/` (8.6 GB): all raw data up to exp-022, no other copy. **Don't delete it** until a copy passes the checksums in `lab/raw-packs.json`. The PC has none of it. How it was packed: handoffs/archive/2026-12-25-1206.md.

## Traps
- Never mix machines inside one comparison, and don't continue a Mac run here.
- Don't rebuild the engine while a comparison is running with it.
- Don't edit a Python tool while it is starting worker processes: on Windows they read the file again.
- `config.json` and `meta.json` written by the engine round the last digit of 64-bit tables. Equal in 32 bits, but the oracle refuses them; take the tables from the original start state.
- Commit with explicit paths; `.serena/` is not ours. Use `date` for log times.
- `lab/tests.json` is overwritten by partial pytest runs unless `ARK_NO_TEST_REPORT=1`.
- `result.json` z values come from a t with few effective samples. Don't recover an error bar as effect / z.
- The far zone starts 14.3σ from a vent centre, not 12.7σ.
- Dashboard: `python tools/dashboard/server.py --port 8420`, view only. Older traps are in handoffs/archive/2026-12-24-1340.md.
