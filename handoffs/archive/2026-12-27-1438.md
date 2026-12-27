# Current state — 2026-12-26 23:19: the paper draft is done; everything next needs the owner

> The open lead is closed (exp-024), worlds of a million atoms do nothing the small ones did not (exp-025), and the paper draft is written and reviewed (ADR-0031). **Nothing is running and nothing is planned.** The owner chooses what comes next.

## Read first
1. This file, then `CLAUDE.md`, then docs/reports/2026-12-26-larger-worlds.md (the newest answer) and docs/reports/2026-12-24-longer-and-wider.md.
2. `docs/STRATEGY.md`, `docs/DECISIONS.md` and `docs/spec/spec-v0.6.md` when needed. `engine/README.md` covers the engine.

## Where the project stands
- **Question:** how far can a small, fixed set of physical laws go towards life, with nothing biological programmed in?
- **Answer so far:** worlds can capture, carry and store energy. No sign yet that energy builds anything: no lasting compartments, metabolism, heredity or evolution. Density, 11 times more time, 120 random chemistries and worlds 100 times larger were each tried. This is evidence about these laws at this scale, not proof that they never can.
- **Laws are frozen at spec v0.6.** Versions 0.3 to 0.6 added four pieces of physics (excited states, kinetic locks, light, a cap on catalysis). Every report must say so.
- **Open leads, not claimed:** 1095's molecules are slightly smaller than chance predicts (exp-020). Not pursued: ADR-0031 says why.

## The paper draft (ADR-0031, closed)
`docs/paper/paper.md`, five figures, and `claims.md` (every number with its source). After any change to the text run `python docs/paper/claims.py --write`; it fails if a number has no source or does not match. Reviews: docs/reviews/2026-12-26-paper-draft.md. Not submitted anywhere.

## For the owner (away since 2026-12-26; full autonomy given, decisions in lab/LOG.md)
Waits for you: new laws, submitting or posting anything outside the repo, deleting data that cannot be rebuilt.
1. **What next?**
   - Submit the paper. Needed first: who the authors are, how the AI's part is stated, a person who checks it, and six cited works read in full (docs/research/2026-12-26-paper-references.md).
   - New measures on the saved million-atom worlds: similar molecules instead of exact copies. This looks into part of the paper's largest blind spot (cycles of reactions would still be missed) and needs no GPU for a first look. It needs its own plan, and a hit would need new worlds. It is what we would do first.
   - A chemistry with both a large stock and strong self-catalysis. None of the 120 has both; more would have to be drawn.
   - New laws, or still larger and longer worlds. exp-025's plan rules the last one out without your word.
2. Windows has a restart pending. Updates are paused, so it should not force one.
3. CLAUDE.md still names the M2 Pro as the dev machine. The PC has been used since exp-023 (ADR-0029).

## Owner's rules that are not in CLAUDE.md
- **Don't steer.** No law is added to get a result, and a new law needs the owner's approval. Bug fixes don't. What may vary: the drawn chemistry, start state, density, world size, run time, and sources off as a control.
- **Time-box every line of work:** a question, a deadline, a compute cap, predictions, and an action for each outcome, all written before the run.
- **Report in plain goal terms.** No experiment numbers or statistics in messages to the owner.
- **Keep it simple, not engineered.** The UI stays plain.
- **The owner games on this PC.** While `cs2.exe` runs, stop all runs (GPU and CPU); resume when it has been closed for a minute.
- The owner's email and personal details never go into files here (the repo is public) or to outside services. The normal commit identity is approved.

## The PC
- Windows 11, RTX 5070 (Vulkan, not CUDA: ADR-0002), 8 cores, 31 GB RAM. About 80 GB of free disk on 2026-12-26.
- Python: `oracle/.venv/Scripts/python.exe` with `PYTHONUTF8=1`. Rust: `~/.cargo/bin/cargo`. Engine: `cd engine && cargo build --release`.
- Tests: oracle `pytest`; engine `cargo test --release -- --test-threads=2` (2.5 min).
- Worlds of 10⁴ atoms: two at a time. Larger ones: one at a time. More is slower in total.
- Low memory can make the harness stop background jobs. Long runs therefore go in short pieces, and the same command continues them.
- The comparison's engine binary is kept as `runs/bin/ark-engine-exp023.exe` (not in git).

## Only on the Mac
`runs/_packed/` (8.6 GB): all raw data up to exp-022, no other copy. **Don't delete it** until a copy passes the checksums in `lab/raw-packs.json`. The PC has none of it. How it was packed: handoffs/archive/2026-12-25-1206.md.

## Traps
- Plant the signal in the shape the question describes. exp-025's self-test planted copies everywhere and so missed that its rule cannot see copies in one place.
- Never mix machines inside one comparison, and don't continue a Mac run here.
- Don't rebuild the engine while a comparison is running with it.
- Don't edit a Python tool while it is starting worker processes: on Windows they read the file again.
- `config.json` and `meta.json` written by the engine round the last digit of 64-bit tables. Equal in 32 bits, but the oracle refuses them; take the tables from the original start state.
- Commit with explicit paths; `.serena/` is not ours. Use `date` for log times.
- `lab/tests.json` is overwritten by partial pytest runs unless `ARK_NO_TEST_REPORT=1`.
- `result.json` z values come from a t with few effective samples. Don't recover an error bar as effect / z.
- The far zone starts 14.3σ from a vent centre, not 12.7σ.
- Dashboard: `python tools/dashboard/server.py --port 8420`, view only. Older traps are in handoffs/archive/2026-12-24-1340.md.
