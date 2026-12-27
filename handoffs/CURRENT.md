# Current state — 2026-12-27 14:38: two more experiments are in the paper; one short test waits for the owner's yes

> The owner looked in on 2026-12-27 and asked for another ten hours of computing and for the paper to follow (ADR-0032). Similar molecules are not favoured by energy (exp-026). Chemistries with a large stock and a self-catalysed storage bond build nothing either; self-help fills the stock faster, and whether it also makes it larger is open (exp-027, stage a). The paper draft holds both and is reviewed. **Nothing is running.**

## Read first
1. This file, then `CLAUDE.md`, then the results in lab/experiments/exp-027-stock-and-feedback/README.md and exp-026-similar-molecules/README.md (the newest answers), docs/reports/2026-12-26-larger-worlds.md and docs/reports/2026-12-24-longer-and-wider.md.
2. `docs/STRATEGY.md`, `docs/DECISIONS.md` and `docs/spec/spec-v0.6.md` when needed. `engine/README.md` covers the engine.

## Where the project stands
- **Question:** how far can a small, fixed set of physical laws go towards life, with nothing biological programmed in?
- **Answer so far:** worlds can capture, carry and store energy. No sign yet that energy builds anything: no lasting compartments, metabolism, heredity or evolution. Density, 11 times more time, 120 random chemistries and worlds 100 times larger were each tried, and so were 30 chemistries selected for a stock that helps to fill itself. This is evidence about these laws at this scale, not proof that they never can.
- **Laws are frozen at spec v0.6.** Versions 0.3 to 0.6 added four pieces of physics (excited states, kinetic locks, light, a cap on catalysis). Every report must say so.
- **Open leads, not claimed:**
  - 1095's molecules are slightly smaller (exp-020) and slightly more alike (exp-026) than chance predicts. Not pursued: ADR-0031 says why.
  - Does self-help keep a stock larger for good? The gain fades through exp-027's runs. The laws allow a lasting gain of about a tenth, through swaps (`routes.py`).
  - 8821: its stored bonds sit closer together than chance, below the pass mark (exp-027).

## The paper draft (ADR-0031, updated under ADR-0032)
`docs/paper/paper.md`, five figures, and `claims.md` (every number with its source). After any change to the text run `python docs/paper/claims.py --write`; it fails if a number has no source or does not match. Reviews: docs/reviews/2026-12-26-paper-draft.md and 2026-12-27-paper-update.md. Not submitted anywhere.

## For the owner (full autonomy given 2026-12-26, decisions in lab/LOG.md)
Waits for you: more GPU time for exp-027, new laws, submitting or posting anything outside the repo, deleting data that cannot be rebuilt.
1. **Asked on 2026-12-27, no answer yet:** a short test on the graphics card, hard stop at two hours. About ten worlds that are already full run on with self-help switched off. If the stock stays, self-help only sets the speed. It needs its own plan and review first, and the plan must allow for a small lasting gain (up to about a tenth), not only for none. This replaces the earlier question about four to six hours.
2. **The ten hours were exceeded by 1.7 hours** (exp-027, stage a). Nothing had enforced the limit. Four of 34 chemistries and the repeat in larger worlds were not run.
3. **What next?**
   - Submit the paper. Needed first: who the authors are, how the AI's part is stated, a person who checks it, and six cited works read in full (docs/research/2026-12-26-paper-references.md).
   - A measure for cycles of reactions, on saved worlds. This is the blind spot that is left, and where the paper says it would look next. Needs its own plan.
   - New laws: your doubt that they would cost emergence is noted, and none is proposed.
4. Windows has a restart pending. Updates are paused, so it should not force one.
5. CLAUDE.md still names the M2 Pro as the dev machine. The PC has been used since exp-023 (ADR-0029).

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
- **Start every run through `engine/tools/unless_gaming.sh LOGFILE timeout SECONDS command ...`.** It stops the run when CS2 starts (exit code 75), and `timeout` keeps the time limit. exp-027 ran over its limit because there was none.
- On 2026-12-27 two small worlds together made about 4800 steps/s, not the 8700 measured before. Cause unknown; other programs were using the PC. Measure again before planning.
- The comparison's engine binary is kept as `runs/bin/ark-engine-exp023.exe` (not in git).

## Only on the Mac
`runs/_packed/` (8.6 GB): all raw data up to exp-022, no other copy. **Don't delete it** until a copy passes the checksums in `lab/raw-packs.json`. The PC has none of it. How it was packed: handoffs/archive/2026-12-25-1206.md.

## Traps
- "Still rising" has to be tested by comparing halves of the window, not the last quarter with the mean (exp-027).
- Self-help does not speed up all losses alike: a swap's barrier takes the average over two bonds (§6.3). Two reviews missed this too.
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
