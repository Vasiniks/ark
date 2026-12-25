# Current state — 2026-12-25: moving from the Mac to the PC

> The project moves from the M2 Pro to the owner's PC (RTX 5070, 12 GB). Nothing is running. The last question is answered: docs/reports/2026-12-24-longer-and-wider.md. First job on the PC: get the engine running on Vulkan and show it gives the same physics. After that, the owner chooses the next step.

## Read first
1. This file, then `CLAUDE.md`, then the report above.
2. `docs/STRATEGY.md`, `docs/DECISIONS.md` and `docs/spec/spec-v0.6.md` when needed. `engine/README.md` covers the engine.

## Where the project stands
- **Question:** how far can a small, fixed set of physical laws go towards life, with nothing biological programmed in?
- **Answer so far:** worlds can capture, carry and store energy. No sign yet that energy builds anything: no lasting compartments, metabolism, heredity or evolution. Density, a 4 times larger world, 11 times more time and 120 random chemistries were each tried. This is evidence about these laws at this scale, not proof that they never can.
- **Laws are frozen at spec v0.6.** Versions 0.3 to 0.6 added four pieces of physics (excited states, kinetic locks, light, a cap on catalysis). Every report must say so.
- **Open leads, not claimed:**
  - 1007: the largest molecules grow only with energy; one of two seeds was too weak (exp-021).
  - 1095: molecules slightly smaller than chance predicts (exp-020).
- 16 of the 120 chemistries made too few large molecules to judge.

## Owner's rules that are not in CLAUDE.md
- **Don't steer.** No law is added to get a result, and a new law needs the owner's approval. Bug fixes don't. What may vary: the drawn chemistry, start state, density, world size, run time, and sources off as a control.
- **Time-box every line of work:** a question, a deadline, a compute cap, predictions, and an action for each outcome, all written before the run.
- **Report in plain goal terms.** No experiment numbers or statistics in messages to the owner.
- **Keep it simple, not engineered.** The UI stays plain.
- The owner's email and personal details never go into the repo (it is public) or to outside services.

## Set up the PC
1. `git clone https://github.com/Vasiniks/ark`
2. Copy `runs/_packed/` from the Mac to the same place in the clone. It is not in git. `ark-starter.tar.zst` (25 MB) is enough to start; the `ark-raw-*` files are the full raw data. Check them against `lab/raw-packs.json` (SHA-256). Unpack from the repo root; paths start with `runs/`:
   `zstd -dc runs/_packed/ark-starter.tar.zst | tar -xf -`
3. Install Rust (the Mac used 1.98.1), Python 3.12, a current NVIDIA driver, and ffmpeg if videos are wanted.
4. Oracle: make a venv in `oracle/.venv` with Python 3.12, then `pip install -e "oracle[dev]"`.
5. Engine: `cd engine && cargo build --release`, then `ark-engine info`. It must name the RTX 5070 with backend Vulkan. `ARK_BACKEND=vulkan` forces it.

**Starter pack:** start states for exp-021 and exp-022 (all 120 chemistries, with and without energy), and the end states of exp-003 (`-D`), 019, 020 and 021. The exp-022 starts are the original 700 τ states, including 1007's.

## What will need attention (nothing here has been run on the PC)
- **Windows or Linux:** native Linux is probably least work. Under WSL2, NVIDIA Vulkan may be missing or fall back to the CPU; check `info`, and build natively on Windows if so.
- **`caffeinate`** is Mac-only and hard-coded in `engine/tools/exp021.py` (`cmd_for`) and `exp022.py` (`launch`). Drop it off the Mac.
- **On Windows** also: the binary is `ark-engine.exe` (`BIN` in exp003, exp010b and exp021), and the venv Python is `Scripts\python.exe`.
- **Oracle hash tests** (bendseg, excitation, kinetic_lock, light) hold hashes recorded on the Mac's ARM chip. They may fail on x86 through last-bit rounding alone. Check that the difference is only that, then record x86 hashes next to the ARM ones. Don't overwrite or loosen them.
- **Runs will not match the Mac bit for bit** (ADR-0014). They must repeat bit for bit on the PC, and match the Mac in statistics.
- **Never mix machines inside one comparison.** A world and its dark twin run on the same device. Don't continue a Mac run on the PC and call it one run.
- **Tuning** for NVIDIA in `engine/ark-engine/src/gpu.rs` is an untested guess (workgroup 128, 250 steps per submit). If large worlds lose the device on Windows, its GPU timeout (about 2 s) is the first suspect: lower `steps_per_submit`.
- **Metal's 29-buffer limit** shaped the buffer layout. Leave it; the Mac should keep working.

## First job: does the PC give the same physics?
Do this before any new experiment, in this order. Write the pass rule and get an Ember review before step 4.
1. Oracle tests: `pytest`, split over several processes. Set `ARK_NO_TEST_REPORT=1` for partial runs.
2. Engine tests: `cargo test --release -- --test-threads=2`, then `ark-engine validate --state testdata/n4000` and `n4000v`.
3. The same run twice gives identical bits, and the energy ledger closes.
4. Rerun a few known worlds from the starter pack, with and without energy, and compare with `lab/experiments/exp-022-breadth/result-s1.json`. Suggested: 1069, 1088 and 1082, whose numbers the reviewer also recomputed. Judge against the spread between seeds, not against zero.
5. `ark-engine bench` at 10⁴, 10⁵ and 10⁶ atoms; set the tuning from it. The Mac's best: 3621, 1553 and 217 steps/s (reactions on, before the later laws; about 2200–2600 at 10⁴ with some of them on).
6. Record it: an ADR for the new device, the numbers in `engine/README.md`, a log entry.

If step 3 or 4 fails, stop and find the cause. No result from the PC counts until they pass.

## Then: the owner chooses
The owner has asked for the move, not yet for one of these. Each needs its own plan or preregistration and an Ember review.
1. **Write the paper (recommended).** Needs no GPU. A map of how far random chemistry gets under strict energy accounting, and where it stops.
2. **Settle 1007.** One new seed for 33,000 τ, with its dark twin, both on the PC. About 6 h on the Mac; unknown on the PC. It can only show that energy makes the largest molecules larger, not that anything is copied.
3. **Much larger worlds, same laws.** This is what the PC is for. Memory allows about 10⁷ atoms (1.7 GB by the README's estimate, before the later laws); time is the limit. Take the size from the benchmark. Snapshots grow with the world: about 15 MB per 1500 τ run at 10⁴ atoms means about 1.5 GB at 10⁶, so save fewer.
4. **Change the laws.** Only with the owner's word.

## What is left on the Mac
- The clone, with everything pushed, and `runs/_packed/` (8.6 GB): all raw data as 22 archives plus the starter pack. Every file was checked against its original before the loose copy was removed. **The raw data has no other copy**, so don't delete that folder until the PC's copies pass the checksums in `lab/raw-packs.json`.
- Removed because they can be rebuilt: the compiled engine, the Python environment and the caches. To run on the Mac again, follow the same setup steps as above.
- The dashboard is stopped and no loop is scheduled.

## Traps
- Commit with explicit paths. Use `date` for log times.
- `lab/tests.json` is overwritten by partial pytest runs unless `ARK_NO_TEST_REPORT=1`.
- `result.json` z values come from a t with few effective samples. Don't recover an error bar as effect / z.
- The far zone starts 14.3σ from a vent centre, not 12.7σ.
- `config.json` and `meta.json` in old runs hold absolute Mac paths. They are records only.
- Old analysis tools need their raw runs unpacked first.
- Temporary files: use a new folder from `mktemp -d`. `$TMPDIR` can be shared with other sessions, so never delete a fixed name under it.
- Dashboard: `python3 tools/dashboard/server.py --port 8420`, view only. Older traps are in handoffs/archive/2026-12-24-1340.md.
