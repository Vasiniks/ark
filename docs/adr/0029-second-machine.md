# ADR-0029: A second machine: the RTX 5070 PC

- Date: 2026-12-25 · Status: **proposed**; accepted when exp-023 ends in row 4 (or row 3, with the open quantities named)
- Changes ADR-0014, rule 2. No physics change.

## Context
The owner moved the project from the M2 Pro to a Windows PC with an RTX 5070 (12 GB). The engine runs there through Vulkan. CUDA is not used: ADR-0002 keeps one engine in wgpu, and the port needed no change to kernels or host code.

ADR-0014 called the CPU oracle "the cross-platform bit-exact reference". That does not hold. cos, log, exp and pow round their last bit differently on each platform, so chemistry tables differ by 1–2 units in the last place (up to 11 in λ, which is an 8th power). 14 oracle tests that compare hashes recorded on the Mac failed on the PC for this reason only (docs/research/2026-12-25-pc-port.md).

## Decision
1. **The oracle is bit-exact on one machine, and agrees across machines to rounding.** It stays the reference for every kernel.
2. **A hash belongs to one machine.** The Mac's hashes stay in the tests. `oracle/tests/conftest.py` maps each to the PC's, which was computed on the PC from the old commit it stands for, not from the code under test. A machine with no recorded hashes fails; it does not skip.
3. **A comparison never mixes machines.** A world and its dark twin run on the same one, and a run is not continued on the other.
4. **PC results count only after exp-023.**
5. **On this PC, run two worlds of 10⁴ atoms at a time.** More is slower in total. Tuning stays at the engine's defaults (workgroup 128, 250 steps per submit, reorder every 200); the scan found nothing better by more than about 2%.
6. **Text files have LF line endings everywhere** (`.gitattributes`), so files have the same bytes on both machines.

## Consequences
- New worlds cost 2 to 5 times less time than on the Mac, most at large sizes.
- The Mac's saved runs stay valid. Reanalysing them on the PC is fine; the analysis rounds the last bit differently at most.
