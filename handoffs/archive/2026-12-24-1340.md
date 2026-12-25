# Current state — 2026-12-24 13:40 EST

> Nothing is running. The answer is written: docs/reports/2026-12-24-longer-and-wider.md. What comes next is the owner's decision.

## Where we are
- **Spec v0.6 is current** (docs/spec/spec-v0.6.md) = v0.4 + the catalysis cap (ADR-0025, arm F) + light (ADR-0024), adopted as a pair.
  - exp-015: with both, 3 of 6 self-catalysed chemistries store (1007, 1016, 1043), all replicated; the control 1034 also stores.
  - exp-016 row 4: with the cap and no light, 0 of those 3 store. Light alone failed its own bar (exp-014, 1 of 6).
  - Engine and oracle label such runs v0.6 since f2b0a60. Older F + light runs say v0.5-draft in the engine and v0.6-draft-FL in the export; the laws are the same.
- **exp-017 row 3:** no organisation on the blind seed-2 runs (O1–O3, and the patch ratio C).
- **The stock is small:** 18–56 far stored bonds per 10⁴ atoms. In 1016 and 1043 about 80% of losses are the light-coupled Break, the reverse of the making reaction (STRATEGY "Stock budget").
- **Laws are frozen at v0.6 (owner, 2026-12-21).** We don't steer with new rules; a new law needs the owner's approval (ADR-0026).
- **Owner principles:** report in plain goal terms, with no experiment numbers or statistics; keep laws simple and natural.
- **Process:** ADR-0020. Ember reviews every major decision; preregister before running.
- **Dashboard:** http://127.0.0.1:8420, a background task of the lead session. It stops when the session restarts: `python3 tools/dashboard/server.py --port 8420`.

## Known so far
- **exp-018 (density):** not a lever on the stock. Row 2 fires as written (O2 in 1007 at 0.2) but does not beat the swap null.
- **exp-019 (free partners):** 1115, 1103 and 1095 hold ≥ 300 on both seeds (about 1570, 400, 1076). Row 2 fires as written (O3 in 1102), a bond count.
- **Swap null** (docs/reviews/2026-12-22-swap-null.md): added after seed 1, before seed 2; the report must say so. It overshoots by about 0.25% per 100 storage bonds in 1095 (replace_check.py).
- **exp-020 (larger world): row 3.** Same stock, no patches. A repeated lead in molecule size (smaller than chance), not claimed; the seed-1 test was weak there.
- **exp-021 (longer): row 4.** Repeats stay near zero at 33,000 τ, lit and dark. Size in 1007 nearly passed (z 2.3 against 3 on seed 2): not claimed, not closed.
- **exp-022 (wider): row 4.** 120 chemistries, 104 judged, 28 with dark twins, no candidate. Highest lit/dark ratio 1.14; the bar was 2.
- What the 2026-12-22 report had to state: docs/reviews/2026-12-22-exp-018-019-result.md.

## Next
Ask nothing, start nothing: the owner chooses between writing the paper (recommended), settling 1007 (one new seed with its dark twin, about 6 h), larger worlds on the RTX 5070, and new laws. Each needs its own preregistration or plan and an Ember review.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- ProcessPoolExecutor is blocked in the sandbox. Run `analyze --jobs 4` unsandboxed.
- A session restart kills the dashboard and the loop timer, but not detached runs that are running. Runs frozen with SIGSTOP did not survive one (2026-12-21).
- Far zone = 14.3σ from a vent centre (r_e 9.6 + 4.7), not 12.7σ.
- The z in result files comes from a t with few effective samples. Do not recover an SE as effect / z.
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- Commit with explicit paths. Use `date` for log times.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks.
- macOS photo analysis can steal the GPU. Use caffeinate. `ps` is blocked in the sandbox.
