# Current state — 2026-12-21 13:55 EST

## Where we are
- **Spec v0.4** = v0.3 plus ADR-0023 kinetic locks (arm A). ADRs 0001–0025.
- **ADR-0024 light: NOT ACCEPTED AS IS** (exp-014 row 5). It stays an opt-in flag (`--law-light`; the engine labels it v0.5-draft).
- **ADR-0025 arm F catalysis cap: ACCEPTED for the light background** (exp-015 row 3; review docs/reviews/2026-12-21-exp-015-result.md).
  - The rule: Λ_eff = min(Σλ, κ₀), the same bound §6.7 uses.
  - 3/6 drawn self-catalysed chemistries store under F + light: 1007, 1016, 1043, all replicated on seed 2. The control 1034 keeps its storage.
  - Within a chemistry, survival no longer falls with local Λ.
  - **This is the first drawn feedback loop with storage.**
  - Limits:
    - S(100) is 0.11–0.47, against 0.70 in the control;
    - saturation is not decoupled;
    - light only.
  - "Max" wording: declined (untested).
- **Labels.**
  - v0.4 = A.
  - v0.5-draft = A + light.
  - **v0.6-draft-FL = F + light** is the working background. The engine label still says v0.5-draft (B1); identify F runs by `kinetic_lock.arm = F`.
  - v0.6 = v0.4 + F waits for the no-light gate.
  - No pooling.
- **Owner principles:** report in plain goal terms, with no experiment numbers or statistics; keep laws simple and natural.
- **Process:** ADR-0020. Ember reviews every major decision; preregister before running.
- **Dashboard:** http://127.0.0.1:8420 (background task; leave it running).

## Next (STRATEGY.md)
1. **Organisation study** on 1007/1016/1043. It reanalyses exp-015 runs (runs/exp-015-*), so it needs no new runs.
   - Seed 1 has been seen descriptively (the README Result section): O1 is down and O3 is up in F9−A9, but F0−A0 partly opposes.
   - The test is preregistered as **confirmatory on seed 2**, with the double difference [F9−F0]−[A9−A0], the decision versions excluding storage pairs, and AR(1) z.
   - Get an Ember prereg review first.
2. **No-light F gate** (storers + control): F9/F0 without light against the exp-014 O9/O0 arms (A, no light; they exist for 1007/1016/1034; 1043 needs new A-no-light arms). About 2 h GPU.
   - Needs a prereg, an Ember review and a `--set` in a tool (extend exp015.py).
3. Day/night only after the organisation result.

## Traps
- `.git` writes, port binding, Metal and detached runs need the sandbox disabled. localhost curl does too.
- **ProcessPoolExecutor is blocked in the sandbox.** Run `exp015.py analyze --jobs 4` unsandboxed; it takes about 35 s.
- A sandboxed and an unsandboxed shell see different $TMPDIR. Put logs for unsandboxed runs in runs/.
- `exp015.py analyze` writes lab/experiments/exp-015-catalysis-cap/result.json unless `--out DIR` is given. `--out` is a directory.
- Commit with explicit paths. Use `date` for log times.
- `lab/tests.json` gets clobbered by partial pytest runs. Use ARK_NO_TEST_REPORT=1 for chunks.
- macOS photo analysis can steal the GPU. Use caffeinate. `ps` is blocked in the sandbox; check runs through their stdout logs.
