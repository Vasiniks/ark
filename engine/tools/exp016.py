"""exp-016 "Is light still needed once crowd catalysis is capped? (no-light F gate)" on the GPU engine, as
preregistered in lab/experiments/exp-016-nolight-gate/README.md with the pre-run amendment A2 (review F1–F6). The
light-OFF version of exp-015: the new arms are v0.4 + ADR-0025 arm F (§6.3 plain channel Λ_eff = min(Λ, κ₀)), light
off, labelled v0.6-draft-F; the A arms are exp-013's v0.4 D arms. Drawn chemistries (Track B), nothing tuned. A thin
layer over exp015.py (imported as E), which sits on exp014.py (W), exp013.py (M) and exp012e.py (Z).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp016.py build [--force]                # NF9/NF0 exports (CPU, oracle-checked)
    $PY engine/tools/exp016.py selftest                       # arms, reuse, plans, configs, pilot rule, rows (CPU)
    $PY engine/tools/exp016.py smoke                          # GPU: reuse bit-identity, comparability table,
                                                              #      F(κ₀ = 1e30) ≡ A per chemistry, ledgers,
                                                              #      determinism, pipeline, steps/s
    $PY engine/tools/exp016.py run --set pilot|main|seed2 [--chems 1007,1043] [--jobs 4]   # GPU, resumable
    $PY engine/tools/exp016.py status
    $PY engine/tools/exp016.py analyze --pilot                # pilot-diagnostics.json (stop rule, A2.4)
    $PY engine/tools/exp016.py analyze [--out DIR] [--jobs 4] # result.json + media/*.png

Detached: nohup caffeinate -i $PY engine/tools/exp016.py run --set pilot --jobs 4 >/dev/null 2>&1 &
  (runner log runs/exp-016-<set>.stdout, status runs/exp-016-runner.json, engine logs runs/exp-016-logs/).
GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox. At most 4 GPU jobs. `run` refuses
to start until `smoke` has passed (runs/exp-016-smoke/smoke.json). READ-ONLY on runs/exp-013-*.

Chemistries: the exp-015 storers 1007, 1016, 1043 with exp-015's primary pairs (largest-B self-catalysed pair;
exp015.ci15 asserts them). 1029, 1062, 1099 are not run: UNVERIFIED non-storers without light (A2.2), scored as
non-storers for the row only. No positive control (README).

Arms, per chemistry s (all light OFF; 4 vents T_v = 3, exp-003 D start state, 3000 τ from step 700 000, exp-013
observation cadence, late-window keep set). Internal keys F9/F0/A9/A0 (exp-015's, so its statistics run unchanged):
  N-F9  arm F, G1 = 9  export runs/exp-016-exports/NF9-c<s> (= exp-013 D9-c<s> + arm F)  NEW  run exp-016-c<s>-NF9
  N-F0  arm F, G1 = 0  export runs/exp-016-exports/NF0-c<s> (= exp-013 D0-c<s> + arm F)  NEW  run exp-016-c<s>-NF0
  N-A9  arm A, G1 = 9  export exp-013's D9-c<s>; 1007, 1016: REUSED exp-013-c<s>-D9; 1043: NEW exp-016-c1043-NA9
  N-A0  arm A, G1 = 0  likewise with D0
  Sets: pilot = 1007 × N-F9, N-F0 (2 runs); main = every other new seed-1 run (6: 1016 × F; 1043 × all four);
  seed2 = --chems (default and limit: result.json's seed-1 storers, A2.6) × all four arms at run seed 2 (…s2, new).

Analysis: exp-015's estimator and rules unchanged (A1), light off. t is τ past the start (700 τ).
  stock    far primary-pair bonds (canonical midpoint, d ≥ ℓ_S) / far scarce atoms, per snapshot; 15 blocks of 100 τ
           over [1500, 3000] τ.
  Δ_s      [N-F9 − N-F0] − [N-A9 − N-A0] per block; AR(1) z; stores = exp015.storage_stat (z ≥ 3.5, Δ ≥ 5 % of the
           N-A0 stock, Δ × n_sc ≥ 10 where n_sc ≥ 500, the last-500 rules); replicate = exp015.replicate_stat.
  row 1    a check fails: a ledger (exp-014 light-off checks + closure ≤ 2e-11 kT), a config or snapshot check, the
           smoke (reuse bit-identity, comparability, F(κ₀ = 1e30) ≡ A per chemistry, ledgers, determinism).
  pilot    (README + A2.4) stop → row 4 iff in 1007: N-F9 far primary-pair bonds ≤ N-A9 + 5 AND N-F9 S(100) ≤ 0.15
           AND N-A9 P(Λ > κ₀) ≥ 0.05; the first two without the third → "uninformative, run main".
  rows     n = storing chemistries of the three (seed 1 + replicate): 3 → row 2; 1–2 → row 3; 0 → row 4.
  Every row reports survival by Λ bin N-F9 against N-A9 (A2.1) and the N-F0 − N-A0 all-far bond shift (A2.5), plus
  S(100), the Λ census, channels and far excited fraction (exp015.analyse_chem, light=False).

Ambiguities inherited from exp013.py (A1–A21), exp014.py (B1–B11) and exp015.py (B1–B15) apply where the same code
runs. New ones (decided before any run; the lead may overrule):
  C1  Labels. The engine labels a light-off arm-F run "v0.4-draft" (lib.rs spec_version) and arm A "v0.4"; the F
      exports carry spec_version "v0.6-draft-F" in meta.json (copied to config export_spec_version). An F run is
      identified by kinetic_lock.arm F, kappa0_cap 3, engine label v0.4-draft and export label v0.6-draft-F.
  C2  F exports = exp-013's D9/D0 export of s (byte copies of pos, types, bonds, e, events) with only spec_version,
      kinetic_lock_arm (A → F), experiment, condition and source_export changed; the oracle's sim_from_export
      confirms arm F, light off, G1, G_x, ΔG and E*.
  C3  Reuse bit-identity (A2.3). The saved exp-013 runs hold no state at 200 steps: metrics.csv and ledger.csv rows
      are every 1000 steps and the snapshots were pruned to the late window. So (a) every reused run (1007, 1016 ×
      D9, D0) is rerun at the current commit for REUSE_TAU = 25 τ at the main cadence and must equal the saved run
      in all 26 metrics.csv and ledger.csv rows (every column but steps_per_sec; string = bit equality: U, Q, R,
      entropy, bonds, molecules, Form/Break/Swap totals, excited counts, flips, coupled moves) and in the rxn_hist
      lines at 0 and 25 τ (bytes; counts, ΔU and excitation counters per zone), plus exp014.config_equal_to_ref; and
      (b) positions, bonds and e bit for bit via exp-014's chain (B1 there): c1003 D9 rerun 20 τ must equal exp-013's
      own smoke run runs/exp-013-smoke/D9 in final pos, bonds, e, all 21 snapshots, event totals and rxn_hist bytes,
      and that smoke run equals exp-013-c1003-D9 in its 21 rows. Either failing is row 1 (A2.3), not a fallback.
  C4  Comparability table (A2.3) per reused run against (i) its own current-commit rerun and (ii) the new F twin
      (same chemistry and G1, smoke run): the named items (engine commit, start-state export hash, RNG keying and
      step counter start, N, L, Δt, vents, bath T, G0, κ₀, G_x, E* and ΔG at f32, run length, late window, far zone,
      snapshot and histogram cadence) plus every other config.json field. Allowed to differ: the lock arm (arm,
      kappa0_cap), the light flag, labels (spec_version, export_spec_version, experiment, run_id, created,
      candidate_laws), the export path (its data files must hash equal) and the engine commit (the bit-identity of
      C3 is what makes a reused run comparable across commits). Run length and cadence of the smoke runs are short
      by design: the saved run's are compared with the planned run's engine command instead.
  C5  F(κ₀ = 1e30) ≡ A (A2.3) is exp015.fa_identity on each of 1007, 1016, 1043 at G1 = 0, light off, STEP_N = 200
      steps with a snapshot every step: the no-cap control must be bit-identical (every snapshot, final pos, bonds,
      e, event and excitation totals). The same call also requires F0 at κ₀ = 3 ≡ A0 up to the first capped Λ with
      every divergence traced to Λ > κ₀ (exp-015 B4); both are part of the smoke pass.
  C6  Pilot (A2.4). "Far primary-pair bonds" = mean far primary-pair bonds per late-window block snapshot (exp-015
      far_pair_bonds_mean); "N-A9 + 5" is in bonds; S(100) is N-F9's (exp-012e estimator; None counts as ≤ 0.15);
      the guard is N-A9's P(Λ > κ₀) over its far primary-pair bond instances (exp015.census15). The pilot record
      reports the minimum detectable Δ (all four arms of 1007 exist at pilot time: AR(1) SE of d, Δ itself not
      reported, as exp-015 B7), S(100) per arm and the N-F0 − N-A0 all-far bond shift (bonds, AR(1) z).
  C7  A pilot stop is row 4 even though the main set is missing (README "go to row 4 without running the rest"), if
      1007's checks and the smoke pass.
  C8  Seed 2 (A2.6): `run --set seed2` refuses chemistries that result.json does not list as seed-1 storers; with no
      result.json, --chems is required.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import shutil
import sys
import tempfile
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp010b as X  # noqa: E402  (run_done, now_iso, git_commit)
import exp012e as Z  # noqa: E402  (final_hashes, engine_sps, Logger)
import exp013 as M   # noqa: E402  (exp-013 runs, exports, statistics)
import exp014 as W   # noqa: E402  (light-off checks, ledger, csv/config comparison)
import exp015 as E   # noqa: E402  (the exp-015 estimator, rules, census, survival, F/A identity)

REPO, BIN, RUNS = X.REPO, X.BIN, X.RUNS
EXP_ID = "exp-016"
EXP_DIR = REPO / "lab" / "experiments" / "exp-016-nolight-gate"
EXPORTS = RUNS / "exp-016-exports"
LOG_ROOT = RUNS / "exp-016-logs"
STATUS = RUNS / "exp-016-runner.json"
SMOKE_DIR = RUNS / "exp-016-smoke"
SIDECAR = "exp016-run.json"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ============================================================================ preregistered constants (one block)
# README "Setup", "Pilot and stopping rule", "Outcome → action" and amendment A2. Edit here.
CHEMS = (1007, 1016, 1043)                      # the exp-015 storers
PILOT_CHEM = 1007
UNVERIFIED = (1029, 1062, 1099)                 # A2.2: not run; UNVERIFIED non-storers without light
PRIMARY = {c: E.PRIMARY[c] for c in CHEMS}
ARMS, F_ARMS, A_ARMS = E.ARMS, E.F_ARMS, E.A_ARMS              # internal keys F9, F0, A9, A0
ARM_NAME = {"F9": "N-F9", "F0": "N-F0", "A9": "N-A9", "A0": "N-A0"}
ARM_ID = {"F9": "NF9", "F0": "NF0", "A9": "NA9", "A0": "NA0"}  # run-id and export suffixes
ARM_LOCK, ARM_G1, ARM_SRC13 = E.ARM_LOCK, E.ARM_G1, E.ARM_SRC13
REUSE_A = (1007, 1016)                          # exp-013 D9/D0 runs reused as N-A9/N-A0 (seed 1)
SPEC_F = "v0.6-draft-F"                         # F exports' label (README "Spec")
SPEC_A = W.SPEC_OFF                             # "v0.4"
ENGINE_SPEC = {"F": "v0.4-draft", "A": "v0.4"}  # engine labels, light off (lib.rs spec_version; C1)
EXPORT_SPEC = {"F": SPEC_F, "A": SPEC_A}
KAPPA0 = E.KAPPA0
START_STEP, RUN_TAU = M.START_STEP, M.RUN_TAU
TP_MAIN, TP_SMOKE = M.TP_MAIN, M.TP_SMOKE
Z_STORE = E.Z_STORE                             # 3.5 (exp-015's stores rule, unchanged)
STOP_BOND_MARGIN = 5.0                          # pilot: N-F9 far primary bonds ≤ N-A9 + 5
S100_STOP = E.S100_STOP                         # 0.15
UNINFORMATIVE_FRAC = E.UNINFORMATIVE_FRAC       # A2.4: N-A9 P(Λ > κ₀) ≥ 0.05 for the stop to count
CLOSURE_TOL = E.CLOSURE_TOL                     # 2e-11 kT
MDD_Z = E.MDD_Z
MAX_JOBS = E.MAX_JOBS
REUSE_TAU = 25                                  # C3 (a): one histogram block at the main cadence
SMOKE_TAU = 20
CHAIN_CHEM = 1003                               # C3 (b): exp-013's smoke chemistry
EXP013_SMOKE_D9 = W.EXP013_SMOKE_D9
SEED2_SUFFIX = "s2"

ACTIONS = {
    1: "A check fails (ledger > 2e-11 kT, F with κ₀ = 1e30 ≠ A, reuse bit-identity, comparability, config): stop "
       "and debug. Nothing is interpreted.",
    2: "All 3 exp-015 storers store without light, each replicated: v0.6 = v0.4 + F (one law change). Light stays "
       "opt-in, not part of the spec. The organisation study's background becomes F without light.",
    3: "1–2 of 3 store without light: v0.6 = v0.4 + F + light (light accepted with F, because it is needed for the "
       "full effect). Report which ones store.",
    4: "0 of 3 store without light: v0.6 = v0.4 + F + light, with the reading 'light supplies, F lets it be kept; "
       "both are needed'.",
}
DEFINITIONS = {**E.DEFINITIONS,
               "arms": {a: f"{ARM_NAME[a]}: arm {ARM_LOCK[a]}, G1 {ARM_G1[a]:g}, light off" for a in ARMS},
               "delta_s": "mean over 15 blocks of [N-F9 − N-F0] − [N-A9 − N-A0] (internal keys F9, F0, A9, A0)",
               "n_sc": "mean far scarce-atom count per late-window block snapshot in N-A0 (seed 2: in N-A0s2)",
               "relative_floor": "0.05 × mean N-A0 far stock per atom (15 blocks); full and last-500 Δ",
               "spec_labels": {a: (SPEC_F if ARM_LOCK[a] == "F" else SPEC_A) for a in ARMS},
               "pilot_stop": "1007: N-F9 far primary-pair bonds ≤ N-A9 + 5 AND N-F9 S(100) ≤ 0.15 AND N-A9 "
                             "P(Λ > κ₀) ≥ 0.05 (A2.4) → row 4; the first two only → uninformative, run main",
               "F0_minus_A0_shift": "mean over 15 blocks of far bonds (all pairs) N-F0 − N-A0, in bonds (A2.5)"}


def tstep(t):
    return int(round(t * 1000))


def sha(p):
    return M.sha(p)


def tool():
    """This module imported by name (worker processes unpickle exp016.summarise_run; exp015 takes it as T)."""
    import exp016
    return exp016


# ============================================================================ exports (C2)
DATA_FILES = ("pos.f64", "types.i32", "bonds.i32", "e.i8", "events.json")
F_META_ALLOWED = {"spec_version", "kinetic_lock_arm", "experiment", "condition", "source_export"}


def export_dir(arm, chem):
    """F arms: exp-016 exports; A arms: exp-013's own D9/D0 exports (read only)."""
    if ARM_LOCK[arm] == "F":
        return EXPORTS / f"{ARM_ID[arm]}-c{chem}"
    return M.export_dir(ARM_SRC13[arm], chem)


def condition(arm):
    return f"{ARM_NAME[arm]}: arm F (ADR-0025), G1 {ARM_G1[arm]:g}, light off"


def f_meta(src_meta, arm, src):
    m = json.loads(json.dumps(src_meta))
    m.update({"spec_version": SPEC_F, "kinetic_lock_arm": "F", "experiment": EXP_ID, "condition": condition(arm),
              "source_export": str(src)})
    return m


def f_meta_errors(m, sm, g1):
    """An F export's meta against its exp-013 source: only the arm and labels change; light stays off."""
    changed = sorted(k for k in set(m) | set(sm) if m.get(k) != sm.get(k))
    errs = []
    if not set(changed) <= F_META_ALLOWED:
        errs.append(f"meta keys changed beyond arm F + labels: {sorted(set(changed) - F_META_ALLOWED)}")
    if m.get("kinetic_lock_arm") != "F" or sm.get("kinetic_lock_arm", "A") != "A":
        errs.append(f"lock arm {sm.get('kinetic_lock_arm')} -> {m.get('kinetic_lock_arm')} (want A -> F)")
    if m.get("spec_version") != SPEC_F or m.get("law_light") or "T_L" in (m.get("physics") or {}):
        errs.append(f"spec {m.get('spec_version')} law_light {m.get('law_light')}")
    if m["physics"]["G1"] != g1 or m.get("experiment") != EXP_ID:
        errs.append(f"G1 {m['physics']['G1']} experiment {m.get('experiment')}")
    return errs


def build_f_export(arm, chem, oracle_check=True):
    src, out = M.export_dir(ARM_SRC13[arm], chem), export_dir(arm, chem)
    sm = json.loads((src / "meta.json").read_text())
    assert sm["step"] == START_STEP and sm.get("law_excitation") and sm.get("law_kinetic_lock"), src
    assert not sm.get("law_light") and sm["physics"]["G1"] == ARM_G1[arm], src
    m = f_meta(sm, arm, src)
    errs = f_meta_errors(m, sm, ARM_G1[arm])
    assert not errs, errs
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    for f in DATA_FILES:
        shutil.copyfile(src / f, tmp / f)
    (tmp / "meta.json").write_text(json.dumps(m, indent=1))
    info = {"arm": arm, "chem": chem, "dir": str(out), "source": str(src), "spec_version": SPEC_F}
    if oracle_check:
        import ark_export as ax
        sim = ax.sim_from_export(tmp, p_att=None)
        ph = sim.phys
        assert sim.law_lock and sim.lock_arm == "F" and not sim.law_light and sim.law_x, (sim.lock_arm, sim.law_light)
        assert ph.G_x == M.G_X and ph.G1 == ARM_G1[arm] and ph.kappa0 == KAPPA0
        assert np.array_equal(np.asarray(sim.dG, float), np.asarray(m["dG"], float)), "ΔG differs from the export"
        assert [float(x) for x in sim.Estar] == [float(x) for x in m["Estar"]]
        info["oracle"] = {"lock_arm": sim.lock_arm, "law_light": bool(sim.law_light), "G1": ph.G1, "G_x": ph.G_x,
                          "kappa0": ph.kappa0}
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    info["byte_copies"] = all(sha(out / f) == sha(src / f) for f in DATA_FILES)
    return info


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep = []
    for chem in CHEMS:
        for arm in ARMS:
            d = export_dir(arm, chem)
            if ARM_LOCK[arm] == "A":
                r = {"arm": arm, "chem": chem, "dir": str(d), "exp013_export": True,
                     "present": (d / "meta.json").exists()}
            elif (d / "meta.json").exists() and not force:
                r = {"arm": arm, "chem": chem, "dir": str(d), "existing": True}
            else:
                t0 = time.time()
                r = build_f_export(arm, chem)
                r["seconds"] = round(time.time() - t0, 1)
            rep.append(r)
            print(json.dumps(r, default=str), flush=True)
    missing = [r["dir"] for r in rep if r.get("exp013_export") and not r["present"]]
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "exports": rep, "missing_exp013_exports": missing}, indent=1,
                                                   default=str))
    return not missing


def check_export(arm, chem):
    """Selftest: an F export against its exp-013 source (byte copies, meta = arm F + labels); the exp-013 source as
    preregistered (exp013.check_export). A arms: the exp-013 export itself."""
    d = export_dir(arm, chem)
    if not (d / "meta.json").exists():
        return None
    errs = M.check_export(ARM_SRC13[arm], chem) or []
    if ARM_LOCK[arm] == "F":
        src = M.export_dir(ARM_SRC13[arm], chem)
        errs += [f"{f} not a byte copy of {src}" for f in DATA_FILES if sha(d / f) != sha(src / f)]
        errs += f_meta_errors(json.loads((d / "meta.json").read_text()), json.loads((src / "meta.json").read_text()),
                              ARM_G1[arm])
    return errs


# ============================================================================ runs
def arm_run(arm, chem, seed=1):
    """The run record of one arm. N-A arms of REUSE_A at seed 1 are exp-013's D runs (read only)."""
    base = {"arm": arm, "chem": chem, "seed": seed, "start_step": START_STEP, "steps": tstep(RUN_TAU),
            "light": False, "lock": ARM_LOCK[arm], "G1": ARM_G1[arm], "src13": ARM_SRC13[arm],
            "state": str(export_dir(arm, chem))}
    if ARM_LOCK[arm] == "A" and seed == 1 and chem in REUSE_A:
        r13 = M.all_runs()[(chem, ARM_SRC13[arm])]
        assert r13["state"] == base["state"], (r13, base)
        return {**base, "id": r13["id"], "reused": True, "r13": r13}
    return {**base, "id": f"exp-016-c{chem}-{ARM_ID[arm]}" + (SEED2_SUFFIX if seed == 2 else ""), "reused": False}


def seed2_needed(path=None):
    """Seed-1 storers from result.json (None if there is no result yet)."""
    p = pathlib.Path(path or EXP_DIR / "result.json")
    if not p.exists():
        return None
    try:
        return [int(c) for c in json.loads(p.read_text())["seed2"]["needed"]]
    except Exception:
        return None


def plan(which, chems=None, needed=None):
    """needed: seed-1 storers (A2.6); seed2 refuses any other chemistry when it is known."""
    if which == "pilot":
        rs = [arm_run(a, PILOT_CHEM) for a in F_ARMS]
    elif which == "main":
        rs = [arm_run(a, c) for c in CHEMS for a in ARMS]
        rs = [r for r in rs if not r["reused"] and not (r["chem"] == PILOT_CHEM and r["arm"] in F_ARMS)]
    elif which == "seed2":
        if not chems:
            raise SystemExit("seed2 needs --chems (or a result.json listing seed-1 storers)")
        bad = [c for c in chems if c not in CHEMS]
        if bad:
            raise SystemExit(f"not an exp-016 chemistry: {bad}")
        if needed is not None and not set(chems) <= set(needed):
            raise SystemExit(f"A2.6: seed 2 only for seed-1 storers {needed}; refused {sorted(set(chems) - set(needed))}")
        rs = [arm_run(a, c, 2) for c in chems for a in ARMS]
    else:
        raise SystemExit(f"unknown set {which}")
    for r in rs:
        r["set"] = which
        assert not r["reused"] and r["id"].startswith("exp-016-"), r["id"]
    return rs


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None, snap_every=None):
    """exp014.engine_cmd (exp-013 cadence; --run-seed for seed 2) with experiment exp-016."""
    cmd = W.engine_cmd(r, out=out, run_id_=run_id_, steps=steps, hist_every=hist_every, snap_every=snap_every)
    cmd[cmd.index("--experiment") + 1] = EXP_ID
    return cmd


def read_sidecar(rdir):
    try:
        return json.loads((pathlib.Path(rdir) / SIDECAR).read_text())
    except Exception:
        return None


def is_done(r, root=None):
    if r.get("reused"):
        return M.is_done(r["r13"], pathlib.Path(root) if root else None)
    rdir = pathlib.Path(root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    if sc is None:
        return False
    return (X.run_done(rdir, r["start_step"] + r["steps"]) and M.kept_complete(rdir)
            and all(sc.get(k) == r[k] for k in ("arm", "chem", "seed", "start_step", "steps", "state", "lock")))


def check_config(r, rdir, t_l=None):
    """exp014.check_config, light off (no light block, excitation, ΔG, E*, vents, counts, chemistry seed, run seed,
    start step) with the arm's lock arm + C1: engine label v0.4-draft (F) / v0.4 (A), export label v0.6-draft-F /
    v0.4, kappa0_cap 3 (F) / null (A)."""
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    lock = r.get("lock", ARM_LOCK.get(r["arm"]))
    rr = {**r, "src13": r.get("src13", ARM_SRC13.get(r["arm"])), "light": False}
    errs = [e for e in W.check_config(rr, rdir, W.T_L, lock_arm=lock) if not e.startswith("spec ")]
    kl = cfg.get("kinetic_lock") or {}
    if cfg.get("spec_version") != ENGINE_SPEC[lock]:
        errs.append(f"engine spec {cfg.get('spec_version')} (want {ENGINE_SPEC[lock]})")
    if cfg.get("export_spec_version") != EXPORT_SPEC[lock]:
        errs.append(f"export spec {cfg.get('export_spec_version')} (want {EXPORT_SPEC[lock]})")
    if kl.get("kappa0_cap") != (KAPPA0 if lock == "F" else None):
        errs.append(f"kappa0_cap {kl.get('kappa0_cap')}")
    return errs


def smoke_doc(root=None):
    p = (root or SMOKE_DIR) / "smoke.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except Exception:
        return {"pass": False, "error": "unreadable"}


def cmd_run(which, jobs, chems=None):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    sm = smoke_doc()
    if sm is None or not sm.get("pass"):
        raise SystemExit("smoke has not passed (runs/exp-016-smoke/smoke.json): run `smoke` first")
    needed = seed2_needed()
    if which == "seed2" and not chems:
        chems = needed
    runs = plan(which, chems, needed)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    log = Z.Logger(RUNS / f"exp-016-{which}.stdout")
    log(f"[{X.now_iso()}] exp-016 run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs "
        f"{[r['id'] for r in runs]}, git {X.git_commit()}")
    return E.run_jobs(runs, jobs, log, which, T=tool())


def cmd_status():
    for seed in (1, 2):
        for c in CHEMS:
            for a in ARMS:
                r = arm_run(a, c, seed)
                p = RUNS / r["id"] / "progress.json"
                if seed == 2 and not p.exists():
                    continue
                s = "missing"
                if p.exists():
                    try:
                        pr = json.loads(p.read_text())
                        s = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
                    except Exception:
                        s = "progress.json unreadable"
                print(f"{ARM_NAME[a]:5s} {r['id']:26s} {'reused' if r['reused'] else '      '} "
                      f"{'DONE' if is_done(r) else '    '} {s}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ analysis
def chem_jobs(chem, root, seed=1, tp=TP_MAIN, arms=ARMS, census=True):
    ci = E.ci15(chem)
    jobs = []
    for arm in arms:
        r = arm_run(arm, chem, seed)
        jobs.append({"rdir": str(pathlib.Path(root) / r["id"]), "state": r["state"], "ci": ci, "tp": tp,
                     "start_step": START_STEP, "census": census, "arm": arm, "chem": chem, "seed": seed,
                     "light": False, "rec": {k: r[k] for k in ("arm", "chem", "seed", "state", "light", "src13",
                                                               "start_step", "lock")}})
    return ci, jobs


def summarise_run(job):
    """exp015.summarise_run with light off (exp-014's light-off ledger, closure ≤ 2e-11) and this tool's config
    check."""
    S = E.summarise_run({**job, "rec": None, "light": False})
    S["config_errors"] = check_config(job["rec"], job["rdir"]) if job.get("rec") else []
    return S


def analyse_chem(chem, ci, runs, tp, lags=E.SURV_LAGS):
    out = E.analyse_chem(chem, ci, runs, tp, Z_STORE, lags, light=False)
    out["spec_labels"] = DEFINITIONS["spec_labels"]
    out["arm_names"] = ARM_NAME
    out["self_catalysed"] = True
    return out


def far_primary_bonds(S, tp):
    return float(np.asarray(S["pair_far"], float)[M.bmask(S, tp), 0].mean())


def f0_a0_shift(runs, tp):
    """A2.5: far bonds (all pairs) N-F0 − N-A0, block means, in bonds, with the AR(1) z."""
    fb = {a: M.block_mean(runs[a]["t"], runs[a]["bonds_far_all"], tp) for a in ("F0", "A0")}
    return E.contrast(fb["F0"], fb["A0"], fb["A0"])


def pilot_eval(f9_bonds, a9_bonds, s100_f9, frac_a9):
    """README stop rule + A2.4 guard (C6). Any input None except S(100) → incomplete, no stop."""
    complete = f9_bonds is not None and a9_bonds is not None
    low_b = bool(complete and f9_bonds <= a9_bonds + STOP_BOND_MARGIN)
    low_s = bool(s100_f9 is None or s100_f9 <= S100_STOP)
    met = bool(complete and low_b and low_s)
    informative = bool(frac_a9 is not None and frac_a9 >= UNINFORMATIVE_FRAC)
    return {"chem": PILOT_CHEM, "far_primary_bonds": {"N-F9": f9_bonds, "N-A9": a9_bonds},
            "bonds_le_A9_plus_5": low_b, "S100_F9": s100_f9, "S100_none": s100_f9 is None, "S100_le_0.15": low_s,
            "A9_frac_Lam_gt_k0": frac_a9, "guard_informative": informative, "complete": complete,
            "stop_rule_met": met, "uninformative": bool(met and not informative), "stop": bool(met and informative)}


def pilot_verdict(pr, ledgers_ok=True):
    if not pr or not pr.get("complete"):
        return "incomplete pilot"
    if not ledgers_ok:
        return "CHECK FAILS: a ledger or config check failed; debug before anything else (row 1)"
    if pr["stop"]:
        return "STOP (row 4): 1007 N-F9 bonds ≤ N-A9 + 5 and S(100) ≤ 0.15, guard met; do not run main"
    if pr["uninformative"]:
        return "UNINFORMATIVE (A2.4): N-A9 P(Λ > κ₀) < 5 %; not a stop: run main"
    return "continue: run the main set unchanged"


def decide(check_ok, pilot, stores1, reps):
    """Rows in order (README + A2). stores1 / reps over CHEMS (UNVERIFIED never count); reps[c] = None if missing."""
    if not check_ok:
        return {"row": 1, "action": ACTIONS[1]}
    flags = {"unverified_non_storers": list(UNVERIFIED)}
    if pilot and pilot.get("stop"):
        return {"row": 4, "via": "pilot stop rule (1007)", "n_storing": 0, "storing": [], "action": ACTIONS[4],
                **flags}
    conf, missing = {}, []
    for c in CHEMS:
        if not stores1.get(c):
            conf[c] = False
        elif reps.get(c) is None:
            conf[c] = None
            missing.append(c)
        else:
            conf[c] = bool(reps[c]["confirms"])

    def row_of(n):
        return 2 if n == len(CHEMS) else (3 if n >= 1 else 4)
    if pilot and pilot.get("uninformative"):
        flags["pilot_uninformative"] = True
    if missing:
        st = [c for c in CHEMS if conf[c] in (True, None)]
        return {"row": None, "why": f"seed-2 replicates missing for {missing}", "seed2_needed": missing,
                "provisional_if_all_confirm": {"row": row_of(len(st)), "action": ACTIONS[row_of(len(st))],
                                               "storing": st},
                "seed1_storing": [c for c in CHEMS if stores1.get(c)], **flags}
    st = [c for c in CHEMS if conf[c]]
    return {"row": row_of(len(st)), "n_storing": len(st), "storing": st, "action": ACTIONS[row_of(len(st))],
            "seed1_storing": [c for c in CHEMS if stores1.get(c)],
            "replicate_failed": [c for c in CHEMS if stores1.get(c) and not conf[c]], **flags}


def smoke_flags(root=None):
    s = smoke_doc(root)
    if s is None:
        return {"present": False, "pass": False}
    try:
        return {"present": True, "pass": bool(s["pass"]), "checks": s["checks"], "git_commit": s.get("git_commit")}
    except Exception as e:
        return {"present": True, "error": repr(e), "pass": False}


def pilot_from(runs, tp):
    f9, a9 = runs.get("F9"), runs.get("A9")
    return pilot_eval(far_primary_bonds(f9, tp) if f9 else None, far_primary_bonds(a9, tp) if a9 else None,
                      E.s100(f9["series"], tp).get("S") if f9 else None,
                      E.census15(a9["series"]).get("P_Lam_gt_k0") if a9 else None)


def cmd_analyze(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    doc = {"id": EXP_ID, "analysis_git_commit": X.git_commit(), "created": X.now_iso(), "definitions": DEFINITIONS,
           "constants": {"REL_FLOOR": E.REL_FLOOR, "BOND_FLOOR": E.BOND_FLOOR,
                         "BOND_FLOOR_MIN_NSC": E.BOND_FLOOR_MIN_NSC, "Z_STORE": Z_STORE, "LAST_HALF": E.LAST_HALF,
                         "S100_STOP": S100_STOP, "STOP_BOND_MARGIN": STOP_BOND_MARGIN,
                         "UNINFORMATIVE_FRAC": UNINFORMATIVE_FRAC, "CLOSURE_TOL": CLOSURE_TOL, "KAPPA0": KAPPA0,
                         "N_BOOT": E.N_BOOT, "BOOT_SEED": E.BOOT_SEED, "LAM_EDGES": [str(e) for e in E.LAM_EDGES],
                         "SURV_LAGS": E.SURV_LAGS},
           "reused_exp013_runs": {f"{c} {ARM_NAME[a]}": arm_run(a, c)["id"] for c in REUSE_A for a in A_ARMS},
           "unverified_non_storers": {"chems": list(UNVERIFIED),
                                      "note": "UNVERIFIED non-storers without light (A2.2): did not store under F "
                                              "with light (exp-015); not run; scored as non-storers for the row only"}}
    T = tool()
    have, missing = E.load_chems(CHEMS, root, jobs, tp=tp, T=T)
    doc["missing"] = {str(c): v for c, v in missing.items()}
    per = {c: analyse_chem(c, ci, runs, tp) for c, (ci, runs) in have.items()}
    sm = smoke_flags()
    check_ok = bool(per and all(per[c]["check_ok"] for c in per) and sm.get("pass") is True)
    doc["row1_checks"] = {"smoke": sm, "per_chemistry": {str(c): {
        "ledger_ok": per[c]["ledger_ok"], "config_ok": per[c]["config_ok"], "config_errors": per[c]["config_errors"],
        "snapshot_ok": not per[c]["snapshot_errors"],
        "closure_abs_diff": {ARM_NAME[a]: per[c]["ledger"][a]["strict"]["closure_abs_diff"] for a in ARMS}}
        for c in per}, "pass": check_ok}
    pilot = pilot_from(have[PILOT_CHEM][1], tp) if PILOT_CHEM in have else None
    doc["pilot_rule"] = pilot
    stores1 = {c: per[c]["stores"] for c in per}
    storing1 = [c for c in CHEMS if stores1.get(c)]
    reps, rmiss = (E.replicates(storing1, root, jobs, tp, {c: 1.0 for c in storing1}, T=T) if storing1
                   else ({}, {}))
    for c in reps:
        per[c]["replicate"] = reps[c]
        per[c]["replicate_summary"] = {k: reps[c][k] for k in ("delta", "delta_in_bonds", "same_sign",
                                                               "pass_rel_floor", "pass_bond_floor", "confirms",
                                                               "ledger_ok", "S100")}
    rep_ok = all(r["ledger_ok"] and not r["config_errors"] for r in reps.values())
    doc["seed2"] = {"needed": storing1, "done": sorted(reps), "missing": {str(c): v for c, v in rmiss.items()},
                    "checks_ok": rep_ok}
    doc["per_chemistry"] = {str(c): per[c] for c in per}
    doc["summary"] = {str(c): {**E.chem_summary(per[c]), "arm_names": ARM_NAME} for c in per}
    doc["F0_minus_A0_far_bond_shift"] = {str(c): {**per[c]["descriptive"]["F_slowdown_F0_minus_A0"]
                                         ["far_bonds_all_pairs"], "unit": "far bonds (all pairs), N-F0 − N-A0"}
                                         for c in per}
    doc["survival_by_lambda_F9_vs_A9"] = {str(c): {ARM_NAME[a]: per[c]["survival_by_lambda"][a] for a in ("F9", "A9")}
                                          for c in per}
    pilot_stop_ok = bool(pilot and pilot["stop"] and sm.get("pass") is True and PILOT_CHEM in per
                         and per[PILOT_CHEM]["check_ok"])
    if missing and not pilot_stop_ok:
        doc["decision"] = {"row": None, "why": f"incomplete: missing {sorted(missing)}",
                           "row1_would_fail": not check_ok, "pilot_stop": bool(pilot and pilot["stop"])}
    else:
        doc["decision"] = decide(check_ok and rep_ok, pilot, stores1, {c: reps.get(c) for c in CHEMS})
    doc["decision"]["survival_by_lambda_reported"] = "survival_by_lambda_F9_vs_A9 (A2.1)"
    doc["seconds"] = round(time.time() - t0, 1)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    try:
        E.plots(per, out_dir / "media", tp)
    except Exception as e:
        print(f"plots failed: {e}")
    print(json.dumps(M.strip({k: doc.get(k) for k in ("decision", "row1_checks", "pilot_rule", "seed2", "summary",
                                                      "F0_minus_A0_far_bond_shift", "missing")}), indent=1,
                     default=float)[:8000])
    return doc


def cmd_analyze_pilot(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    have, missing = E.load_chems((PILOT_CHEM,), root, jobs, tp=tp, partial=True, T=tool())
    doc = {"id": EXP_ID, "analysis": "pilot (README 'Pilot and stopping rule', A2.4; C6)", "created": X.now_iso(),
           "analysis_git_commit": X.git_commit(), "missing_arms": {str(c): v for c, v in missing.items()},
           "definitions": DEFINITIONS, "smoke": smoke_flags(), "per_chemistry": {}}
    pr = None
    for c, (ci, runs) in have.items():
        arms = [a for a in ARMS if a in runs]
        sc = ci["scarce"][0]
        e = {"primary_pair": list(ci["pairs"][0]), "scarce_type": sc, "arms": [ARM_NAME[a] for a in arms],
             "ledger": {ARM_NAME[a]: runs[a]["ledger"] for a in arms},
             "ledger_ok": all(runs[a]["ledger"]["ok"] for a in arms),
             "config_errors": {ARM_NAME[a]: runs[a]["config_errors"] for a in arms if runs[a]["config_errors"]},
             "S100": {ARM_NAME[a]: E.s100(runs[a]["series"], tp) for a in arms},
             "census": {ARM_NAME[a]: E.census15(runs[a]["series"]) for a in arms},
             "far_scarce_atoms": {ARM_NAME[a]: M.mean_count(runs[a], "nt_far", sc, tp) for a in arms},
             "far_primary_bonds": {ARM_NAME[a]: far_primary_bonds(runs[a], tp) for a in arms},
             "steps_per_sec": {ARM_NAME[a]: runs[a].get("steps_per_sec") for a in arms}}
        b = E.arm_block_stock(runs, ci, tp, 0)
        if all(a in runs for a in ARMS):
            nsc = M.mean_count(runs["A0"], "nt_far", sc, tp)
            r = E.storage_stat(b["F9"], b["F0"], b["A9"], b["A0"], tp, Z_STORE, nsc)
            e["power"] = {"source": "AR(1) SE of [N-F9 − N-F0] − [N-A9 − N-A0] (Δ itself not reported, C6)",
                          "se": r["se"], "se_uncorrected": r["se_uncorrected"], "rho_hat": r["rho_hat"],
                          "n_eff": r["n_eff"], "min_detectable_delta_z3.5": MDD_Z * r["se"], "n_sc": nsc,
                          "min_detectable_delta_in_bonds": MDD_Z * r["se"] * nsc, "rel_floor": r["rel_floor"],
                          "rel_floor_in_bonds": r["rel_floor_in_bonds"], "bond_floor_applies": r["bond_floor_applies"]}
        if "F0" in runs and "A0" in runs:
            e["F0_minus_A0_far_bond_shift"] = f0_a0_shift(runs, tp)
        doc["per_chemistry"][str(c)] = e
        if c == PILOT_CHEM:
            pr = pilot_from(runs, tp)
    doc["stop_rule"] = pr
    doc["ledgers_ok"] = all(v["ledger_ok"] and not v["config_errors"] for v in doc["per_chemistry"].values())
    incomplete = any(i.endswith(("-NF9", "-NF0")) for v in missing.values() for i in v)
    doc["verdict"] = "incomplete pilot" if incomplete else pilot_verdict(pr, doc["ledgers_ok"])
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    print(json.dumps(M.strip({k: doc[k] for k in ("verdict", "stop_rule", "ledgers_ok", "missing_arms")}), indent=1,
                     default=float))
    for c, e in doc["per_chemistry"].items():
        print(c, "S100", {a: v.get("S") for a, v in e["S100"].items()}, "far primary bonds", e["far_primary_bonds"],
              "MDD bonds", (e.get("power") or {}).get("min_detectable_delta_in_bonds"),
              "F0−A0 far bonds", (e.get("F0_minus_A0_far_bond_shift") or {}).get("mean"))
    return doc


# ============================================================================ comparability (A2.3, C4)
LABEL_KEYS = {"created", "run_id", "experiment", "git_commit", "spec_version", "export_spec_version", "candidate_laws",
              "state_dir"}
LOCK_LIGHT_KEYS = {"kinetic_lock.arm", "kinetic_lock.kappa0_cap", "law_light"}
SHORT_RUN_KEYS = {"steps", "rxn_hist.hist_every"}      # smoke runs are short; compared with the plan instead


def flat(d, p=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flat(v, f"{p}.{k}" if p else k))
    else:
        out[p] = d
    return out


def allowed_key(k):
    return k in LABEL_KEYS or k in LOCK_LIGHT_KEYS or k in SHORT_RUN_KEYS or k == "light" or k.startswith("light.")


def data_hash(d):
    return {f: sha(pathlib.Path(d) / f) for f in DATA_FILES}


def snapshot_spacing(rdir):
    st = sorted({int(p.stem.split("_")[1]) for p in (pathlib.Path(rdir) / "snapshots").glob("pos_*.f32")})
    sp = sorted(set(np.diff(st).tolist())) if len(st) > 1 else []
    return sp


def cmd_arg(cmd, flag):
    return cmd[cmd.index(flag) + 1] if flag in cmd else None


def comparability(saved_dir, new_dir, plan_rec, saved_sidecar=None):
    """C4: the named A2.3 items and a field-by-field config diff, saved reused run against a new run (and the new
    run's planned engine command for run length and cadence). ok iff nothing differs beyond lock arm, light, labels,
    export path (data files hash equal) and engine commit."""
    a = json.loads((pathlib.Path(saved_dir) / "config.json").read_text())
    b = json.loads((pathlib.Path(new_dir) / "config.json").read_text())
    fa, fb = flat(a), flat(b)
    pc = engine_cmd(plan_rec)
    f32 = lambda x: np.asarray(x, float).astype(np.float32)
    items = {}

    def item(name, va, vb, eq=None, note=None):
        items[name] = {"saved": va, "new": vb, "equal": bool(va == vb) if eq is None else bool(eq)}
        if note:
            items[name]["note"] = note
    item("engine_git_commit", a.get("git_commit"), b.get("git_commit"), True,
         "listed; a reused run is from an older commit, made comparable by the reuse bit-identity (C3)")
    ha, hb = data_hash(a["state_dir"]), data_hash(b["state_dir"])
    sc_meta = (saved_sidecar or {}).get("state_meta_sha256")
    meta_now = sha(pathlib.Path(a["state_dir"]) / "meta.json")
    meta_ok = sc_meta is None or sc_meta == meta_now
    item("start_state_export_hash", ha, hb, ha == hb and meta_ok,
         "pos, types, bonds, e, events of the two exports; the saved run's export meta.json "
         + ("unchanged since the run (sidecar sha256)" if sc_meta == meta_now
            else "has no sidecar hash" if sc_meta is None else "CHANGED since the run"))
    rng = ("run_seed", "start_step", "reproducibility", "integrator", "steps_per_submit", "reorder_every",
           "workgroup_size", "subgroups")
    item("rng_keying_and_step_start", {k: a.get(k) for k in rng}, {k: b.get(k) for k in rng}, None,
         "Philox keyed by (run seed, step, atom id) (ADR-0014); the step counter starts at the export's step")
    for name, key in (("N", "N"), ("L", "L"), ("dt", "dt"), ("vents", "vents"), ("bath_T", "bath_classes"),
                      ("G0", "physics.G0"), ("kappa0", "physics.kappa0"), ("G1", "kinetic_lock.G1"),
                      ("G_x", "excitation.G_x")):
        va, vb = (fa.get(key), fb.get(key)) if "." in key else (a.get(key), b.get(key))
        item(name, va, vb)
    ea, eb = (a.get("excitation") or {}).get("Estar"), (b.get("excitation") or {}).get("Estar")
    item("Estar_f32", ea, eb, ea is not None and eb is not None and np.array_equal(f32(ea), f32(eb)))
    da, db = (a.get("kinetic_lock") or {}).get("dG"), (b.get("kinetic_lock") or {}).get("dG")
    item("dG_f32", "table", "table", da is not None and db is not None and np.array_equal(f32(da), f32(db)))
    item("run_length_steps", a.get("steps"), int(cmd_arg(pc, "--steps")))
    sp = snapshot_spacing(saved_dir)
    item("snapshot_cadence_steps", sp, [int(cmd_arg(pc, "--snapshot-every"))])
    item("hist_cadence_steps", (a.get("rxn_hist") or {}).get("hist_every"), int(cmd_arg(pc, "--hist-every")))
    item("n_obs", a.get("n_obs"), int(cmd_arg(pc, "--n-obs")))
    item("late_window_and_far_zone", {"late": list(TP_MAIN.late), "block": TP_MAIN.block, "ell_S": M.ELL_S,
                                      "r_e": M.R_E, "kept_late_snapshots": M.kept_complete(saved_dir)},
         {"late": list(TP_MAIN.late), "block": TP_MAIN.block, "ell_S": M.ELL_S, "r_e": M.R_E,
          "kept_late_snapshots": True}, None, "analysis constants shared by every arm (exp-013/015 code)")
    named_keys = {"N", "L", "dt", "physics.G0", "physics.kappa0", "kinetic_lock.G1", "excitation.G_x"}
    other = sorted(k for k in set(fa) | set(fb) if fa.get(k) != fb.get(k) and not allowed_key(k)
                   and k not in named_keys and not k.startswith(("excitation.Estar", "kinetic_lock.dG", "vents",
                                                                  "bath_classes")))
    allowed = sorted(k for k in set(fa) | set(fb) if fa.get(k) != fb.get(k) and allowed_key(k))
    ok = all(v["equal"] for v in items.values()) and not other
    return {"saved": str(saved_dir), "new": str(new_dir), "items": items, "other_config_mismatches":
            {k: [fa.get(k), fb.get(k)] for k in other[:30]}, "allowed_differences": allowed, "ok": bool(ok)}


# ============================================================================ smoke (GPU)
def rec(arm, chem, seed=1):
    r = arm_run(arm, chem, seed)
    return {**r, "reused": False, "start_step": START_STEP}


def chain_rec():
    return {"arm": "A9", "chem": CHAIN_CHEM, "seed": 1, "start_step": START_STEP, "steps": tstep(SMOKE_TAU),
            "light": False, "lock": "A", "G1": 9.0, "src13": "D9", "state": str(M.export_dir("D9", CHAIN_CHEM)),
            "id": "chain"}


def rxn_lines(p, n):
    with open(p, "rb") as f:
        return [f.readline() for _ in range(n)]


def cmd_smoke():
    """A2.3 (row 1) and C3–C5: reuse bit-identity, comparability, F(κ₀ = 1e30) ≡ A per chemistry, ledger closure
    and configs, determinism, the analysis pipeline and throughput. Writes runs/exp-016-smoke/smoke.json."""
    out = SMOKE_DIR
    out.mkdir(parents=True, exist_ok=True)
    for c in CHEMS:
        for a in ARMS:
            if not (export_dir(a, c) / "meta.json").exists():
                raise SystemExit(f"export missing {export_dir(a, c)}: run `build` first")
    refs = {(c, a): RUNS / arm_run(a, c)["id"] for c in REUSE_A for a in A_ARMS}
    ref_chain = RUNS / f"exp-013-c{CHAIN_CHEM}-D9"
    for p in list(refs.values()) + [ref_chain, EXP013_SMOKE_D9]:
        if not (p / "metrics.csv").exists():
            raise SystemExit(f"missing exp-013 evidence {p}")
    rep = {"git_commit": X.git_commit(), "engine_binary_mtime": time.ctime(BIN.stat().st_mtime), "checks": {}}
    ck = rep["checks"]
    sps = {}
    # batch 1 (C3 a): the four reused runs, REUSE_TAU at the main cadence
    rid = lambda a, c, tag="": f"{tag}{ARM_ID[a]}-c{c}"
    b1 = [(rec(a, c), rid(a, c, "reuse-")) for c in REUSE_A for a in A_ARMS]
    E.run_batch(b1, out, tstep(REUSE_TAU), hist_every=M.HIST_EVERY, snap_every=tstep(M.SNAP_TAU), cmd=engine_cmd)
    st = [START_STEP + 1000 * k for k in range(REUSE_TAU + 1)]
    reuse = {"runs": {}, "tau": REUSE_TAU, "note": "C3: the saved runs hold rows every 1000 steps and no early "
                                                   "snapshots, so 200 steps cannot be compared; 25 τ instead"}
    for (r, d), (c, a) in zip(b1, [(c, a) for c in REUSE_A for a in A_ARMS]):
        ref = refs[(c, a)]
        nl = len((out / d / "rxn_hist.jsonl").read_bytes().splitlines())
        x = {"vs": str(ref), "saved_commit": json.loads((ref / "config.json").read_text()).get("git_commit"),
             "metrics_rows": W.compare_csv(out / d / "metrics.csv", ref / "metrics.csv", st),
             "ledger_rows": W.compare_csv(out / d / "ledger.csv", ref / "ledger.csv", st),
             "rxn_hist_lines": nl, "rxn_hist_identical": nl >= 2 and rxn_lines(out / d / "rxn_hist.jsonl", nl)
             == rxn_lines(ref / "rxn_hist.jsonl", nl),
             "config_vs_saved": W.config_equal_to_ref(out / d, ref), "config_errors": check_config(r, out / d)}
        x["identical"] = bool(x["metrics_rows"]["identical"] and x["ledger_rows"]["identical"]
                              and x["rxn_hist_identical"] and x["config_vs_saved"]["ok"] and not x["config_errors"])
        for k in ("metrics_rows", "ledger_rows"):
            x[k] = {kk: x[k][kk] for kk in ("n_steps", "n_columns", "n_mismatches", "mismatches", "missing_steps",
                                             "identical")}
        reuse["runs"][f"{c} {ARM_NAME[a]}"] = x
    # batch 2: 1007 N-F9, N-F0, N-F9 again (determinism), and the C3 (b) chain run, 20 τ smoke cadence
    sm_steps = tstep(SMOKE_TAU)
    b2 = [(rec("F9", PILOT_CHEM), "NF9"), (rec("F0", PILOT_CHEM), "NF0"), (rec("F9", PILOT_CHEM), "NF9-dup"),
          (chain_rec(), "chain-D9-c1003")]
    E.run_batch(b2, out, sm_steps, cmd=engine_cmd)
    # batch 3: 1007 N-A9, N-A0 (pipeline) and 1016's F twins (comparability)
    b3 = [(rec("A9", PILOT_CHEM), "NA9"), (rec("A0", PILOT_CHEM), "NA0"), (rec("F9", 1016), rid("F9", 1016)),
          (rec("F0", 1016), rid("F0", 1016))]
    E.run_batch(b3, out, sm_steps, cmd=engine_cmd)
    for _, d in b2 + b3:
        sps[d] = Z.engine_sps(out / d)
    # C3 (b): positions, bonds, e via exp-013's own smoke run
    st20 = [START_STEP + 1000 * k for k in range(SMOKE_TAU + 1)]
    h_new, h_ref = Z.final_hashes(out / "chain-D9-c1003"), Z.final_hashes(EXP013_SMOKE_D9)
    chain = {"state_hash_vs_exp013_smoke_D9": {"new": h_new, "ref": h_ref, "identical": h_new == h_ref},
             "rxn_hist_bytes_identical": (out / "chain-D9-c1003" / "rxn_hist.jsonl").read_bytes()
             == (EXP013_SMOKE_D9 / "rxn_hist.jsonl").read_bytes(),
             "rows_vs_exp013_c1003_D9": {k: W.compare_csv(out / "chain-D9-c1003" / f, ref_chain / f, st20)["identical"]
                                         for k, f in (("metrics", "metrics.csv"), ("ledger", "ledger.csv"))},
             "link_exp013_smoke_to_main_run": {k: W.compare_csv(EXP013_SMOKE_D9 / f, ref_chain / f, st20)["identical"]
                                               for k, f in (("metrics", "metrics.csv"), ("ledger", "ledger.csv"))},
             "config_vs_exp013_c1003_D9": W.config_equal_to_ref(out / "chain-D9-c1003", ref_chain)["ok"]}
    chain["identical"] = bool(chain["state_hash_vs_exp013_smoke_D9"]["identical"] and chain["rxn_hist_bytes_identical"]
                              and all(chain["rows_vs_exp013_c1003_D9"].values())
                              and all(chain["link_exp013_smoke_to_main_run"].values())
                              and chain["config_vs_exp013_c1003_D9"])
    reuse["state_chain_c1003"] = chain
    reuse["identical"] = bool(all(v["identical"] for v in reuse["runs"].values()) and chain["identical"])
    rep["reuse"] = reuse
    ck["(1) reuse: 1007, 1016 × N-A9, N-A0 rerun at this commit ≡ the saved exp-013 runs (26 metrics + ledger rows, "
       "rxn_hist lines, E*/ΔG f32); pos, bonds, e, snapshots, rxn_hist ≡ exp-013's smoke via c1003 (C3)"] = \
        reuse["identical"]
    # comparability table (C4)
    twin = {(PILOT_CHEM, "A9"): out / "NF9", (PILOT_CHEM, "A0"): out / "NF0", (1016, "A9"): out / rid("F9", 1016),
            (1016, "A0"): out / rid("F0", 1016)}
    comp = {}
    for (c, a), ref in refs.items():
        sc = M.read_sidecar(ref)
        fa = "F9" if a == "A9" else "F0"
        comp[f"{c} {ARM_NAME[a]}"] = {
            "vs_rerun_same_arm": comparability(ref, out / rid(a, c, "reuse-"), arm_run(a, c), sc),
            f"vs_new_{ARM_NAME[fa]}": comparability(ref, twin[(c, a)], arm_run(fa, c), sc)}
    rep["comparability"] = comp
    comp_ok = all(v["ok"] for x in comp.values() for v in x.values())
    ck["(2) comparability (A2.3): each reused exp-013 run against its rerun and its new F twin; nothing differs "
       "beyond lock arm, light flag, labels and engine commit (C4)"] = comp_ok
    # F(κ₀ = 1e30) ≡ A and F ≡ A up to a capped Λ, per chemistry (C5)
    fa_res = {str(c): E.fa_identity(out, c, recs=(rec("A0", c), rec("F0", c)), cmd=engine_cmd) for c in CHEMS}
    for c in CHEMS:
        for a in ("A0", "F0", "F0nocap"):
            shutil.rmtree(out / f"step-{a}-c{c}" / "snapshots", ignore_errors=True)
    rep["fa_identity"] = {"chems": fa_res, "nocap_pass": all(v["nocap_control"]["pass"] for v in fa_res.values()),
                          "pass": all(v["pass"] for v in fa_res.values())}
    ck["(3) F with κ₀ = 1e30 ≡ A bit for bit over 200 steps, light off, for each of 1007, 1016, 1043; F0 ≡ A0 up to "
       "the first capped Λ, every divergence traced to Λ > κ₀ (C5)"] = rep["fa_identity"]["pass"]
    # ledgers and configs of every smoke run
    led, cfgs = {}, {}
    for r, d in b1 + b2 + b3:
        led[d] = E.ledger15(out / d, r["state"], light=False)
        cfgs[d] = check_config(r, out / d)
    # the 200-step identity runs are shorter than one profile block, so the nominal closure (exp012c.load_run) does
    # not apply; they must keep the engine's own ledger (progress ledger_error 0, every ledger.csv row ok)
    led_step = {}
    for c in CHEMS:
        for a, d in (("A0", f"step-A0-c{c}"), ("F0", f"step-F0-c{c}"), ("F0", f"step-F0nocap-c{c}")):
            v = M.ledger_check(out / d, rec(a, c)["state"])
            led_step[d] = {"progress_ledger_error_0": v.get("progress_ledger_error_0"),
                           "ledger_csv_all_ok": v.get("ledger_csv_all_ok"),
                           "ok": bool(v.get("progress_ledger_error_0") and v.get("ledger_csv_all_ok"))}
            if "nocap" not in d:
                cfgs[d] = check_config(rec(a, c), out / d)
    rep["ledger"] = {"closure_abs_diff": {d: v["strict"]["closure_abs_diff"] for d, v in led.items()},
                     "tol": CLOSURE_TOL, "detail": led, "step_runs_engine_ledger": led_step,
                     "config_errors": {d: v for d, v in cfgs.items() if v},
                     "engine_spec": {d: json.loads((out / d / "config.json").read_text()).get("spec_version")
                                     for d in list(led) + list(led_step)},
                     "export_spec": {d: json.loads((out / d / "config.json").read_text()).get("export_spec_version")
                                     for d in list(led) + list(led_step)}}
    rep["ledger"]["ok"] = bool(all(v["ok"] for v in led.values()) and all(v["ok"] for v in led_step.values())
                               and not any(cfgs.values()))
    ck["(4) ledgers close (≤ 2e-11 kT, exp-014 light-off checks) on every 20/25 τ smoke run; the 200-step runs keep "
       "the engine ledger; configs match the arm (F: v0.4-draft, export v0.6-draft-F, κ₀ cap 3; A: v0.4)"] = \
        rep["ledger"]["ok"]
    h1, h2 = Z.final_hashes(out / "NF9"), Z.final_hashes(out / "NF9-dup")
    rep["determinism"] = {"ok": h1 == h2, "NF9": h1, "NF9_dup": h2}
    ck["(5) determinism: concurrent N-F9 ≡ N-F9-dup (final pos, bonds, e, snapshots, event totals)"] = \
        rep["determinism"]["ok"]
    # pipeline on the 20 τ runs of 1007
    try:
        ci = E.ci15(PILOT_CHEM)
        runs = {}
        for a, d in (("F9", "NF9"), ("F0", "NF0"), ("A9", "NA9"), ("A0", "NA0")):
            r = rec(a, PILOT_CHEM)
            runs[a] = summarise_run({"rdir": str(out / d), "state": r["state"], "ci": ci, "tp": TP_SMOKE,
                                     "start_step": START_STEP, "census": True,
                                     "rec": {k: r[k] for k in ("arm", "chem", "seed", "state", "light", "src13",
                                                               "start_step", "lock")}})
        res = analyse_chem(PILOT_CHEM, ci, runs, TP_SMOKE, E.SURV_LAGS_SMOKE)
        E.plots({PILOT_CHEM: res}, out / "media", TP_SMOKE)
        pr = pilot_from(runs, TP_SMOKE)
        rep["pipeline"] = {"ok": True, **M.strip({
            "storage": {k: res["storage"][k] for k in ("delta", "delta_in_bonds", "z", "items", "stock_means",
                                                        "far_pair_bonds_mean", "n_sc_A0")},
            "check_ok": res["check_ok"], "S100": {a: res["S100"][a].get("S") for a in ARMS},
            "census": {a: {k: res["census"][a].get(k) for k in ("n_instances", "Lam_sum_mean", "Lam_eff_mean",
                                                                 "P_Lam_gt_k0")} for a in ARMS},
            "survival_by_lambda_F9": res["survival_by_lambda"]["F9"],
            "channels": {a: {k: res["channels"][a].get(k) for k in ("births", "losses", "coupled_forms",
                                                                     "plain_forms")} for a in ARMS},
            "excited_fraction_far_late_F9": res["descriptive"]["excited_fraction_far_late"].get("F9"),
            "F0_minus_A0_far_bonds": res["descriptive"]["F_slowdown_F0_minus_A0"]["far_bonds_all_pairs"],
            "pilot_rule_on_smoke": pr, "pilot_verdict_on_smoke": pilot_verdict(pr),
            "snapshot_errors": res["snapshot_errors"], "config_errors": res["config_errors"]})}
        rep["pipeline"]["ok"] = bool(res["check_ok"])
    except Exception as e:
        import traceback
        rep["pipeline"] = {"ok": False, "error": repr(e), "trace": traceback.format_exc()}
    ck["(6) analysis pipeline runs on the 20 τ smoke runs of 1007 (scaled plan), check_ok"] = rep["pipeline"]["ok"]
    pj = float(np.mean([v for v in sps.values() if v]))
    hrs = lambda nruns: round(math.ceil(nruns / MAX_JOBS) * tstep(RUN_TAU) / pj / 3600, 2)
    rep["throughput"] = {"per_job_engine_median_steps_per_s": sps, "per_job_mean_steps_per_s": round(pj, 1),
                         "jobs_concurrent": 4, "projected_hours": {
                             "pilot_2_runs": round(tstep(RUN_TAU) / pj / 3600, 2), "main_6_runs": hrs(6),
                             "seed2_per_storer_4_runs": hrs(4), "seed2_all_3_storers_12_runs": hrs(12)},
                         "note": "4 concurrent light-off jobs; the pilot's 2 jobs run at least as fast"}
    rep["pass"] = all(ck.values())
    (out / "smoke.json").write_text(json.dumps(M.strip(rep), indent=1, default=float))
    print(json.dumps(M.strip({k: rep[k] for k in ("checks", "throughput", "pass")}), indent=1, default=float))
    print(json.dumps(M.strip({
        "reuse": {k: {kk: v.get(kk) for kk in ("identical", "saved_commit", "rxn_hist_lines")}
                  for k, v in reuse["runs"].items()} | {"chain_c1003": chain["identical"]},
        "comparability": {k: {kk: (vv["ok"], list(vv["other_config_mismatches"]),
                                   [n for n, it in vv["items"].items() if not it["equal"]]) for kk, vv in v.items()}
                          for k, v in comp.items()},
        "fa_identity": {c: {"nocap": v["nocap_control"]["pass"], "case": v.get("case")} for c, v in fa_res.items()},
        "closure_max": max(v for v in rep["ledger"]["closure_abs_diff"].values() if v is not None),
        "engine_spec": rep["ledger"]["engine_spec"]}), indent=1, default=float))
    return rep["pass"]


# ============================================================================ selftest (CPU)
def cmd_selftest():
    t0 = time.time()
    res = []

    def check(name, cond, info=""):
        res.append((name, bool(cond), info))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)

    tp = TP_MAIN
    # --- chemistries and arms
    check("chemistries = the exp-015 storers 1007, 1016, 1043; unverified 1029, 1062, 1099 not run",
          CHEMS == (1007, 1016, 1043) and set(UNVERIFIED) == set(E.SELF_CAT) - set(CHEMS) and PILOT_CHEM == 1007)
    check("primary pairs = exp-015's (ci15 asserts them)", all(tuple(E.ci15(c)["pairs"][0]) == PRIMARY[c] == E.PRIMARY[c]
                                                               for c in CHEMS), str(PRIMARY))
    check("arms: N-F9/N-F0 arm F, N-A9/N-A0 arm A, G1 9/0, all light off, ids NF9…NA0",
          [ARM_NAME[a] for a in ARMS] == ["N-F9", "N-F0", "N-A9", "N-A0"]
          and all(arm_run(a, c)["light"] is False for a in ARMS for c in CHEMS)
          and [ARM_LOCK[a] for a in ARMS] == ["F", "F", "A", "A"] and [ARM_G1[a] for a in ARMS] == [9.0, 0.0, 9.0, 0.0])
    for c in REUSE_A:
        for a in A_ARMS:
            r = arm_run(a, c)
            src = ARM_SRC13[a]
            check(f"reuse: {c} {ARM_NAME[a]} = exp-013-c{c}-{src} (export exp-013-exports/{src}-c{c}), read only",
                  r["reused"] and r["id"] == f"exp-013-c{c}-{src}" and r["state"].endswith(f"exp-013-exports/{src}-c{c}")
                  and r["r13"]["id"] == r["id"])
    r9, r0 = arm_run("A9", 1043), arm_run("A0", 1043)
    check("1043 N-A9/N-A0: NEW exp-016-c1043-NA9/NA0 from exp-013's D9/D0-c1043 export",
          not r9["reused"] and r9["id"] == "exp-016-c1043-NA9" and r9["state"].endswith("exp-013-exports/D9-c1043")
          and not r0["reused"] and r0["id"] == "exp-016-c1043-NA0" and r0["state"].endswith("exp-013-exports/D0-c1043"))
    r = arm_run("F9", 1016)
    check("F arms: NEW exp-016-c<s>-NF9/NF0 from runs/exp-016-exports/NF9-c<s>, lock F",
          not r["reused"] and r["id"] == "exp-016-c1016-NF9" and r["state"].endswith("exp-016-exports/NF9-c1016")
          and r["lock"] == "F" and arm_run("F0", 1007)["state"].endswith("exp-016-exports/NF0-c1007"))
    r = arm_run("A9", 1007, seed=2)
    check("seed 2: every arm new (…s2), 1007 N-A9 seed 2 from exp-013's D9 export",
          not r["reused"] and r["id"] == "exp-016-c1007-NA9s2" and r["state"].endswith("exp-013-exports/D9-c1007"))
    pp, pm = plan("pilot"), plan("main")
    check("plans: pilot = 1007 N-F9, N-F0; main = 1016 × N-F9, N-F0 + 1043 × all four (6); 8 new seed-1 runs",
          [(x["chem"], x["arm"]) for x in pp] == [(1007, "F9"), (1007, "F0")]
          and sorted((x["chem"], x["arm"]) for x in pm) == sorted([(1016, "F9"), (1016, "F0")]
                                                                  + [(1043, a) for a in ARMS])
          and len({x["id"] for x in pp + pm}) == 8 and all(not x["reused"] for x in pp + pm)
          and all(x["start_step"] == 700_000 and x["steps"] == 3_000_000 for x in pp + pm))
    p2 = plan("seed2", [1007, 1043], needed=[1007, 1043])
    check("seed2: four arms per chemistry, all new; refuses unknown, empty, and non-storers when known (A2.6, C8)",
          len(p2) == 8 and all(x["id"].endswith("s2") for x in p2)
          and E._raises(lambda: plan("seed2", [1029])) and E._raises(lambda: plan("seed2", []))
          and E._raises(lambda: plan("seed2", [1016], needed=[1007])) and len(plan("seed2", [1016], needed=None)) == 4)
    tmpd = pathlib.Path(tempfile.mkdtemp())
    (tmpd / "result.json").write_text(json.dumps({"seed2": {"needed": [1007]}}))
    check("seed2_needed reads result.json's seed-1 storers; None without a result",
          seed2_needed(tmpd / "result.json") == [1007] and seed2_needed(tmpd / "none.json") is None)
    shutil.rmtree(tmpd)
    c1, c2 = engine_cmd(pp[0]), engine_cmd(p2[0])
    check("engine command: experiment exp-016, exp-013 cadence (hist 25000, snapshots 10000), --run-seed 2 only for "
          "seed 2, state = the F export", cmd_arg(c1, "--experiment") == "exp-016" and "--run-seed" not in c1
          and cmd_arg(c1, "--hist-every") == "25000" and cmd_arg(c1, "--snapshot-every") == "10000"
          and cmd_arg(c2, "--run-seed") == "2" and cmd_arg(c1, "--state").endswith("exp-016-exports/NF9-c1007"))
    check("status / log / sidecar paths are exp-016's own", STATUS.name == "exp-016-runner.json"
          and LOG_ROOT.name == "exp-016-logs" and SIDECAR not in (E.SIDECAR, W.SIDECAR, M.SIDECAR) and EXP_ID == "exp-016")
    tmpd = pathlib.Path(tempfile.mkdtemp())
    check("is_done: a new run without a sidecar is not done", not is_done(arm_run("F9", 1007), tmpd))
    shutil.rmtree(tmpd)
    # --- config checks (C1)
    tmpd = pathlib.Path(tempfile.mkdtemp())

    def cfg_errs(arm, mut=None):
        lock = ARM_LOCK[arm]
        cfg, meta = W.good_cfg(False, ARM_G1[arm], arm=lock)
        cfg["spec_version"], cfg["export_spec_version"] = ENGINE_SPEC[lock], EXPORT_SPEC[lock]
        cfg["kinetic_lock"]["kappa0_cap"] = KAPPA0 if lock == "F" else None
        if mut:
            mut(cfg)
        rd, sd = W.write_cfg(tmpd / str(len(res)) / str(np.random.randint(1 << 30)), cfg, meta)
        return check_config({"arm": arm, "chem": 1003, "seed": 1, "state": str(sd), "start_step": START_STEP}, rd)
    check("config: correct N-F9, N-F0, N-A9, N-A0 pass", not any(cfg_errs(a) for a in ARMS),
          str([cfg_errs(a) for a in ARMS]))
    check("config: F arm run with arm A fails; A arm run with arm F fails",
          bool(cfg_errs("F9", lambda c: c["kinetic_lock"].update(arm="A")))
          and bool(cfg_errs("A0", lambda c: c["kinetic_lock"].update(arm="F"))))
    check("config (C1): F with engine label v0.4 or export label v0.6-draft-FL fails; A with v0.4-draft fails; "
          "F without the κ₀ cap fails",
          bool(cfg_errs("F9", lambda c: c.update(spec_version="v0.4")))
          and bool(cfg_errs("F0", lambda c: c.update(export_spec_version=E.SPEC_FL)))
          and bool(cfg_errs("A9", lambda c: c.update(spec_version="v0.4-draft")))
          and bool(cfg_errs("F9", lambda c: c["kinetic_lock"].update(kappa0_cap=None))))
    check("config: light on fails; G1 0 in N-F9 fails; run seed 2 in a seed-1 arm fails",
          bool(cfg_errs("F0", lambda c: c.update(law_light=True, light={"T_L": 3.0})))
          and bool(cfg_errs("F9", lambda c: c["kinetic_lock"].update(G1=0.0)))
          and bool(cfg_errs("A9", lambda c: c.update(run_seed=2))))
    shutil.rmtree(tmpd)
    # --- export meta (C2)
    sm = {"spec_version": "v0.4", "physics": {"G1": 9.0, "G_x": 10.0, "kappa0": 3.0},
          "physics_overrides": {"G_x": 10.0}, "Estar": [3.0], "law_excitation": True, "kinetic_lock_arm": "A",
          "experiment": "exp-013", "condition": "D9"}
    mf = f_meta(sm, "F9", "/x")
    check("F export meta: arm F, label v0.6-draft-F, experiment exp-016, light off; nothing else changes",
          not f_meta_errors(mf, sm, 9.0) and mf["kinetic_lock_arm"] == "F" and mf["spec_version"] == SPEC_F
          and not mf.get("law_light") and mf["physics"] == sm["physics"])
    bad = {**mf, "physics": {**mf["physics"], "T_L": 3.0}, "law_light": True}
    check("F export meta: a light law or a physics change is caught; G1 mismatch is caught",
          bool(f_meta_errors(bad, sm, 9.0)) and bool(f_meta_errors({**mf, "physics": {**mf["physics"], "G0": 5.0}}, sm, 9.0))
          and bool(f_meta_errors(mf, sm, 0.0)))
    # --- pilot rule (README + A2.4, C6)
    check("pilot: bonds 20 ≤ 18 + 5, S 0.10, P 0.30 → stop (row 4)",
          pilot_eval(20.0, 18.0, 0.10, 0.30)["stop"] and "STOP" in pilot_verdict(pilot_eval(20.0, 18.0, 0.10, 0.30)))
    check("pilot: bonds exactly A9 + 5 counts as ≤ (stop); A9 + 5.01 → continue",
          pilot_eval(23.0, 18.0, 0.1, 0.3)["stop"] and not pilot_eval(23.01, 18.0, 0.1, 0.3)["stop"])
    check("pilot: S 0.16 > 0.15 → continue; S None counts as ≤ 0.15 (flagged)",
          not pilot_eval(10.0, 18.0, 0.16, 0.3)["stop"] and pilot_eval(10.0, 18.0, None, 0.3)["stop"]
          and pilot_eval(10.0, 18.0, None, 0.3)["S100_none"])
    pu = pilot_eval(10.0, 18.0, 0.1, 0.049)
    check("pilot A2.4: N-A9 P(Λ > κ₀) 0.049 < 5 % → uninformative, no stop, verdict 'run main'; 0.05 → stop",
          pu["uninformative"] and not pu["stop"] and "run main" in pilot_verdict(pu)
          and pilot_eval(10.0, 18.0, 0.1, 0.05)["stop"] and not pilot_eval(10.0, 18.0, 0.1, None)["stop"])
    check("pilot: N-A9 missing → incomplete, never stops; continue verdict when not met",
          not pilot_eval(10.0, None, 0.0, 0.3)["stop"] and pilot_verdict(pilot_eval(10.0, None, 0.0, 0.3)) == "incomplete pilot"
          and pilot_verdict(pilot_eval(40.0, 18.0, 0.5, 0.3)).startswith("continue"))
    # --- rows (README + A2)
    stores = lambda k: {c: i < k for i, c in enumerate(CHEMS)}
    okr = {c: {"confirms": True} for c in CHEMS}
    nostop = pilot_eval(40.0, 18.0, 0.5, 0.3)
    check("rows: row 1 beats everything (also a pilot stop)", decide(False, nostop, stores(3), okr)["row"] == 1
          and decide(False, pilot_eval(1.0, 18.0, 0.0, 0.3), stores(0), okr)["row"] == 1)
    check("rows: pilot stop → row 4 without the rest", decide(True, pilot_eval(1.0, 18.0, 0.0, 0.3), {}, {})["row"] == 4)
    check("rows: 3 of 3 store and replicate → row 2 (v0.6 = v0.4 + F); 2 → 3; 1 → 3; 0 → 4",
          decide(True, nostop, stores(3), okr)["row"] == 2 and "v0.4 + F (one law" in decide(True, nostop, stores(3), okr)["action"]
          and decide(True, nostop, stores(2), okr)["row"] == 3 and decide(True, nostop, stores(1), okr)["row"] == 3
          and decide(True, nostop, stores(0), okr)["row"] == 4)
    d = decide(True, nostop, stores(3), {**okr, 1016: {"confirms": False}})
    check("rows: 3 seed-1 storers, one replicate fails → 2 → row 3", d["row"] == 3 and d["replicate_failed"] == [1016]
          and d["storing"] == [1007, 1043])
    d = decide(True, nostop, stores(3), {1007: {"confirms": True}})
    check("rows: missing replicates → pending, provisional row 2", d["row"] is None and d["seed2_needed"] == [1016, 1043]
          and d["provisional_if_all_confirm"]["row"] == 2)
    check("rows: UNVERIFIED chemistries never count; uninformative pilot is flagged",
          decide(True, nostop, {**stores(2), 1029: True, 1062: True}, okr)["row"] == 3
          and decide(True, pilot_eval(10.0, 18.0, 0.1, 0.01), stores(0), okr).get("pilot_uninformative")
          and decide(True, nostop, stores(0), okr)["unverified_non_storers"] == [1029, 1062, 1099])
    # --- comparability (C4) on synthetic run directories
    tmpd = pathlib.Path(tempfile.mkdtemp())
    exd = tmpd / "export"
    exd.mkdir()
    for f in DATA_FILES:
        (exd / f).write_bytes(f.encode())
    (exd / "meta.json").write_text("{}")
    base = {"N": 10000, "L": 158.1, "dt": 0.001, "vents": [{"T": 3.0}] * 4, "bath_classes": {"T": [1.0, 3.0]},
            "physics": {"G0": 4.0, "kappa0": 3.0}, "excitation": {"G_x": 10.0, "Estar": [3.6704344477682143]},
            "kinetic_lock": {"arm": "A", "G1": 9.0, "dG": [[9.0]], "kappa0_cap": None}, "run_seed": 1,
            "start_step": 700000, "reproducibility": "bit-exact", "integrator": "lm", "steps": 3000000, "n_obs": 1000,
            "rxn_hist": {"hist_every": 25000, "nbins": 20}, "state_dir": str(exd), "git_commit": "a", "spec_version": "v0.4",
            "run_id": "x", "workgroup_size": 128}

    def rdir(name, cfg, snaps=None):
        d = tmpd / name
        (d / "snapshots").mkdir(parents=True)
        (d / "config.json").write_text(json.dumps(cfg))
        for s in snaps or sorted(M.keep_steps()):          # the late-window keep set (151 snapshots)
            (d / "snapshots" / f"pos_{s}.f32").write_bytes(b"")
            (d / "snapshots" / f"bonds_{s}.i32").write_bytes(b"")
        return d
    saved = rdir("saved", base)
    newF = {**json.loads(json.dumps(base)), "git_commit": "b", "spec_version": "v0.4-draft", "steps": 20000,
            "export_spec_version": SPEC_F, "rxn_hist": {"hist_every": 5000, "nbins": 20}, "run_id": "NF9"}
    newF["kinetic_lock"].update(arm="F", kappa0_cap=3.0)
    cp = comparability(saved, rdir("newF", newF), arm_run("F9", 1007))
    check("comparability: an F twin differing only in arm, cap, labels, commit, smoke length/cadence → ok; the plan "
          "supplies run length 3e6 and cadence 10000/25000", cp["ok"] and cp["items"]["run_length_steps"]["equal"]
          and cp["items"]["snapshot_cadence_steps"]["equal"] and cp["items"]["hist_cadence_steps"]["equal"],
          str([n for n, it in cp["items"].items() if not it["equal"]] + list(cp["other_config_mismatches"])))
    bG = json.loads(json.dumps(newF))
    bG["physics"]["G0"] = 4.5
    bE = json.loads(json.dumps(newF))
    bE["excitation"]["Estar"] = [3.67043]
    bO = {**json.loads(json.dumps(newF)), "n_check": 500}
    cO = comparability(saved, rdir("bO", bO), arm_run("F9", 1007))
    check("comparability: G0 change, E* change at f32, or any other config field (n_check) → mismatch",
          not comparability(saved, rdir("bG", bG), arm_run("F9", 1007))["ok"]
          and not comparability(saved, rdir("bE", bE), arm_run("F9", 1007))["ok"]
          and not cO["ok"] and "n_check" in cO["other_config_mismatches"])
    check("comparability: saved snapshot spacing ≠ the plan's 10000 → mismatch",
          not comparability(rdir("s5", base, (2200000, 2205000)), rdir("nF2", newF), arm_run("F9", 1007))["ok"])
    shutil.rmtree(tmpd)
    # --- reused exp-013 runs (if present): done, config, ledger closure ≤ 2e-11
    for c in REUSE_A:
        for a in A_ARMS:
            r = arm_run(a, c)
            rd = RUNS / r["id"]
            if not (rd / "config.json").exists():
                continue
            led = E.ledger15(rd, r["state"], light=False)
            check(f"reused {r['id']}: done, config = arm A light off v0.4 (exp-016 check), ledger closes ≤ 2e-11 kT",
                  is_done(r) and not check_config(r, rd) and led["ok"],
                  f"closure {led['strict']['closure_abs_diff']:.2e} cfg {check_config(r, rd)}")
    # --- analyse_chem light off (synthetic)
    cis_ = {"K": 3, "pairs": [(0, 1), (1, 2)], "scarce": [0, 1], "fractions": [0.2, 0.3, 0.5], "valence": [1, 2, 2],
            "Estar": [3.0, 5.0, 7.0]}
    rng = np.random.Generator(np.random.PCG64(77))
    runs = E.synth_runs(rng, tp, cis_, {"F9": 0.10, "F0": 0.02, "A9": 0.03, "A0": 0.02}, noise=0.001)
    for a in ARMS:
        runs[a]["final_exc"]["far_unbonded"]["k"] = [250] * 3      # would fail exp-015's dilute check
    out = analyse_chem(1007, cis_, runs, tp)
    check("analyse_chem (light off): exp-015's Δ ≈ 0.07, stores; no dilute check (passes though excitation is far "
          "from p*); no light line; spec labels v0.6-draft-F / v0.4",
          abs(out["storage"]["delta"] - 0.07) < 0.002 and out["stores"] and out["check_ok"]
          and out["dilute_check_F0"] is None and "Q_light" not in out["descriptive"]["light"]["F9"]
          and out["spec_labels"]["F9"] == SPEC_F and out["spec_labels"]["A0"] == "v0.4")
    check("analyse_chem: S(100), census, survival by Λ (10, 30 τ), F0 − A0 far bonds, channels present",
          set(out["S100"]) == set(ARMS) and out["census"]["A9"]["n_instances"] > 0
          and set(out["survival_by_lambda"]["F9"]) == {"10", "30"}
          and "far_bonds_all_pairs" in out["descriptive"]["F_slowdown_F0_minus_A0"]
          and f0_a0_shift(runs, tp)["mean"] == out["descriptive"]["F_slowdown_F0_minus_A0"]["far_bonds_all_pairs"]["mean"])
    pr = pilot_from(runs, tp)
    check("pilot_from: far primary bonds of N-F9 and N-A9, N-F9 S(100), N-A9 P(Λ > κ₀) on synthetic runs",
          pr["complete"] and pr["far_primary_bonds"]["N-F9"] > pr["far_primary_bonds"]["N-A9"] and not pr["stop"])
    # --- exports (if built)
    for c in CHEMS:
        for arm in ARMS:
            errs = check_export(arm, c)
            if errs is None:
                continue
            check(f"export {ARM_NAME[arm]}-c{c} ({'exp-016 F' if ARM_LOCK[arm] == 'F' else 'exp-013 D'}): "
                  f"{'byte copies, meta = arm F + labels, ' if ARM_LOCK[arm] == 'F' else ''}as preregistered",
                  not errs, "; ".join(errs))
    bj = EXPORTS / "build.json"
    if bj.exists():
        orc = [e for e in json.loads(bj.read_text())["exports"] if "oracle" in e]
        check(f"build: the oracle's sim_from_export saw arm F, light off, G1, G_x 10, κ₀ 3 ({len(orc)} built last)",
              all(e["oracle"]["lock_arm"] == "F" and not e["oracle"]["law_light"] and e["oracle"]["G1"] == ARM_G1[e["arm"]]
                  and e["oracle"]["G_x"] == M.G_X and e["oracle"]["kappa0"] == KAPPA0 for e in orc))
    n_fail = sum(1 for _, ok, _ in res if not ok)
    print(f"selftest: {len(res) - n_fail}/{len(res)} passed in {time.time() - t0:.1f}s")
    return n_fail == 0


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    sub.add_parser("selftest")
    sub.add_parser("smoke")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=("pilot", "main", "seed2"))
    p.add_argument("--chems", default=None, help="seed2: comma-separated chemistry seeds (seed-1 storers only)")
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--out")
    p.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.cmd == "build":
        sys.exit(0 if cmd_build(a.force) else 1)
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest() else 1)
    elif a.cmd == "smoke":
        sys.exit(0 if cmd_smoke() else 1)
    elif a.cmd == "run":
        if a.jobs > MAX_JOBS:
            print(f"--jobs {a.jobs} capped at {MAX_JOBS}", flush=True)
        chems = [int(x) for x in a.chems.split(",")] if a.chems else None
        sys.exit(0 if cmd_run(a.set, a.jobs, chems) else 1)
    elif a.cmd == "status":
        cmd_status()
    elif a.cmd == "analyze":
        if a.pilot:
            cmd_analyze_pilot(a.out, jobs=a.jobs)
        else:
            cmd_analyze(a.out, jobs=a.jobs)


if __name__ == "__main__":
    main()
