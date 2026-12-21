"""exp-019 "Do worlds with many free partners store much more, and does that build anything?" on the GPU engine, as
preregistered in lab/experiments/exp-019-free-partners/README.md with its pre-run amendment A1. Spec v0.6, density 0.4, no law or constant changes.
A thin layer over exp018.py (T18), exp015.py (E), exp014.py (W), exp013.py (M) and exp-017's analyze.py (O17).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp019.py build                        # CPU: F9/F0 exports of the six chemistries
    $PY engine/tools/exp019.py smoke                        # GPU: 25 τ of F9 twice, 1115
    $PY engine/tools/exp019.py run --set main --jobs 4      # GPU: 12 x 3000 τ, resumable
    $PY engine/tools/exp019.py analyze [--out DIR] [--jobs N]   # result.json; lists what seed2 and long need
    $PY engine/tools/exp019.py run --set seed2 --jobs 4 [--targets 1115,1103:long]   # default: result.json
    $PY engine/tools/exp019.py run --set long --jobs 4 [--targets 1115]              # 6000 τ, default: result.json
    $PY engine/tools/exp019.py status | selftest
    $PY engine/tools/exp019.py validate                     # CPU: the measurements on exp-015's 1034 and 1007 runs
    $PY engine/tools/exp019.py exp018 [--density 0.4]       # CPU: A1.2's patch rule on exp-018 (after its analyze)

Detached: nohup caffeinate -i $PY engine/tools/exp019.py run --set main --jobs 4 >/dev/null 2>&1 &
  (runner log runs/exp-019-<set>.stdout, status runs/exp-019-runner.json, engine logs runs/exp-019-logs/).
GPU commands (run, smoke) need the Metal device: outside the Claude Code sandbox. READ-ONLY on every other experiment.

Interpretations of the README (decided before any run; the lead may overrule):
  G1  Far, blocks, AR(1) z, composition standard (F0's far type fractions) and "relative" (/ |mean F0|): exp-018's.
  G2  "Without the storage pairs" leaves out the bonds of EVERY storage-capable pair of the chemistry (1102 and 1103
      have two), as O1 and O3 always did. Stock, clusters and C use the README's pair only.
  G3  O2: molecules = connected components of the bonds counted, bond-weighted mean size over molecules with a far
      centroid; without the storage pairs and with them. Both must pass with one sign (A1.3): stored bonds that only
      use up valence shrink the other molecules, and that is not organisation.
  G4  C: neighbours are stored far bonds with midpoints < 5σ apart whose atoms belong to different molecules
      (components of ALL bonds). The random far atoms are counted under the same exclusion. With more stored bonds than
      far atoms of the scarce type, the reference uses all those atoms, scaled by the number of pairs. A1.2: F9's
      C counts only against F0's. F0 gives no usable C when it has no random pair, or when none of its stored bonds are
      neighbours in any snapshot (C = 0, whose bootstrap interval [0, 0] is not an error estimate).
  G5  Clusters: the graph of the far stored bonds alone (bonds sharing an atom are linked); sizes in bonds.
  G6  Still rising: mean S of the last 5 blocks > 1.2 x mean S of the 15 blocks (and > 0). A rerun is asked for only if
      it can make a third chemistry pass (A1.5).
  G7  A long run replaces the 3000 τ run for the stock. Organisation counts from either window. Each repeat on seed 2
      has the length of the run it repeats.
  G8  The stock bar (A1.1) is S ≥ 300 over the 15 blocks and over the last 5, on both seeds. z is reported only.
  G9  Row 1: the smoke, exp-015's strict ledger check with the closure at 1e-9 kT (A1.4), config, snapshots, the stored-bond count against the event
      histogram, and for a long run the same rows as the main run up to 3000 τ.
  G10 Snapshots kept: every 50 τ from t = 0, every 10 τ in the late windows. exp-013 to exp-018 kept only 1500–3000 τ;
      for those runs the time course is that of the whole box, from the event histogram (exact, every 25 τ).
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import dataclasses
import json
import math
import os
import pathlib
import shutil
import sys
import tempfile
import time
import types as pytypes

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp018 as T18  # noqa: E402

E, M, W, X, Z, P3, C12, O17 = T18.E, T18.M, T18.W, T18.X, T18.Z, T18.P3, T18.C12, T18.O17
patched = T18.patched
REPO, BIN, RUNS = E.REPO, E.BIN, E.RUNS

EXP_ID = "exp-019"
EXP_DIR = REPO / "lab" / "experiments" / "exp-019-free-partners"
EXPORTS = RUNS / "exp-019-exports"
LOG_ROOT = RUNS / "exp-019-logs"
STATUS = RUNS / "exp-019-runner.json"
SMOKE_DIR = RUNS / "exp-019-smoke"
SIDECAR = "exp019-run.json"

# ============================================================================ preregistered constants (one block)
PAIRS = {1115: (0, 0), 1103: (1, 1), 1041: (0, 2), 1102: (0, 3), 1095: (6, 6), 1094: (2, 2)}
README_TABLE = {1115: (1583, (3,), 187, 14271), 1103: (856, (3,), 139, 10094), 1041: (462, (2, 2), 52, 3786),
                1102: (445, (1, 3), 28, 3725), 1095: (206, (3,), 125, 7150), 1094: (169, (2,), 36, 3281)}
CHEMS = tuple(PAIRS)                # README order; meet, valences, pair bonds at start, ceiling (per 10⁴ atoms)
STOCK_MIN = 300.0                   # row 3, A1.1: S ≥ 300 per 10⁴ far atoms, full window and last 500 τ (both seeds)
STOCK_MIN_CHEMS = 3                 # row 3: in ≥ 3 of 6
ORG_DELTA = 0.02                    # row 2: |[F9 − F0] / F0| ≥ 0.02 (seed 1 and seed 2)
ORG_Z = 3.8                         # row 2: |z| ≥ 3.8 (seed 1 only)
C_MIN, C_CI_LOW = 1.5, 1.0          # row 2: C ≥ 1.5 (both seeds) with the CI lower bound > 1 (seed 1 only). A1.2: seed 1,
                                    # F9's CI lower bound above F0's CI upper bound; seed 2, C(F9) > C(F0)
ORG_VERSIONS = {"O1": {"without": "ends_ex", "with": "ends_in"}, "O3": {"without": "eb_ex", "with": "eb_in"},
                "O2": {"without": "o2_ex", "with": "o2_bw"}}      # both must pass, with one sign (A1.3)
RISING = 0.20                       # still rising: last-500 τ stock > 20 % above the full-window stock
R_NEIGH = O17.R_N                   # 5 σ: neighbours for C
CLOSURE_TOL = 1e-9                  # row 1, A1.4: nominal ledger closure, kT (this experiment only)
CHAIN_BONDS = 3                     # clusters of ≥ 3 stored bonds are reported as chains
TP_MAIN = E.TP_MAIN                 # 1500–3000 τ, 15 blocks of 100 τ, last part 500 τ
TP_LONG = dataclasses.replace(TP_MAIN, late=(4500.0, 6000.0), fine=(5900.0, 6000.0))
WINDOWS = {"main": (3000, TP_MAIN), "long": (6000, TP_LONG)}
ACTIONS = {
    1: "A check fails: stop and debug.",
    2: "An organisation effect in ≥ 1 chemistry, repeated on seed 2: study what forms there. This is the first drawn "
       "chemistry that organises.",
    3: "No organisation, but ≥ 3 of 6 hold a stock ≥ 300: a large stock alone does not organise. Stop working on supply, "
       "and take 'what else is missing' to a strategy review, with the write-up of the map as one option.",
    4: "Fewer than 3 of 6 reach 300 and none can still change that: free partners are not enough. Use the birth and "
       "loss budget to say what limits the stock.",
}
# ---------------------------------------------------------------------------- setup constants
ARMS = ("F9", "F0")
SPEC, T_L, START_STEP = T18.SPEC, E.T_L, E.START_STEP
R_FAR = T18.R_FAR                   # 14.3 σ from a vent centre
EARLY_DT = 50                       # τ between the snapshots kept outside the late windows (G10)
KEEP_TAU = frozenset(range(0, 6001, EARLY_DT)) | frozenset(range(1500, 3001, 10)) | frozenset(range(4500, 6001, 10))
SMOKE_CHEM, SMOKE_TAU = 1115, 25
MAX_JOBS = E.MAX_JOBS
ORG_NAMES = ("O1", "O2", "O3", "C")
DEFINITIONS = {
    "stock": "10⁴ x far stored-pair bonds / far atoms (all types), per snapshot; S = [F9 − F0], mean of 15 blocks",
    "far": "r ≥ 14.3σ from a vent centre (bond midpoint, atom, or molecule centroid)",
    "organisation": "[F9 − F0] / |mean F0|; O1, O3 standardised to F0's far type fractions; O1, O2, O3 without / with "
                    "the bonds of storage-capable pairs",
    "C": "different molecules only, F9 against F0 (C_F0); C_all is exp-018's C",
    "clusters": "components of the far stored bonds alone, sizes in bonds; means pooled over the block snapshots",
    "ceiling": "bonds of the pair allowed by valence x type count, per 10⁴ atoms",
    "spec_labels": {a: SPEC for a in ARMS},
}


# ============================================================================ chemistries and start states
def ci19(chem):
    """exp014.ci_full; the README's pair is the primary (largest B) of every chemistry."""
    ci = W.ci_full(chem)
    assert ci["pairs"][0] == PAIRS[chem], (chem, ci["pairs"])
    return ci


def state_facts(d, ci):
    """One state directory (start or final): stored-pair bonds, ceiling, free valence, meet, largest molecule."""
    d = pathlib.Path(d)
    m = json.loads((d / "meta.json").read_text())
    N, L, val = m["n"], float(m["l"]), np.asarray(m["valence"])
    pos = np.fromfile(d / "pos.f64", "<f8").reshape(N, 2)
    bonds = np.fromfile(d / "bonds.i32", "<i4").reshape(N, 4).astype(np.int64)
    ty = np.fromfile(d / "types.i32", "<i4").astype(np.int64)
    vc = [[v["x"], v["y"]] for v in m["vents_cfg"]]
    (a, b), two = ci["pairs"][0], sorted(set(ci["pairs"][0]))
    far, free = Z.is_far(Z.vent_d(pos, L, vc)), (bonds >= 0).sum(1) < val[ty]
    i, j = stored_bonds(bonds, ty, a, b)
    ff = {t: float(free[ty == t].mean()) for t in two}
    f = {t: float((free & (ty == t)).sum()) / N for t in two}
    p = {t: 1 / (1 + math.exp(ci["Estar"][t] / T_L)) for t in two}
    out = {"pair_bonds_per_1e4": 1e4 * len(i) / N,
           "pair_bonds_far_per_1e4_far": 1e4 * float(Z.is_far(Z.vent_d(Z.midpoints(pos, i, j, L), L, vc)).sum())
           / float(far.sum()) if len(i) else 0.0,
           "ceiling_per_1e4": ceiling(np.bincount(ty, minlength=len(val)), val, a, b), "free_fraction": ff,
           "partner_type": min(two, key=lambda t: ff[t]),         # the more saturated type of the pair (exp-015)
           "meet": 1e4 * (p[a] * f[a] ** 2 if a == b else (p[a] + p[b]) * f[a] * f[b]),
           "largest_molecule": int(np.bincount(C12.components(bonds)[0]).max())}
    if (d / "e.i8").exists():
        e = np.fromfile(d / "e.i8", "i1") != 0
        out["free_excited_far"] = {str(t): 1e4 * int((far & e & free & (ty == t)).sum()) / int(far.sum()) for t in two}
    return out


def ceiling(counts, val, a, b):
    na, nb = (float(counts[k]) * float(val[k]) for k in (a, b))
    return 1e4 * (na / 2 if a == b else min(na, nb)) / float(np.sum(counts))


# ============================================================================ F9 / F0 exports (exp-015's route)
def export_dir(arm, chem):
    return EXPORTS / f"{arm}-c{chem}"


def build_one(arm, chem):
    a13 = E.ARM_SRC13[arm]
    M.build_export(a13, chem, export_dir(a13, chem))
    return W.build_light_export(export_dir(a13, chem), export_dir(arm, chem), T_L, E.ARM_G1[arm],
                                f"{arm}: v0.6, G1 {E.ARM_G1[arm]:g}", lock_arm="F", experiment=EXP_ID, spec=SPEC)


def check_export(arm, chem):
    d, a13 = export_dir(arm, chem), E.ARM_SRC13[arm]
    if not (d / "meta.json").exists():
        return None
    base, src = export_dir(a13, chem), M.src_state(chem, "D")
    errs = [f"{f} is not the start state's" for f in T18.START_FILES if E.sha(d / f) != E.sha(src / f)]
    if E.sha(d / "e.i8") != E.sha(base / "e.i8"):
        errs.append("e.i8 not a byte copy")
    m, sm = (json.loads((x / "meta.json").read_text()) for x in (d, base))
    errs += W.meta_diff_errors(m, sm, T_L, "F", SPEC) + (E.m_check_export(a13, chem, base) or [])
    if m["physics"]["G1"] != E.ARM_G1[arm] or m["l"] != P3.box_L() or m["experiment"] != EXP_ID:
        errs.append(f"G1 {m['physics']['G1']} L {m['l']} {m['experiment']}")
    return errs


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    ok = True
    for c in CHEMS:
        for arm in ARMS:
            if force or not (export_dir(arm, c) / "meta.json").exists():
                build_one(arm, c)
            errs = check_export(arm, c)
            ok &= not errs
            print(f"{export_dir(arm, c).name}: {'ok' if not errs else errs}", flush=True)
    return ok


# ============================================================================ runs
def arm_run(arm, chem, seed=1, window="main"):
    return {"arm": arm, "chem": chem, "seed": seed, "window": window, "start_step": START_STEP,
            "steps": E.tstep(WINDOWS[window][0]), "light": True, "lock": "F", "G1": E.ARM_G1[arm],
            "src13": E.ARM_SRC13[arm], "state": str(export_dir(arm, chem)), "reused": False,
            "id": f"{EXP_ID}-c{chem}-{arm}" + ("s2" if seed == 2 else "") + ("-long" if window == "long" else "")}


def parse_targets(s):
    """'1115,1103:long' -> [(1115, 'main'), (1103, 'long')]"""
    if not s:
        return None
    parts = [(t.split(":") + ["main"])[:2] for t in s.split(",")]
    return [(int(c), w) for c, w in parts]


def plan(which, targets=None):
    """targets: [(chemistry, window)]; the window is that of the run to repeat (seed2) and always long for `long`."""
    if which == "main":
        targets = [(c, "main") for c in CHEMS]
    elif not targets:
        raise SystemExit(f"{which} needs --targets (or a result.json that asks for it)")
    elif which == "long":
        targets = [(c, "long") for c, _ in targets]
    bad = [t for t in targets if t[0] not in CHEMS or t[1] not in WINDOWS]
    if bad:
        raise SystemExit(f"not an exp-019 chemistry and window: {bad}")
    return [{**arm_run(a, c, 2 if which == "seed2" else 1, w), "set": which} for c, w in targets for a in ARMS]


def keep_steps(tau=6000):
    return {START_STEP + E.tstep(t) for t in KEEP_TAU if t <= tau}


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None, snap_every=None):
    cmd = E.engine_cmd(r, out=out, run_id_=run_id_, steps=steps, hist_every=hist_every, snap_every=snap_every)
    cmd[cmd.index("--experiment") + 1] = EXP_ID
    return cmd


def is_done(r, root=None):
    rdir = pathlib.Path(root or RUNS) / r["id"]
    try:
        sc = json.loads((rdir / SIDECAR).read_text())
    except Exception:
        return False
    sd = rdir / "snapshots"
    return (all(sc.get(k) == r[k] for k in ("arm", "chem", "seed", "start_step", "steps", "state", "lock"))
            and X.run_done(rdir, r["start_step"] + r["steps"])
            and all((sd / f"pos_{s}.f32").exists() and (sd / f"bonds_{s}.i32").exists()
                    for s in keep_steps(r["steps"] / 1000)))


CHEM_KEYS = {"rxn_hist": ("K",), "excitation": ("Estar",), "kinetic_lock": ("chi", "dG", "dG_f32")}


def check_config(r, rdir, ignore=()):
    """The arm against its export (exp-014's check), labels, L, vents, length, and no other difference from exp-015's
    1007 run of the same arm but the chemistry."""
    cfg, ref = T18.load_cfg(rdir), T18.load_cfg(RUNS / E.arm_run(r["arm"], 1007)["id"])
    errs = W.check_config(r, rdir, T_L, lock_arm="F")
    if (cfg.get("spec_version"), cfg.get("export_spec_version")) != (SPEC, SPEC):
        errs.append(f"labels {cfg.get('spec_version')} / {cfg.get('export_spec_version')} (want {SPEC})")
    if cfg["L"] != P3.box_L() or cfg["vents"] != P3.vents_for(P3.T_HOT, cfg["L"]):
        errs.append(f"L {cfg['L']} or vents {cfg['vents']}")
    if "steps" not in ignore and cfg["steps"] != r["steps"]:
        errs.append(f"steps {cfg['steps']} (want {r['steps']})")
    if cfg["chemistry"].get("track") != "B" or cfg["chemistry"].get("K") != M.chem_info(r["chem"])["K"]:
        errs.append(f"chemistry {cfg['chemistry']}")
    for k, drop in CHEM_KEYS.items():
        a, b = ({q: v for q, v in (c.get(k) or {}).items() if q not in drop} for c in (cfg, ref))
        if a != b:
            errs.append(f"{k} differs: {sorted(q for q in set(a) | set(b) if a.get(q) != b.get(q))}")
    skip = ("steps", "run_seed", "chemistry", "chemistry_resolved", "type_counts") + tuple(CHEM_KEYS)
    return errs + T18.config_diff(cfg, ref, skip)["errors"]


# ---------------------------------------------------------------------------- run, status
def smoke_doc():
    try:
        return json.loads((SMOKE_DIR / "smoke.json").read_text())
    except Exception:
        return None


def default_targets(which):
    """result.json's request: seed2.needed or long.needed, [[chemistry, window], …]."""
    try:
        return [(int(c), w) for c, w in json.loads((EXP_DIR / "result.json").read_text())[which]["needed"]]
    except Exception:
        return None


def run_jobs(runs, jobs, log, which, tool=None):
    """exp015.run_jobs with this tool's snapshot keep set (it asks exp013.keep_steps once, at the start)."""
    if tool is None:
        import exp019 as tool
    with patched(M, keep_steps=keep_steps):
        return E.run_jobs(runs, jobs, log, which, tool)


def cmd_run(which, jobs, targets=None):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    if not (smoke_doc() or {}).get("pass"):
        raise SystemExit("smoke has not passed (runs/exp-019-smoke/smoke.json): run `smoke` first")
    runs = plan(which, targets or (default_targets(which) if which != "main" else None))
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"export missing: {r['state']} (run `build` first)")
    log = Z.Logger(RUNS / f"{EXP_ID}-{which}.stdout")
    log(f"[{X.now_iso()}] {EXP_ID} run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs, git "
        f"{X.git_commit()}")
    return run_jobs(runs, jobs, log, which)


def cmd_status():
    every = [(c, w) for c in CHEMS for w in WINDOWS]
    rs = plan("main") + [r for r in plan("long", every[::2]) + plan("seed2", every) if (RUNS / r["id"]).exists()]
    for r in rs:
        s = "missing"
        try:
            pr = json.loads((RUNS / r["id"] / "progress.json").read_text())
            s = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
        except FileNotFoundError:
            pass
        except Exception:
            s = "progress.json unreadable"
        print(f"{r['set']:6s} {r['id']:28s} {'DONE' if is_done(r) else '    '} {s}")
    print(f"smoke passed: {bool((smoke_doc() or {}).get('pass'))}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ smoke (GPU)
def ledger19(led):
    """exp015.ledger15's result with this experiment's closure tolerance (A1.4); every other part as it was."""
    st = led["strict"]
    c, li = st["closure_abs_diff"], st["light_abs_diff"]
    light = bool(li is not None and li <= st["light_tol"])
    ok = bool(led["ok_exp014"] and light and c is not None and c <= CLOSURE_TOL)
    return {**led, "ok": ok, "strict": {**st, "closure_tol": CLOSURE_TOL, "ok": bool(light and c is not None
                                                                                  and c <= CLOSURE_TOL)},
            "ok_but_for_closure": bool(led["ok_exp014"] and light)}


def smoke_eval(r, d, dup, ci):
    """All that is checked on the two copies (CPU; the selftest runs it on exp-018's 0.4 smoke)."""
    led, h1, h2 = ledger19(E.ledger15(d, r["state"])), Z.final_hashes(d), Z.final_hashes(dup)
    errs = check_config(r, d, ignore=("steps",))
    bk = bookkeeping(d, r["state"], ci, START_STEP)
    sps = [Z.engine_sps(x) for x in (d, dup)]
    q = {"ledger_ok": led["ok"], "ledger": led, "determinism_ok": h1 == h2, "config_errors": errs,
         "bookkeeping_ok": bk["ok"], "stored_bonds_whole_box": bk["box"], "steps_per_sec": sps,
         "hours_per_3000tau_run": round(3e6 / float(np.mean(sps)) / 3600, 2),
         "end_state": state_facts(pathlib.Path(d) / "final_state", ci)}
    q["pass"] = bool(led["ok"] and h1 == h2 and not errs and bk["ok"])
    return q


def cmd_smoke(chem=SMOKE_CHEM):
    """25 τ of F9 twice at the main cadence: ledger, determinism, config, speed."""
    r = arm_run("F9", chem)
    if check_export("F9", chem) != []:
        raise SystemExit(f"export missing or wrong: {r['state']} (run `build` first)")
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    ids = [f"c{chem}-F9", f"c{chem}-F9-dup"]
    wall = E.run_batch([(r, i) for i in ids], SMOKE_DIR, SMOKE_TAU * 1000, hist_every=M.HIST_EVERY,
                       snap_every=E.tstep(M.SNAP_TAU), cmd=engine_cmd)
    rep = {"chem": chem, "tau": SMOKE_TAU, "git_commit": X.git_commit(), "created": X.now_iso(), "wall_s": round(wall, 1),
           **smoke_eval(r, SMOKE_DIR / ids[0], SMOKE_DIR / ids[1], ci19(chem))}
    (SMOKE_DIR / "smoke.json").write_text(json.dumps(M.strip(rep), indent=1, default=float))
    print(json.dumps(M.strip({k: v for k, v in rep.items() if k != "ledger"}), indent=1, default=float))
    return rep["pass"]


# ============================================================================ geometry and graphs
def close_pairs(P, L, r):
    """Index pairs (one per pair) of points closer than r on the torus, by a cell list: exp-017's distance test."""
    n, nc = len(P), int(L // r)
    if n < 2:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    if nc < 3 or n < 64:
        a, b = np.triu_indices(n, 1)
    else:
        c = np.floor(P / L * nc).astype(np.int64) % nc
        cell = c[:, 0] * nc + c[:, 1]
        order = np.argsort(cell, kind="stable")
        start = np.searchsorted(cell[order], np.arange(nc * nc + 1))
        rank = np.empty(n, np.int64)
        rank[order] = np.arange(n)
        A, B = [], []
        for dx, dy in ((0, 0), (1, 0), (0, 1), (1, 1), (1, -1)):      # each pair of neighbouring cells once
            q = ((c[:, 0] + dx) % nc) * nc + (c[:, 1] + dy) % nc
            lo, hi = (rank + 1 if (dx, dy) == (0, 0) else start[q]), start[q + 1]
            k = hi - lo
            a = np.repeat(np.arange(n), k)
            A.append(a)
            B.append(order[np.arange(len(a)) - np.repeat(np.cumsum(k) - k, k) + np.repeat(lo, k)])
        a, b = np.concatenate(A), np.concatenate(B)
    q = P[a] - P[b]
    q -= L * np.round(q / L)
    m = np.sqrt((q ** 2).sum(-1)) < r
    return a[m], b[m]


def edges(bonds):
    i, k = np.nonzero(bonds >= 0)
    j = bonds[i, k]
    m = i < j
    return i[m], j[m]


def stored_bonds(bonds, types, a, b):
    """The a–b bonds of one bond table, i < j."""
    i, j = edges(bonds)
    ti, tj = types[i], types[j]
    m = ((ti == a) & (tj == b)) | ((ti == b) & (tj == a))
    return i[m], j[m]


def without_pairs(bonds, types, pairs):
    """The bond table with the bonds of the given type pairs removed (both directions)."""
    ok = bonds >= 0
    t, u = types[:, None], types[np.where(ok, bonds, 0)]
    drop = np.zeros_like(ok)
    for a, b in pairs:
        drop |= ((t == a) & (u == b)) | ((t == b) & (u == a))
    return np.where(ok & ~drop, bonds, -1)


def cluster_sizes(i, j):
    """Bonds per connected cluster of the graph with these bonds alone (min-label propagation, pointer jumping)."""
    if len(i) == 0:
        return np.zeros(0, np.int64)
    _, inv = np.unique(np.concatenate([i, j]), return_inverse=True)
    u, v = inv[:len(i)], inv[len(i):]
    lab = np.arange(inv.max() + 1)
    while True:
        mn, new = np.minimum(lab[u], lab[v]), lab.copy()
        for x in (u, v, lab[u], lab[v]):
            np.minimum.at(new, x, mn)
        while not np.array_equal(new[new], new):
            new = new[new]
        if np.array_equal(new, lab):
            break
        lab = new
    assert np.array_equal(lab[u], lab[v])
    n = np.bincount(lab[u])
    return n[n > 0]


# ============================================================================ the new measurements
def patch_ratio(frames, types, L, vc, pair, scarce, n_null=40, n_boot=4000):
    """exp-017's C (same random draws, so "C_all" equals its value) and C over different molecules only (G4)."""
    V, rng = np.asarray(vc, float), np.random.default_rng(17)

    def is_far(P):
        q = P[:, None] - V[None]
        q -= L * np.round(q / L)
        return np.sqrt((q ** 2).sum(-1)).min(1) >= R_FAR
    obs, nul, nb = [], [], []
    for P, bonds in frames:
        lab = C12.components(bonds)[0]
        i, j = stored_bonds(bonds, types, *pair)
        v = P[j] - P[i]
        v -= L * np.round(v / L)
        Q = (P[i] + v / 2) % L
        f = is_far(Q)
        Q, lq = Q[f], lab[i[f]]
        S = np.where(types == scarce)[0]
        S = S[is_far(P[S])]
        a, b = close_pairs(Q, L, R_NEIGH)
        obs.append([len(a), np.count_nonzero(lq[a] != lq[b])])
        sa, sb = close_pairs(P[S], L, R_NEIGH)
        diff = lab[S[sa]] != lab[S[sb]]
        n, m = len(Q), min(len(Q), len(S))
        w = n * (n - 1) / (m * (m - 1)) if m > 1 else 0.0           # 1 unless there are more bonds than atoms
        x = np.zeros(2)
        for _ in range(n_null):
            sel = np.zeros(len(S), bool)
            sel[rng.choice(len(S), m, replace=False)] = True
            hit = sel[sa] & sel[sb]
            x += (np.count_nonzero(hit), np.count_nonzero(hit & diff))
        nul.append(w * x / n_null)
        nb.append(n)
    o, m = np.array(obs, float), np.array(nul, float)
    k = rng.integers(0, len(o), (n_boot, len(o)))
    out = {"mean_bonds": float(np.mean(nb)), "snapshots": len(o), "neighbour_pairs_observed": o.sum(0).tolist(),
           "neighbour_pairs_random": m.sum(0).tolist(), "reference_smaller_than_stock": bool(np.any(w != 1.0))}
    for q, name in enumerate(("C_all", "C")):
        os_, ms = o[k, q].sum(1), m[k, q].sum(1)
        ok = ms > 0
        good = m[:, q].sum() > 0 and ok.any()
        out[name] = float(o[:, q].sum() / m[:, q].sum()) if good else None
        out["ci95" if name == "C" else "C_all_ci95"] = (np.percentile(os_[ok] / ms[ok], [2.5, 97.5]).tolist() if good
                                                        else [None, None])
    return out


def bookkeeping(rdir, state, ci, start):
    """Stored-pair bonds in the whole box from t = 0, every histogram block, from the event counts; checked against
    every kept snapshot at such a time. Also the net change of every type pair against start and final state: whole
    numbers, so this closes the bond part of the ledger with no rounding."""
    h, ctx = Z.Hist(rdir), Z.RunCtx(rdir)
    K, N = h.K, ctx.N
    net = (h.xp[:, 0] - h.xp[:, 1] + h.pair[:, 0] - h.pair[:, 1] - h.pair[:, 2] + h.pair[:, 3]).sum(2)      # [block, pair]

    def counts(bonds):
        i, j = edges(bonds)
        a, b = ctx.types[i], ctx.types[j]
        return np.bincount(np.minimum(a, b) * K + np.maximum(a, b), minlength=K * K)
    c0, c1 = (counts(np.fromfile(pathlib.Path(d) / "bonds.i32", "<i4").reshape(N, 4).astype(np.int64))
              for d in (state, pathlib.Path(rdir) / "final_state"))
    a, b = ci["pairs"][0]
    k = a * K + b
    t = np.concatenate([[0.0], h.t0 + h.tau - start / 1000.0])
    box = np.concatenate([[c0[k]], c0[k] + np.cumsum(net[:, k])])
    at = {int(round(x * 1000)): int(n) for x, n in zip(t, box)}
    bad = [s for s in snapshot_steps(rdir) if s - start in at and counts(ctx.load(s)[1])[k] != at[s - start]]
    return {"t": t.tolist(), "box": box.tolist(), "snapshots_differing": bad,
            "all_pairs_close": bool(np.array_equal(c0 + net.sum(0), c1)),
            "ok": bool(not bad and np.array_equal(c0 + net.sum(0), c1))}


def snapshot_steps(rdir):
    return sorted(int(f.stem[4:]) for f in (pathlib.Path(rdir) / "snapshots").glob("pos_*.f32"))


def summarise_run(job):
    """exp015.summarise_run (snapshots, histogram, ledger) + this experiment's measurements (a worker process)."""
    r, ci, tp, rdir, start = job["run"], job["ci"], job["tp"], pathlib.Path(job["rdir"]), START_STEP
    S = E.summarise_run({"rdir": str(rdir), "state": r["state"], "ci": ci, "tp": tp, "start_step": start,
                         "census": False, "rec": None})
    S["ledger"] = ledger19(S["ledger"])
    S["config_errors"] = (E.check_config if r["id"].startswith("exp-015") else check_config)(r, rdir)
    S["start_facts"] = state_facts(r["state"], ci)
    S["final_facts"] = state_facts(rdir / "final_state", ci)
    ctx, pair = Z.RunCtx(rdir), ci["pairs"][0]
    frames, o2, big = [], [], []
    late = [t for t in tp.coarse_times()]
    picked = set([t for t in late if t > tp.late[0]][::5])           # exp-017's snapshots: every 50 τ
    for t in late:
        pos, bonds = ctx.load(start + E.tstep(t))
        o2.append(C12.o2_snapshot(pos, without_pairs(bonds, ctx.types, ci["pairs"]), ctx.L, ctx.vc)["far"]
                  ["bond_weighted"])
        n, _, d = C12.molecules(pos, bonds, ctx.L, ctx.vc)
        big.append(n[Z.is_far(d)].max())
        if t in picked:
            frames.append((pos, bonds))
    S["o2_ex"], S["largest_far"] = np.array(o2), np.array(big, float)
    S["C"] = patch_ratio(frames, ctx.types, ctx.L, ctx.vc, pair, ci["scarce"][0])
    S["clusters"] = clusters(S["series"], ctx.N, tp)
    early = [s for s in snapshot_steps(rdir) if s - start < E.tstep(tp.late[0])]
    es = []
    for s in early:
        pos, bonds = ctx.load(s)
        i, j = stored_bonds(bonds, ctx.types, *pair)
        nf = int(Z.is_far(Z.vent_d(pos, ctx.L, ctx.vc)).sum())
        fb = int(Z.is_far(Z.vent_d(Z.midpoints(pos, i, j, ctx.L), ctx.L, ctx.vc)).sum()) if len(i) else 0
        es.append(1e4 * fb / nf)
    S["early"] = {"t": [(s - start) / 1000 for s in early], "far_per_1e4": es}
    S["books"] = bookkeeping(rdir, r["state"], ci, start)
    lm = [int(q["largest_molecule"]) for s, q in W.metrics_rows(rdir).items() if s - start > E.tstep(tp.late[0])]
    S["largest_box"] = {"mean": float(np.mean(lm)), "max": int(max(lm))}
    return S


def clusters(series, N, tp):
    """G5, pooled over the block snapshots."""
    sz = [cluster_sizes(s["keys"][s["far"]] // N, s["keys"][s["far"]] % N) for s in series if s["t"] > tp.late[0]]
    al = np.concatenate(sz)
    tot = int(al.sum())
    return {"mean_bonds": float(al.mean()) if tot else None, "bond_weighted_mean": float((al ** 2).sum() / tot) if tot
            else None, "largest": int(al.max()) if tot else 0,
            "largest_per_snapshot_mean": float(np.mean([s.max() if len(s) else 0 for s in sz])),
            "share_of_bonds_in_chains": float(al[al >= CHAIN_BONDS].sum() / tot) if tot else None}


# ============================================================================ statistics of one chemistry
def stock(runs, tp):
    """exp-018's S + the last-500 τ part (steady state)."""
    s = T18.stock(runs, tp)
    b = np.asarray(s["blocks_F9_minus_F0"])
    last = float(b[-int(round(tp.last_part / tp.block)):].mean())
    r = M.ar1_sample(b)
    s.update(last500=last, last500_over_full=last / s["S"] if s["S"] > 0 else None, z_uncorrected=r["z_uncorrected"],
             still_rising=bool(last > 0 and last > (1 + RISING) * s["S"]))
    return s


def org_contrasts(runs, tp):
    with patched(T18, ORG_VERSIONS=ORG_VERSIONS, ORG_Z=ORG_Z):
        return T18.org_contrasts(runs, tp)


def analyse(run_ids, ci, runs, tp):
    """Everything about one chemistry, seed and window."""
    st, org = stock(runs, tp), org_contrasts(runs, tp)
    partner = runs["F9"]["start_facts"]["partner_type"]
    two = sorted(set(ci["pairs"][0]))
    ceil = runs["F9"]["start_facts"]["ceiling_per_1e4"]
    with patched(T18, PARTNER={ci["seed"]: partner}):
        budget = {a: T18.budget(runs[a], ci, tp) for a in ARMS}
    bm = M.bmask(runs["F9"], tp)
    ea = {a: dict(zip(runs[a]["early"]["t"], runs[a]["early"]["far_per_1e4"])) for a in ARMS}
    tc = [t for t in ea["F9"] if t in ea["F0"]]
    bk = {a: runs[a]["books"] for a in ARMS}
    out = {
        "runs": run_ids, "chem": ci["seed"], "pair": list(ci["pairs"][0]), "window_tau": list(tp.late), "stock": st,
        "organisation": org, "C": runs["F9"]["C"],
        "C_F0": runs["F0"]["C"],
        "clusters": {a: runs[a]["clusters"] for a in ARMS},
        "largest_molecule": {a: {"box": runs[a]["largest_box"], "far_max": int(runs[a]["largest_far"][bm].max()),
                                 "far_mean": float(runs[a]["largest_far"][bm].mean())} for a in ARMS},
        "start_state": runs["F9"]["start_facts"], "final_state": {a: runs[a]["final_facts"] for a in ARMS},
        "ceiling": {"per_1e4": ceil, "S_share": st["S"] / ceil, "F9_stock_share": st["means"]["F9"] / ceil},
        "budget": budget,
        "free_fraction_far_late": {a: {str(t): 1 - float(runs[a]["sat_far"][bm, t].sum()
                                                         / max(runs[a]["nt_far"][bm, t].sum(), 1)) for t in two}
                                   for a in ARMS},
        "time_course": {
            "S_far_early": {"t": tc, "S": [ea["F9"][t] - ea["F0"][t] for t in tc]},
            "S_far_blocks_end": [tp.late[0] + tp.block * (k + 1) for k in range(tp.nblocks())],
            "S_far_blocks": st["blocks_F9_minus_F0"],
            "whole_box": {"t": bk["F9"]["t"][::4], **{a: bk[a]["box"][::4] for a in ARMS}}},
        "dilute_check_F0_descriptive": W.dilute_check(runs["F0"]["final_exc"], ci["Estar"], T_L),
        "steps_per_sec": {a: runs[a]["steps_per_sec"] for a in ARMS},
        "ledger": {a: runs[a]["ledger"] for a in ARMS}, "ledger_ok": all(runs[a]["ledger"]["ok"] for a in ARMS),
        "bookkeeping_ok": {a: bk[a]["ok"] for a in ARMS},
        "config_errors": {a: runs[a]["config_errors"] for a in ARMS if runs[a]["config_errors"]},
        "snapshot_errors": {a: runs[a]["snapshot_errors"] for a in ARMS if runs[a]["snapshot_errors"]}}
    # a strict-closure failure while every whole-number count closes is rounding in the float sum, not lost energy
    out["closure_rounding_only"] = bool(not out["ledger_ok"] and all(bk[a]["ok"] and runs[a]["ledger"]["ok_but_for_closure"]
                                                                     for a in ARMS))
    out["check_ok"] = bool(out["ledger_ok"] and not out["config_errors"] and not out["snapshot_errors"]
                           and all(out["bookkeeping_ok"].values()))
    return out


# ============================================================================ rules and rows
def org_test(q):
    """Row 2, one metric: q = {version: {rel, z}}. Every version must pass, with one sign; no z on seed 2."""
    rel, z = {v: q[v]["rel"] for v in q}, {v: q[v]["z"] for v in q}
    signs = {int(np.sign(x)) if math.isfinite(x) else 0 for x in rel.values()}
    size = len(signs) == 1 and 0 not in signs and all(abs(x) >= ORG_DELTA for x in rel.values())
    return {"rel": rel, "z": z, "sign": signs.pop() if size else 0, "repeat_ok": bool(size),
            "fires": bool(size and all(abs(x) >= ORG_Z for x in z.values()))}


def patch_test(q, q0):
    """Row 2, C of F9 (q) against C of F0 (q0), A1.2. Without a usable C in F0 (G4) it never fires or repeats."""
    c, c0, lo, hi0 = q["C"], q0["C"], q["ci95"][0], q0["ci95"][1]
    big, control = bool(c is not None and c >= C_MIN), bool(c0 is not None and c0 > 0 and hi0 is not None)
    return {"C": c, "ci95": q["ci95"], "C_F0": c0, "ci95_F0": q0["ci95"], "F0_usable": control, "sign": 1,
            "repeat_ok": bool(big and control and c > c0),
            "fires": bool(big and control and lo is not None and lo > C_CI_LOW and lo > hi0)}


def stock_test(s):
    ok = bool(s["S"] >= STOCK_MIN and s["last500"] >= STOCK_MIN)          # A1.1, the same on both seeds
    return {"S": s["S"], "last500": s["last500"], "z_reported_only": s["z"], "fires": ok, "repeat_ok": ok,
            "still_rising": bool(s["still_rising"])}


def tests_for(per):
    return {"stock": stock_test(per["stock"]), "C": patch_test(per["C"], per["C_F0"]),
            **{m: org_test(per["organisation"][m]) for m in ORG_VERSIONS}}


def decide(check_ok, seed1, seed2):
    """README rows in order. seed1, seed2: {(chem, "main" or "long"): tests_for(...)}. Returns the row, or row None
    with what is still needed: seed2_needed [(chem, window)], long_needed [(chem, "long")]."""
    d = {"row": None, "seed2_needed": [], "long_needed": []}
    if not check_ok:
        return {**d, "row": 1, "action": ACTIONS[1]}
    # --- row 2: any organisation effect, in either window, repeated on seed 2 (same metric and sign)
    org = [(k, m) for k in sorted(seed1) for m in ORG_NAMES if seed1[k][m]["fires"]]
    org_ok = [(k, m) for k, m in org if k in seed2 and seed2[k][m]["repeat_ok"]
              and seed2[k][m]["sign"] == seed1[k][m]["sign"]]
    org_open = sorted({k for k, _ in org if k not in seed2})
    # --- rows 3 and 4: the stock, from the long run where there is one
    state = {}
    for c in sorted({c for c, _ in seed1}):
        k = (c, "long") if (c, "long") in seed1 else (c, "main")
        s = seed1[k]["stock"]
        if s["fires"]:
            state[k] = "seed 2 missing" if k not in seed2 else (
                "holds" if seed2[k]["stock"]["repeat_ok"] else "not repeated on seed 2")
        elif s["still_rising"] and k[1] == "main":
            state[k] = "still rising"
        else:
            state[k] = "below 300" if s["S"] < STOCK_MIN else "below 300 in the last 500 τ"
    of = lambda *names: [k for k, v in state.items() if v in names]
    holds, open_ = of("holds"), of("seed 2 missing")
    need, n = STOCK_MIN_CHEMS, len(holds) + len(open_)
    open_ = open_ if len(holds) < need <= n else []
    d.update(organisation_seed1=org, organisation_confirmed=org_ok, stock_state=state,
             rising_after_long=[k for k in state if k[1] == "long" and seed1[k]["stock"]["still_rising"]])
    if org_ok:
        d["row"] = 2
    elif org_open:
        d.update(seed2_needed=sorted(set(org_open) | set(open_)), why="an organisation effect needs its seed-2 repeat")
    elif len(holds) >= need:
        d["row"] = 3
    elif open_:
        d.update(seed2_needed=sorted(open_), why="the stock needs its seed-2 repeat")
    elif n + len(of("still rising")) >= need:
        d.update(long_needed=[(c, "long") for c, _ in of("still rising")],
                 why="still rising, and could change the row: rerun to 6000 τ")
    else:
        d.update(row=4, rising_but_cannot_change_the_row=of("still rising"))
    if d["row"]:
        d["action"] = ACTIONS[d["row"]]
    return d


# ============================================================================ analyze
def summaries(recs, cis, root, jobs_n):
    """[(run record, time plan)] -> summaries, in a process pool where one is allowed."""
    import exp019 as T
    jobs = [{"rdir": str(pathlib.Path(root) / r["id"]), "ci": cis[r["chem"]], "tp": tp, "run": r} for r, tp in recs]
    if jobs_n > 1 and len(jobs) > 1:
        try:
            with cf.ProcessPoolExecutor(max_workers=min(jobs_n, len(jobs))) as ex:
                return list(ex.map(T.summarise_run, jobs))
        except PermissionError as e:
            print(f"process pool unavailable ({e}); summarising serially", flush=True)
    return [T.summarise_run(j) for j in jobs]


def load(keys, seed, root, jobs_n):
    """{(chem, window): analyse(...)} for every key whose two arms are done; the ids of the missing runs."""
    recs, missing, cis = [], [], {}
    for c, w in keys:
        rs = [arm_run(a, c, seed, w) for a in ARMS]
        miss = [r["id"] for r in rs if not is_done(r, root)]
        missing += miss
        if not miss:
            cis[c] = ci19(c)
            recs += [(r, WINDOWS[w][1]) for r in rs]
    got = {}
    for (r, _), s in zip(recs, summaries(recs, cis, root, jobs_n)):
        got.setdefault((r["chem"], r["window"]), {})[r["arm"]] = s
    return {k: analyse({a: arm_run(a, k[0], seed, k[1])["id"] for a in ARMS}, cis[k[0]], v, WINDOWS[k[1]][1])
            for k, v in got.items()}, missing


def long_reproduces_main(c, seed, root):
    """A long run and the main run share start state and seed, so their first 3000 τ must be the same, row by row."""
    st = [START_STEP + 1000 * k for k in range(3001)]
    return all(W.compare_csv(pathlib.Path(root) / arm_run(a, c, seed, "long")["id"] / f,
                             pathlib.Path(root) / arm_run(a, c, seed)["id"] / f, st)["identical"]
               for a in ARMS for f in ("ledger.csv", "metrics.csv") if is_done(arm_run(a, c, seed), root))


def cmd_analyze(out_dir=None, jobs=4, root=None):
    t0 = time.time()
    root, out_dir = pathlib.Path(root or RUNS), pathlib.Path(out_dir or EXP_DIR)
    done = lambda seed, w: [(c, w) for c in CHEMS if all(is_done(arm_run(a, c, seed, w), root) for a in ARMS)]
    per1, miss = load([(c, "main") for c in CHEMS] + done(1, "long"), 1, root, jobs)
    per2, _ = load(done(2, "main") + done(2, "long"), 2, root, jobs)
    t1, t2 = ({k: tests_for(v) for k, v in p.items()} for p in (per1, per2))
    nm = lambda k: str(k[0]) + (":long" if k[1] == "long" else "")
    checks = {"smoke_pass": bool((smoke_doc() or {}).get("pass")),
              "runs_seed1": {nm(k): v["check_ok"] for k, v in per1.items()},
              "runs_seed2": {nm(k): v["check_ok"] for k, v in per2.items()},
              "long_reproduces_main": {f"{k[0]} seed {s}": long_reproduces_main(k[0], s, root)
                                       for s, p in ((1, per1), (2, per2)) for k in p if k[1] == "long"},
              "closure_rounding_only": [nm(k) for p in (per1, per2) for k, v in p.items() if v["closure_rounding_only"]]}
    ok = bool(checks["smoke_pass"] and all(v for g in ("runs_seed1", "runs_seed2", "long_reproduces_main")
                                           for v in checks[g].values()))
    dec = decide(ok, t1, t2) if not miss else {"row": None, "why": f"incomplete: missing {miss}", "seed2_needed": [],
                                               "long_needed": [], "row1_would_fail": not ok}
    if "stock_state" in dec:
        dec["stock_state"] = {nm(k): v for k, v in dec["stock_state"].items()}
    s = lambda d: {nm(k): v for k, v in d.items()}
    doc = {"id": EXP_ID, "created": X.now_iso(), "analysis_git_commit": X.git_commit(), "definitions": DEFINITIONS,
           "constants": {k: globals()[k] for k in ("STOCK_MIN", "CLOSURE_TOL", "STOCK_MIN_CHEMS", "ORG_DELTA", "ORG_Z",
                                                   "ORG_VERSIONS", "C_MIN", "C_CI_LOW", "RISING", "R_NEIGH", "R_FAR")}
           | {"late_windows": {w: list(tp.late) for w, (_, tp) in WINDOWS.items()}},
           "decision": dec, "checks": {**checks, "ok": ok}, "seed2": {"needed": dec["seed2_needed"]},
           "long": {"needed": dec["long_needed"]}, "tests_seed1": s(t1), "tests_seed2": s(t2),
           "per_run_seed1": s(per1), "per_run_seed2": s(per2), "missing": miss, "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    for sd, per in ((1, per1), (2, per2)):
        for k, v in per.items():
            print_line(f"{nm(k)} s{sd}", v)
    print(json.dumps(M.strip({"decision": dec, "checks_ok": ok, "seconds": doc["seconds"]}), indent=1, default=float))
    return doc


def print_line(name, v):
    f = lambda q: "/".join(f"{100 * x['rel']:+.1f}%({x['z']:.1f})" for x in q.values())
    o, s, c, g = v["organisation"], v["stock"], v["C"], v["clusters"]["F9"]
    r = lambda x: "None" if x is None else f"{x:.2f}"
    print(f"{name}: S {s['S']:.1f} ± {s['se']:.1f} (z {s['z']:.1f}), last 500 τ x{r(s['last500_over_full'])}, "
          f"{100 * v['ceiling']['S_share']:.1f}% of the ceiling | O1 {f(o['O1'])} O3 {f(o['O3'])} O2 "
          f"{f(o['O2'])} (without/with) | "
          f"C {r(c['C'])} [{r(c['ci95'][0])}, {r(c['ci95'][1])}], same molecule included {r(c['C_all'])}, F0 "
          f"{r(v['C_F0']['C'])} [{r(v['C_F0']['ci95'][0])}, {r(v['C_F0']['ci95'][1])}] | clusters: mean "
          f"{r(g['mean_bonds'])}, largest {g['largest']}, ≥ 3 bonds {r(g['share_of_bonds_in_chains'])} | largest far "
          f"molecule {v['largest_molecule']['F9']['far_max']} (F0 {v['largest_molecule']['F0']['far_max']})"
          f"{'' if v['check_ok'] else '  CHECK FAILS'}")


# ============================================================================ validation on exp-015's runs (CPU)
def cmd_validate(chems=(1034, 1007), jobs=4):
    """Descriptive: every measurement on finished exp-015 F9/F0 runs; the unchanged ones against exp-015 and exp-018."""
    t0, ok = time.time(), True
    cis = {c: E.ci15(c) for c in chems}
    recs = [(E.arm_run(a, c), TP_MAIN) for c in chems for a in ARMS]
    res = summaries(recs, cis, RUNS, jobs)
    old = json.loads((E.EXP_DIR / "result.json").read_text())["summary"]
    for n, c in enumerate(chems):
        runs = dict(zip(ARMS, res[2 * n:2 * n + 2]))
        v = analyse({a: E.arm_run(a, c)["id"] for a in ARMS}, cis[c], runs, TP_MAIN)
        o18, c18 = T18.org_contrasts(runs, TP_MAIN), T18.patches(RUNS / v["runs"]["F9"], cis[c])
        diff = {"far stored bonds (exp-015 result.json)": max(abs(v["budget"][a]["far_stored_bonds_mean"]
                                                                  - old[str(c)]["far_primary_bonds"][a]) for a in ARMS),
                "S(100) (exp-015 result.json)": max(abs((v["budget"][a]["S100"] or 0) - (old[str(c)]["S100"][a] or 0))
                                                    for a in ARMS),
                "S (exp-018 code)": abs(v["stock"]["S"] - T18.stock(runs, TP_MAIN)["S"]),
                "O1, O3 (exp-018 code)": max(abs(v["organisation"][m][q]["rel"] - o18[m][q]["rel"]) for m in ("O1", "O3")
                                             for q in ("without", "with")),
                "O2 all bonds (exp-018 code)": abs(v["organisation"]["O2"]["with"]["rel"] - o18["O2"]["all"]["rel"]),
                "C, same molecule included (exp-017 code)": max(abs(v["C"]["C_all"] - c18["C"]), *(
                    abs(a - b) for a, b in zip(v["C"]["C_all_ci95"], c18["ci95"])))}
        ok &= v["check_ok"] and max(diff.values()) < 1e-9
        print_line(str(c), v)
        keep = ("ceiling", "clusters", "C", "C_F0", "largest_molecule", "start_state", "time_course")
        print(json.dumps(M.strip({"differences": diff, "checks_ok": v["check_ok"], **{k: v[k] for k in keep}}),
                         default=float))
    print(f"validate: {'all unchanged measurements reproduce' if ok else 'DIFFERENCES'}, {time.time() - t0:.1f}s")
    return ok


# ============================================================================ A1.2's patch rule for exp-018 (CPU)
def patches18(chem, rho, seed, root=None):
    """exp-018's own C (its README: same molecule included) of F9 and F0 at one density, and the rule on them."""
    ci = E.ci15(chem)
    q = {a: T18.patches(pathlib.Path(root or RUNS) / T18.arm_run(a, chem, rho, seed)["id"], ci) for a in ARMS}
    return {**q, "test": patch_test(q["F9"], q["F0"])}


def decide18(doc, c1, c2):
    """exp-018's rows from its result.json with the C tests replaced: c1, c2 = {"1007@0.2": patch_test(...)}."""
    def tests(old, new):
        assert set(old) == set(new), (sorted(old), sorted(new))
        key = lambda k: (int(k.split("@")[0]), float(k.split("@")[1]))
        return {key(k): {**t, "C": new[k]} for k, t in old.items()}
    if doc["missing"]:
        return {"row": None, "why": f"incomplete: missing {doc['missing']}", "seed2_needed": []}
    gels = [(int(k.split("@")[0]), float(k.split("@")[1])) for k, v in doc["start_states"].items() if v["gel"]]
    return T18.decide(doc["checks"]["ok"], tests(doc["tests_seed1"], c1), tests(doc["tests_seed2"], c2), gels)


def cmd_exp018(density=None):
    """Without --density: exp-018's decision under its rule change, from its result.json. It refuses to look at the new
    densities before that file exists. --density 0.4: the rule on the reused exp-015 runs (no decision)."""
    if density is not None and density != T18.RHO_REF:
        raise SystemExit("--density is for the reused runs (0.4) only")
    if density is not None:
        out = {f"{T18.key(c, density)} s{s}": patches18(c, density, s) for s in (1, 2) for c in T18.CHEMS}
    else:
        p = T18.EXP_DIR / "result.json"
        if not p.exists():
            raise SystemExit(f"{p} missing: run exp018.py analyze first")
        doc = json.loads(p.read_text())
        got = {s: {k: patches18(int(k.split("@")[0]), float(k.split("@")[1]), s) for k in doc[f"tests_seed{s}"]}
               for s in (1, 2)}
        out = {"patches_seed1": got[1], "patches_seed2": got[2], "decision_before": doc["decision"],
               "decision": decide18(doc, *({k: v["test"] for k, v in got[s].items()} for s in (1, 2)))}
    print(json.dumps(M.strip(out), indent=1, default=float))
    return True


# ============================================================================ selftest (CPU)
def world(rng, kind, n_frames=15, L=100.0):
    """Frames (pos, bonds) of 4000 atoms: 0 = storing type, 1 = the other; stored pair 0–0. 100 of the 300 'snake' atoms
    carry an ordinary 0–1 bond, 500 ordinary 1–1 dimers and 60 stored dimers are scattered. kind adds stored bonds:
    'base' none; 'chain' one chain through the 300 snake atoms, which are packed on a grid (also in 'base');
    'gather' 300 separate dimers inside three discs; 'spread' 300 separate dimers anywhere; 'few' = 'base' unpacked."""
    N, ty = 4000, np.repeat([0, 1], [2000, 2000])
    pairs = [(k, 2000 + k // 3) for k in range(0, 300, 3)]                            # 0–1
    pairs += [(2200 + 2 * k, 2201 + 2 * k) for k in range(500)] + [(300 + 2 * k, 301 + 2 * k) for k in range(60)]
    near = list(pairs)                                                              # partners placed 1 σ apart
    if kind == "chain":
        pairs += [(k, k + 1) for k in range(299)]
    if kind in ("gather", "spread"):
        d = [(500 + 2 * k, 501 + 2 * k) for k in range(300)]
        pairs, near = pairs + d, near + d
    bonds, deg = np.full((N, 4), -1, np.int64), np.zeros(N, int)
    for i, j in pairs:
        bonds[i, deg[i]], bonds[j, deg[j]] = j, i
        deg[i] += 1
        deg[j] += 1
    r, c = np.divmod(np.arange(300), 20)
    snake = np.stack([np.where(r % 2, 19 - c, c) + 40.0, r + 42.0], 1)
    out = []
    for _ in range(n_frames):
        pos = rng.random((N, 2)) * L
        if kind in ("base", "chain"):
            pos[:300] = snake
        if kind == "gather":
            a, q = 2 * np.pi * rng.random(300), 6 * np.sqrt(rng.random(300))
            pos[500:1100:2] = np.array([[50.0, 50.0], [0.0, 0.0], [50.0, 0.0]])[np.arange(300) % 3] \
                + np.stack([q * np.cos(a), q * np.sin(a)], 1)
        i, j = np.array(near).T
        a = 2 * np.pi * rng.random(len(i))
        pos[j] = pos[i] + np.stack([np.cos(a), np.sin(a)], 1)
        out.append((pos % L, bonds))
    return out, ty, L, [[25.0, 25.0], [75.0, 25.0], [25.0, 75.0], [75.0, 75.0]]


def synth(rng, s9=0.12, s0=0.02, trend=None, o2=None):
    """Synthetic summaries of the two arms (exp-018's generator): S = 10⁴ (s9 − s0) / 3. trend: S added at time t.
    o2: {arm: (block values without, with the stored bonds)}."""
    runs, _ = T18.synth_pair(rng, s9, s0)
    if trend:
        runs["F9"]["pair_far"] = np.asarray(runs["F9"]["pair_far"]) + 0.3 * np.array([trend(t) for t in runs["F9"]["t"]]
                                                                                  )[:, None] * np.array([1.0, 0.0])
    for a in ARMS:
        n = len(runs[a]["t"])
        block = np.clip(M.block_index(runs[a]["t"], TP_MAIN), 0, None)
        for v, k in enumerate(("o2_ex", "o2_bw")):
            runs[a][k] = 3.0 + 0.001 * rng.standard_normal(n) if o2 is None else np.asarray(o2[a][v])[block]
    return runs


def cmd_selftest():
    t0, res = time.time(), []

    def check(name, cond, info=""):
        res.append(bool(cond))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    rng, tp = np.random.default_rng(19), TP_MAIN
    # --- chemistries against the README
    for c in CHEMS:
        f, ci, (meet, val, start, ceil) = state_facts(M.src_state(c, "D"), ci19(c)), ci19(c), README_TABLE[c]
        check(f"{c}: pair {PAIRS[c]}, meet, valences, start bonds and ceiling = the README table",
              abs(f["meet"] - meet) <= 0.6 and tuple(ci["valence"][t] for t in sorted(set(PAIRS[c]))) == val
              and f["pair_bonds_per_1e4"] == start and abs(f["ceiling_per_1e4"] - ceil) <= 0.5,
              f"{f['meet']:.1f} {f['pair_bonds_per_1e4']:.0f} {f['ceiling_per_1e4']:.1f}")
        check(f"{c}: not self-catalysed (λ_self < 1.5)", E.lam_self(M.chem_info(c), *PAIRS[c]) < E.LAMSELF_MIN)
    check("ceiling: a–b is the smaller of the two valence totals, a–a half of one", ceiling([10, 90], [1, 3], 0, 1) == 1000
          and ceiling([10, 90], [1, 3], 1, 1) == 13500)
    # --- graph and neighbour helpers
    L, P = 100.0, rng.random((900, 2)) * 100.0
    P[:4] = [[0.1, 50], [99.9, 50], [0.1, 0.1], [99.9, 99.9]]
    dd = P[:, None] - P[None]
    dd -= L * np.round(dd / L)
    want = {(i, j) for i, j in zip(*np.nonzero(np.sqrt((dd ** 2).sum(-1)) < 5.0)) if i < j}
    a, b = close_pairs(P, L, 5.0)
    got = {(min(i, j), max(i, j)) for i, j in zip(a.tolist(), b.tolist())}
    check("neighbour pairs: cell list = all distances, each pair once, across the box edge too",
          got == want and len(a) == len(want) and {(0, 1), (2, 3)} <= got, f"{len(a)} pairs")
    bd = np.full((3000, 4), -1, np.int64)
    dg = np.zeros(3000, int)
    for i, j in rng.integers(0, 3000, (3500, 2)):
        if i != j and max(dg[i], dg[j]) < 4 and j not in bd[i]:
            bd[i, dg[i]], bd[j, dg[j]] = j, i
            dg[i] += 1
            dg[j] += 1
    lab, i, j = C12.components(bd)
    check("cluster sizes = bonds per component of exp-012c's labelling", sorted(cluster_sizes(i, j)) == sorted(
        n for n in np.bincount(lab[i]) if n), f"largest {cluster_sizes(i, j).max()} of {len(i)}")
    check("clusters: a chain of 5, a star of 3, a single bond", sorted(cluster_sizes(
        np.array([1, 2, 3, 4, 5, 10, 10, 10, 20]), np.array([2, 3, 4, 5, 6, 11, 12, 13, 21]))) == [1, 3, 5])
    # --- worlds: chain, gathering, spread
    W_ = {k: world(np.random.default_rng(5), k) for k in ("base", "few", "chain", "gather", "spread")}
    pr = {k: patch_ratio(f, ty, L, vc, (0, 0), 0) for k, (f, ty, L, vc) in W_.items()}
    o2f = lambda k, ex: [C12.o2_snapshot(p, without_pairs(b, W_[k][1], [(0, 0)]) if ex else b, W_[k][2], W_[k][3])["far"][
        "bond_weighted"] for p, b in W_[k][0]]
    ex, al = {k: o2f(k, True) for k in W_}, {k: o2f(k, False) for k in W_}
    check("C: stored bonds spread at random give 1", abs(pr["spread"]["C"] - 1) < 0.15 and not patch_test(pr["spread"], pr["few"])["fires"],
          f"{pr['spread']['C']:.2f} {np.round(pr['spread']['ci95'], 2)}")
    check("C: one long chain has many stored neighbours (exp-018's C fires) but none in other molecules: does not fire",
          pr["chain"]["C_all"] >= C_MIN and pr["chain"]["C_all_ci95"][0] > 1 and not patch_test(pr["chain"], pr["base"])["fires"]
          and pr["chain"]["C"] < 1.2, f"all {pr['chain']['C_all']:.1f}, different molecules {pr['chain']['C']:.2f}")
    check("C: a gathering of separate molecules fires; the same gathering without the lock stops it", patch_test(pr["gather"], pr["few"])["fires"]
          and not patch_test(pr["gather"], pr["gather"])["fires"], f"{pr['gather']['C']:.1f}")
    check("O2 without the stored bonds: the chain changes nothing; with all bonds it is many times larger",
          np.allclose(ex["chain"], ex["base"], rtol=0, atol=1e-12) and min(al["chain"]) > 5 * max(al["base"]),
          f"without {np.mean(ex['chain']):.2f} (base {np.mean(ex['base']):.2f}), all {np.mean(al['chain']):.1f}")
    ty = W_["chain"][1]
    cb, xb = W_["chain"][0][0][1], without_pairs(W_["chain"][0][0][1], W_["chain"][1], [(0, 0)])
    check("bonds removed: exactly the 0–0 ones, in both directions", len(edges(cb)[0]) - len(edges(xb)[0])
          == len(stored_bonds(cb, ty, 0, 0)[0]) == 359 and len(stored_bonds(xb, ty, 0, 0)[0]) == 0
          and (xb >= 0).sum() == 2 * len(edges(xb)[0]))
    i, j = stored_bonds(cb, ty, 0, 0)
    ser = [{"t": t, "keys": i * 4000 + j, "far": np.ones(len(i), bool)} for t in (1500.0, 1510.0, 1520.0)]
    cl = clusters(ser, 4000, tp)
    check("clusters: a chain of 299 bonds and 60 single bonds", cl["largest"] == 299 and abs(cl["mean_bonds"] - 359 / 61) < 1e-9
          and abs(cl["share_of_bonds_in_chains"] - 299 / 359) < 1e-9, str(cl))
    f, ty, L, vc = W_["spread"]
    few = np.where((np.arange(4000) >= 1100) & (np.arange(4000) < 1900), 1, ty)
    few[1900:2000] = 2
    many = patch_ratio(f, few, L, vc, (0, 0), 2)
    check("C: more stored bonds than reference atoms still gives a value (scaled), near 1 for spread bonds",
          many["reference_smaller_than_stock"] and abs(many["C"] - 1) < 0.25, f"{many['C']:.2f}")
    none = patch_ratio([(p, without_pairs(b, ty, [(0, 0)])) for p, b in f], ty, L, vc, (0, 0), 0)
    check("C: no stored bonds gives None and never fires", none["C"] is None and not patch_test(none, pr["few"])["fires"]
          and not patch_test(none, pr["few"])["repeat_ok"])
    # --- the measurements on a real run (exp-015's 1007), also with another window
    ci7, r7 = E.ci15(1007), E.arm_run("F9", 1007)
    d7 = RUNS / r7["id"]
    ctx = Z.RunCtx(d7)
    fr = [ctx.load(START_STEP + 1000 * t) for t in range(1510, 3001, 50)]
    q, q17 = patch_ratio(fr, ctx.types, ctx.L, ctx.vc, (0, 1), 0), O17.clumping(d7, 0, 1, 0, far=R_FAR)
    check("C with the same molecule included = exp-017's function, value and CI", q["C_all"] == q17["C"]
          and q["C_all_ci95"] == q17["ci95"], f"{q['C_all']:.3f}")
    bk = bookkeeping(d7, r7["state"], ci7, START_STEP)
    check("event histogram: start count + events = the stored bonds of all 31 snapshots at 50 τ, and every pair type "
          "closes exactly from start to end", bk["ok"] and bk["box"][0] == 13 and len(bk["t"]) == 121)
    bad = bookkeeping(d7, str(d7 / "final_state"), ci7, START_STEP)
    check("event histogram: a wrong start state is caught", not bad["ok"] and bad["snapshots_differing"])
    tw = dataclasses.replace(tp, late=(2000.0, 3000.0))
    S7 = summarise_run({"run": r7, "ci": ci7, "tp": tw, "rdir": str(d7)})
    check("another late window: 10 blocks, C over 20 snapshots, and the time course holds the snapshots before it",
          len(M.block_mean(S7["t"], S7["o2_ex"], tw)) == 10 and S7["C"]["snapshots"] == 20
          and S7["early"]["t"][:2] == [1500.0, 1510.0] and len(S7["early"]["t"]) == 50 and not S7["config_errors"])
    check("long window: 4500–6000 τ, 15 blocks, last part 500 τ", TP_LONG.coarse_times()[0] == 4500.0
          and TP_LONG.coarse_times()[-1] == 6000.0 and TP_LONG.nblocks() == 15 and TP_LONG.last_part == 500.0)
    # --- stock and steady state
    s = stock(synth(rng), tp)
    check("stock: 0.10 x 1000 bonds over 3000 far atoms = 333 per 10⁴; flat is not rising; passes",
          abs(s["S"] - 333.3) < 2 and not s["still_rising"] and stock_test(s)["fires"], f"{s['S']:.1f} z {s['z']:.1f}")
    up = lambda S, slope: stock(synth(rng, 0.02, trend=lambda t: S + slope * (t - 2250)), tp)
    s = up(250, 0.12)
    check("stock: 250 with the last 500 τ 24 % higher is still rising; 16 % is not", s["still_rising"]
          and not up(250, 0.08)["still_rising"] and abs(s["S"] - 250) < 2 and not stock_test(s)["fires"],
          f"{s['last500_over_full']:.2f}")
    s, down = up(1000, 0.05), up(320, -0.06)
    check("A1.1: a stock of 1000 with a slow drift passes although its z is below 3.5; 320 that ends at 290 does not pass",
          s["z"] < 3.5 and s["n_eff"] == 2.0 and stock_test(s)["fires"] and not s["still_rising"]
          and abs(down["S"] - 320) < 2 and down["last500"] < 300 and not stock_test(down)["fires"],
          f"z {s['z']:.1f}, uncorrected {s['z_uncorrected']:.1f}, S/SE {s['S'] / s['se']:.0f}")
    # --- organisation rules
    V = lambda r1, z1, r2, z2: {"without": {"rel": r1, "z": z1}, "with": {"rel": r2, "z": z2}}
    check("O1, O3: 2 % at z 3.8 in both versions and one sign fires; 1.9 %, z 3.7, or opposite signs do not",
          org_test(V(.02, 3.8, .02, 3.8))["fires"] and not org_test(V(.019, 9, .05, 9))["fires"]
          and not org_test(V(.05, 3.7, .05, 9))["fires"] and not org_test(V(-.05, -9, .05, 9))["fires"]
          and org_test(V(-.05, -1, -.05, -1))["repeat_ok"])
    big = T18.synth_pair(rng, 0.50, 0.02, take_valence=True)[0]
    for a in ARMS:
        big[a]["o2_ex"] = np.asarray(big[a]["o2_bw"]) * (0.9 if a == "F9" else 1.0)
    o = org_contrasts(big, tp)
    check("a stock that only takes valence lowers O1 and O2 without the storage pairs, and none of O1–O3 fires (A1.3)",
          all(o[m]["without"]["rel"] < -ORG_DELTA for m in ("O1", "O2")) and o["O2"]["without"]["z"] < -ORG_Z
          and not any(org_test(o[m])["fires"] for m in ORG_VERSIONS))
    check("O1, O2 and O3 each have both versions; O2 up by 5 % in both fires", all(
        set(v) == {"without", "with"} for v in ORG_VERSIONS.values()) and org_test(V(.05, 9, .05, 9))["fires"])
    P_ = lambda c, lo, hi: {"C": c, "ci95": [lo, hi]}
    c34, no = P_(1.65, 1.38, 1.92), P_(None, None, None)
    check("A1.2: 1034's numbers, 1.60 [1.52, 1.68] against 1.65 [1.38, 1.92] in F0, do not fire and do not repeat",
          not patch_test(P_(1.60, 1.52, 1.68), c34)["fires"] and not patch_test(P_(1.60, 1.52, 1.68), c34)["repeat_ok"])
    check("A1.2: seed 1 needs F9's lower bound above F0's upper bound; seed 2 needs C ≥ 1.5 and more than F0",
          patch_test(P_(2.2, 1.93, 2.5), c34)["fires"] and not patch_test(P_(2.2, 1.91, 2.5), c34)["fires"]
          and patch_test(P_(1.7, .5, 3), c34)["repeat_ok"] and not patch_test(P_(1.49, 1.2, 2), P_(1., .9, 1.1))["repeat_ok"]
          and patch_test(P_(1.5, 1.2, 2), P_(1., .9, 1.1))["fires"] and not patch_test(P_(1.5, .99, 2), P_(.5, .4, .6))["fires"])
    check("A1.2: no C in F0, or no neighbouring stored bonds there (C = 0), and C does not decide",
          not any(patch_test(P_(3, 2, 4), x)[y] for x in (no, P_(0., 0., 0.)) for y in ("fires", "repeat_ok")))
    led = lambda c, li=0.0, base=True: ledger19({"ok": False, "ok_exp014": base, "strict": {
        "closure_abs_diff": c, "light_abs_diff": li, "light_tol": 0.0, "closure_tol": 2e-11, "ok": False}})["ok"]
    check("A1.4: closure 5e-10 kT passes, 2e-9 fails; a light-line error, a failed base check or no closure still fail; "
          "exp-015's own tolerance is untouched", led(5e-10) and not led(2e-9) and not led(0.0, 1e-12)
          and not led(0.0, base=False) and not led(None) and E.CLOSURE_TOL == 2e-11)
    # --- the worlds through the rows
    per = lambda k, runs: {"stock": stock(runs, tp), "organisation": org_contrasts(runs, tp), "C": pr[k], "C_F0": pr["base" if k == "chain" else "few"]}
    calm = tests_for(per("spread", synth(rng, 0.03)))
    chain = tests_for(per("chain", synth(rng, o2={"F9": (ex["chain"], al["chain"]), "F0": (ex["base"], al["base"])})))
    gather = tests_for(per("gather", synth(rng)))
    check("calm world: nothing fires", not any(calm[m]["fires"] for m in ORG_NAMES + ("stock",)))
    check("chain world: the stock fires, no organisation test does, though O2 with all bonds is far up",
          chain["stock"]["fires"] and not any(chain[m]["fires"] for m in ORG_NAMES) and chain["O2"]["rel"]["with"] > 5)
    six = lambda *t: {(c, "main"): (t[n] if n < len(t) else calm) for n, c in enumerate(CHEMS)}
    k3 = [(c, "main") for c in sorted(CHEMS[:3])]
    d = decide(True, six(chain, chain, chain), {})
    check("chain world in three chemistries: seed 2 for those three, then row 3, never row 2", d["row"] is None
          and d["seed2_needed"] == k3 and decide(True, six(chain, chain, chain), {k: chain for k in k3})["row"] == 3)
    g = (CHEMS[0], "main")
    check("row 2: a gathering in one chemistry asks for its seed 2; repeated → 2; not repeated → 4",
          decide(True, six(gather), {})["seed2_needed"] == [g] and decide(True, six(gather), {g: gather})["row"] == 2
          and decide(True, six(gather), {g: calm})["row"] == 4)

    # --- rows on constructed tests
    def T(S=10.0, last=None, rising=False, **org):
        t = {"stock": stock_test({"S": S, "last500": S if last is None else last, "z": 0.1, "still_rising": rising}),
             **{m: {"fires": False, "repeat_ok": False, "sign": 0} for m in ORG_NAMES}}
        for m, v in org.items():
            t[m] = {"fires": True, "repeat_ok": True, "sign": v}
        return t
    lo, hi, ri = T(), T(400), T(250, rising=True)
    m_ = lambda n: (CHEMS[n], "main")
    six = lambda *t: {m_(n): (t[n] if n < len(t) else lo) for n in range(6)}
    check("row 1: a failed check comes before everything", decide(False, six(T(O1=1)), {m_(0): T(O1=1)})["row"] == 1)
    check("row 4: nothing reaches 300; two of six do", decide(True, six(), {})["row"] == 4
          and decide(True, six(hi, hi), {})["row"] == 4 and decide(True, six(hi, hi), {})["seed2_needed"] == [])
    check("row 3: three pass → seed 2; all repeat → 3; one below 300 on seed 2 → 4; 299, or 299 "
          "in the last 500 τ, does not pass; a low z does not matter",
          len(decide(True, six(hi, hi, hi), {})["seed2_needed"]) == 3
          and decide(True, six(hi, hi, hi), {m_(n): T(300) for n in range(3)})["row"] == 3
          and decide(True, six(hi, hi, hi), {m_(0): hi, m_(1): hi, m_(2): T(299)})["row"] == 4
          and not T(299)["stock"]["fires"] and not T(400, 299)["stock"]["fires"]
          and decide(True, six(hi, hi, hi), {m_(0): hi, m_(1): hi, m_(2): T(400, 299)})["row"] == 4)
    d = decide(True, six(hi, hi, ri), {})
    L_ = (CHEMS[2], "long")
    check("steady state: 250 and still rising next to two that pass asks for the long run, not row 4",
          d["row"] is None and d["long_needed"] == [L_] and d["seed2_needed"] == [])
    d2 = decide(True, {**six(hi, hi, ri), L_: hi}, {})
    check("after the long run at 400: seed 2, of the same length; repeated → 3; the long run at 280 → 4, flagged if it "
          "still rises", d2["seed2_needed"] == sorted([m_(0), m_(1), L_])
          and decide(True, {**six(hi, hi, ri), L_: hi}, {m_(0): hi, m_(1): hi, L_: hi})["row"] == 3
          and decide(True, {**six(hi, hi, ri), L_: T(280, rising=True)}, {})["row"] == 4
          and decide(True, {**six(hi, hi, ri), L_: T(280, rising=True)}, {})["rising_after_long"] == [L_])
    d = decide(True, six(ri), {})
    check("still rising alone cannot make three of six: row 4, and it is listed", d["row"] == 4
          and d["rising_but_cannot_change_the_row"] == [m_(0)])
    check("three rising chemistries all get the long run", len(decide(True, six(ri, ri, ri), {})["long_needed"]) == 3)
    d = decide(True, six(hi, hi, hi, ri), {m_(0): hi, m_(1): hi, m_(2): lo})
    check("a stock that fails its repeat makes a rising chemistry count again: long run", d["long_needed"] == [(CHEMS[3], "long")])
    d = decide(True, six(hi, hi, T(320, 290)), {})
    check("a stock that falls below 300 at the end gives row 4 with two others, and says why",
          d["row"] == 4 and d["stock_state"][m_(2)] == "below 300 in the last 500 τ")
    o1, neg = T(O1=1), T(O1=-1)
    check("row 2 before row 3; the other sign or another metric on seed 2 does not count; an open organisation repeat "
          "comes before any long run", decide(True, six(T(400, O1=1), hi, hi), {m_(0): T(400, O1=1)})["row"] == 2
          and decide(True, six(o1), {m_(0): neg})["row"] == 4 and decide(True, six(o1), {m_(0): T(C=1)})["row"] == 4
          and decide(True, six(o1, hi, hi, ri), {})["seed2_needed"] == [m_(0)]
          and decide(True, six(o1, hi, hi, ri), {})["long_needed"] == [])
    check("an effect in a long run is repeated by a long seed-2 run", decide(True, {**six(hi, hi, ri), L_: T(O2=1)}, {})[
        "seed2_needed"] == [L_] and decide(True, {**six(hi, hi, ri), L_: T(O2=1)}, {L_: T(O2=1)})["row"] == 2)
    # --- the patch rule for exp-018: exp-015's runs at 0.4, and its rows on a constructed result
    q, q2 = patches18(1007, 0.4, 1), patches18(1016, 0.4, 1)
    check("exp-018 rule at 0.4: C of F9 = exp-018's own; 1007 does not fire; 1016's F0 has no neighbouring stored bonds",
          q["F9"]["C"] == q17["C"] and q["test"]["F0_usable"] and not q["test"]["fires"] and q2["F0"]["C"] == 0
          and not q2["test"]["F0_usable"], f"{q['F9']['C']:.2f} against {q['F0']['C']:.2f}")
    k18 = [T18.key(c, d) for c in T18.CHEMS for d in T18.RHO_NEW]
    off, yes = patch_test(P_(1.6, 1.52, 1.68), c34), patch_test(P_(2.2, 2.0, 2.5), c34)
    zero = {"stock": {"fires": False, "repeat_ok": False}, **{m: {"fires": False, "repeat_ok": False, "sign": 0}
                                                              for m in ORG_NAMES}}
    doc = {"missing": [], "checks": {"ok": True}, "start_states": {k18[0]: {"gel": False}}, "tests_seed2": {},
           "tests_seed1": {k: {**zero, "C": {"fires": True, "repeat_ok": True, "sign": 1}} for k in k18}}
    one = {k: yes if k == "1016@0.8" else off for k in k18}
    doc2 = {**doc, "tests_seed2": {"1016@0.8": zero}}
    check("exp-018 rows with the new C: old C alone → 4; one real gathering → its seed 2, then row 2; incomplete → no row",
          decide18(doc, {k: off for k in k18}, {})["row"] == 4 and decide18(doc, one, {})["seed2_needed"] == [(1016, 0.8)]
          and decide18(doc2, one, {"1016@0.8": yes})["row"] == 2 and decide18(doc2, one, {"1016@0.8": off})["row"] == 4
          and decide18({**doc, "missing": ["x"]}, one, {})["row"] is None)
    tmp = pathlib.Path(tempfile.mkdtemp())
    try:
        with patched(T18, EXP_DIR=tmp):
            check("exp-018 rule refuses the new densities before exp-018's result.json exists",
                  E._raises(cmd_exp018) and E._raises(lambda: cmd_exp018(0.8)))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    # --- plans, commands, targets
    pm, p2, pl = plan("main"), plan("seed2", [(1115, "main"), (1103, "long")]), plan("long", [(1115, "main")])
    check("plans: main 12 x 3000 τ, seed 2 = 2 per target at the target's length, long 2 x 6000 τ; ids unique",
          [len(pm), len(p2), len(pl)] == [12, 4, 2] and len({r["id"] for r in pm + p2 + pl}) == 18
          and {r["steps"] for r in pm} == {3_000_000} and [r["steps"] for r in p2] == [3_000_000] * 2 + [6_000_000] * 2
          and {r["steps"] for r in pl} == {6_000_000} and pl[0]["id"] == "exp-019-c1115-F9-long"
          and p2[2]["id"] == "exp-019-c1103-F9s2-long")
    check("targets: 1115,1103:long; empty, unknown chemistry and unknown window are refused",
          parse_targets("1115,1103:long") == [(1115, "main"), (1103, "long")] and parse_targets(None) is None
          and all(E._raises(f) for f in (lambda: plan("seed2"), lambda: plan("long", []), lambda: plan("long", [(1007, "main")]),
                                         lambda: plan("seed2", [(1115, "x")]))))
    strip = lambda cmd, drop: [x for i, x in enumerate(cmd) if x not in drop and cmd[i - 1] not in drop]
    dr = ("--state", "--run-id", "--experiment")
    check("engine command = exp-015's for F9, F0 and seed 2 (paths and names aside); long differs in --steps only",
          strip(engine_cmd(pm[0]), dr) == strip(E.engine_cmd(E.arm_run("F9", 1007)), dr)
          and strip(engine_cmd(p2[0]), dr) == strip(E.engine_cmd(E.arm_run("F9", 1007, 2)), dr)
          and strip(engine_cmd(pl[0]), dr + ("--steps",)) == strip(engine_cmd(pm[0]), dr + ("--steps",))
          and engine_cmd(pl[0])[engine_cmd(pl[0]).index("--steps") + 1] == "6000000"
          and engine_cmd(pm[0])[engine_cmd(pm[0]).index("--experiment") + 1] == EXP_ID)
    ks = keep_steps(3000)
    check("snapshots kept: t = 0, every 50 τ, every 10 τ in 1500–3000 (and 4500–6000 for long); all on the 10 τ cadence",
          len(ks) == 181 and START_STEP in ks and {START_STEP + E.tstep(t) for w in WINDOWS for t in
                                                   WINDOWS[w][1].coarse_times()} <= keep_steps()
          and M.keep_steps() <= ks and all((x - START_STEP) % 10_000 == 0 for x in keep_steps()) and len(keep_steps()) == 361)
    # --- the runner, with a stand-in for the engine
    tmp = pathlib.Path(tempfile.mkdtemp())
    try:
        fake = ("import json,sys,pathlib\nd=pathlib.Path(sys.argv[1]);n=int(sys.argv[2]);(d/'snapshots').mkdir(parents=True)\n"
                "(d/'final_state').mkdir()\nfor s in range(700000,700001+n,10000):\n"
                "  [(d/'snapshots'/f).write_text('') for f in (f'pos_{s}.f32',f'bonds_{s}.i32')]\n"
                "[(d/f).write_text('{}') for f in ('rxn_hist.jsonl','config.json','final_state/meta.json')]\n"
                "(d/'progress.json').write_text(json.dumps({'status':'done','step':700000+n}))\n")
        (tmp / "st").mkdir()
        (tmp / "st" / "meta.json").write_text("{}")
        rs = [{**r, "state": str(tmp / "st")} for r in (pm[0], pl[1])]
        tool = pytypes.SimpleNamespace(
            EXP_ID=EXP_ID, STATUS=tmp / "status.json", LOG_ROOT=tmp / "logs", SIDECAR=SIDECAR, DEFINITIONS=DEFINITIONS,
            is_done=lambda r: is_done(r, tmp), check_config=lambda r, d: [],
            engine_cmd=lambda r: [sys.executable, "-c", fake, str(tmp / r["id"]), str(r["steps"])])
        log = Z.Logger(tmp / "main.stdout")
        with patched(E, RUNS=tmp, POLL_S=0.05), patched(M, RUNS=tmp):
            ok1 = run_jobs(rs, 2, log, "main", tool)
            kept = [len(list((tmp / r["id"] / "snapshots").glob("pos_*"))) for r in rs]
            stamp = (tmp / rs[0]["id"] / SIDECAR).stat().st_mtime_ns
            ok2 = run_jobs(rs, 2, log, "main", tool)
        txt = (tmp / "main.stdout").read_text()
        check("runner (stand-in engine): both runs done, pruned to 181 and 361 snapshots, log ends in 'finished main: 2/2'; "
              "started again it repeats nothing", ok1 and ok2 and kept == [181, 361] and txt.count("finished main: 2/2") == 2
              and txt.count(": done (") == 2 and stamp == (tmp / rs[0]["id"] / SIDECAR).stat().st_mtime_ns, str(kept))
        sc = json.loads((tmp / rs[0]["id"] / SIDECAR).read_text())
        (tmp / rs[0]["id"] / "snapshots" / "pos_750000.f32").unlink()
        check("sidecar: exp-018's fields, label v0.6; a run with a missing snapshot is not done", sc["spec_label"] == SPEC
              and sc["set"] == "main" and not is_done(rs[0], tmp) and is_done(rs[1], tmp))
        with patched(sys.modules[__name__], SMOKE_DIR=tmp / "no"):
            check("run refuses to start before the smoke has passed", E._raises(lambda: cmd_run("main", 4)))
        (tmp / "result.json").write_text(json.dumps({"seed2": {"needed": [[1115, "main"], [1103, "long"]]},
                                                     "long": {"needed": []}}))
        with patched(sys.modules[__name__], EXP_DIR=tmp):
            check("seed2 and long read their targets from result.json", default_targets("seed2") == [(1115, "main"), (1103, "long")]
                  and not default_targets("long"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    import exp019 as T_
    check("runner interface of exp015.run_jobs is complete", all(hasattr(T_, x) for x in (
        "EXP_ID", "STATUS", "LOG_ROOT", "SIDECAR", "DEFINITIONS", "is_done", "check_config", "engine_cmd")))
    # --- the smoke's checks and the config check, on exp-018's own 25 τ smoke at 0.4 (1007, engine label v0.6)
    s4 = RUNS / "exp-018-smoke"
    if (s4 / "d04-F9-dup" / "final_state" / "meta.json").exists():
        r = {**arm_run("F9", 1007), "state": str(RUNS / "exp-018-exports" / "F9-c1007-d04")}
        q = smoke_eval(r, s4 / "d04-F9", s4 / "d04-F9-dup", ci7)
        check("smoke checks pass on exp-018's 0.4 smoke of 1007: ledger, determinism, config, event count", q["pass"],
              f"{q['config_errors']} {q['steps_per_sec']}")
        q = smoke_eval(r, s4 / "d04-F9", s4 / "d02-F9-dup", ci7)
        check("smoke checks fail when the copies differ", not q["pass"] and not q["determinism_ok"])
        good, tmp = T18.load_cfg(s4 / "d04-F9"), pathlib.Path(tempfile.mkdtemp())
        try:
            def errs(mut, rec=r, ign=("steps",)):
                c = json.loads(json.dumps(good))
                mut(c)
                (tmp / "config.json").write_text(json.dumps(c))
                return check_config(rec, tmp, ign)
            muts = {"G1": lambda c: c["kinetic_lock"].update(G1=0.0), "arm A": lambda c: c["kinetic_lock"].update(arm="A"),
                    "old label": lambda c: c.update(spec_version="v0.5-draft"), "L": lambda c: c.update(L=223.6),
                    "vent": lambda c: c["vents"][0].update(R=9.0), "T_L": lambda c: c["light"].update(T_L=2.0),
                    "kappa0": lambda c: c["physics"].update(kappa0=4.0), "seed": lambda c: c.update(run_seed=2),
                    "chemistry": lambda c: c["chemistry"].update(seed=1115), "K": lambda c: c["chemistry"].update(K=4),
                    "cadence": lambda c: c["rxn_hist"].update(hist_every=1), "cap": lambda c: c["kinetic_lock"].update(
                        kappa0_cap=9.0), "new law": lambda c: c.update(new_law=True)}
            miss = [k for k, f in muts.items() if not errs(f)]
            check("config check: passes as it is; each of 13 changes is caught; so is a wrong length", not errs(lambda c: None)
                  and not miss and errs(lambda c: None, ign=()), str(miss))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    for c in CHEMS:
        for a in ARMS:
            e = check_export(a, c)
            if e is not None:
                check(f"export {a}-c{c}: start state's bytes, laws, label v0.6, G1, L", not e, "; ".join(e))
    print(f"selftest: {sum(res)}/{len(res)} passed in {time.time() - t0:.1f}s")
    return all(res)


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build").add_argument("--force", action="store_true")
    sub.add_parser("smoke")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=("main", "seed2", "long"))
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--targets", default=None, help="chem[:long],... (default: what result.json asks for)")
    sub.add_parser("status")
    sub.add_parser("selftest")
    p = sub.add_parser("validate")
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("exp018").add_argument("--density", type=float, default=None)
    p = sub.add_parser("analyze")
    p.add_argument("--out")
    p.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.cmd == "build":
        ok = cmd_build(a.force)
    elif a.cmd == "smoke":
        ok = cmd_smoke()
    elif a.cmd == "run":
        ok = cmd_run(a.set, a.jobs, parse_targets(a.targets))
    elif a.cmd == "status":
        cmd_status()
        ok = True
    elif a.cmd == "selftest":
        ok = cmd_selftest()
    elif a.cmd == "exp018":
        ok = cmd_exp018(a.density)
    elif a.cmd == "validate":
        ok = cmd_validate(jobs=a.jobs)
    else:
        ok = cmd_analyze(a.out, a.jobs) is not None
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
