"""exp-018 "Does density raise the stored stock, or bring organisation?" on the GPU engine, as preregistered in
lab/experiments/exp-018-density/README.md with its pre-run amendment A1. Spec v0.6. Density is a world condition: only
L (and with it the vent positions and the start state) changes. A thin layer over exp003.py (start-state protocol),
exp013.py (M), exp014.py (W), exp015.py (E) and exp-017's analyze.py (O17).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp018.py init                         # CPU: the 6 random initial states (t = 0)
    $PY engine/tools/exp018.py run --set init --jobs 4      # GPU: 6 x 700 τ -> the start states
    $PY engine/tools/exp018.py build                        # CPU: F9/F0 exports from the start states
    $PY engine/tools/exp018.py pilot                        # CPU: start-state facts (gel, saturation, far shares, ...)
    $PY engine/tools/exp018.py smoke                        # GPU: 25 τ of F9 at each density, 1007
    $PY engine/tools/exp018.py run --set main --jobs 4      # GPU: 12 x 3000 τ, resumable
    $PY engine/tools/exp018.py analyze [--out DIR] [--jobs N]   # result.json (seed2.needed lists what seed 2 needs)
    $PY engine/tools/exp018.py run --set seed2 --jobs 4 [--targets 1016:0.8,1043:0.8]
    $PY engine/tools/exp018.py status | selftest
    $PY engine/tools/exp018.py repro [--gpu]                # the init path at 0.4 against exp-003's files, 1007
    $PY engine/tools/exp018.py smoke --density 0.4          # GPU: the smoke's code path on the exp-003 start state

Detached: nohup caffeinate -i $PY engine/tools/exp018.py run --set main --jobs 4 >/dev/null 2>&1 &
  (runner log runs/exp-018-<set>.stdout, status runs/exp-018-runner.json, engine logs runs/exp-018-logs/).
GPU commands (run, smoke, repro --gpu) need the Metal device: outside the Claude Code sandbox. READ-ONLY on every
exp-003, exp-013, exp-014 and exp-015 run and export.

Interpretations of the README (decided before any run; the lead may overrule):
  D1  Stored pair = the exp-015 primary pair of each chemistry: 1007 (0, 1), 1016 (0, 5), 1043 (0, 1). Partner = its
      more saturated type at the 0.4 start state (exp-015 README table): 1, 0, 0.
  D2  S per snapshot = 10⁴ x far stored-pair bonds / far atoms of all types; S(ρ) = mean over the 15 blocks of
      [F9 − F0], SE = exp013.ar1_sample. The "10 more bonds" floor is applied to S, i.e. per 10⁴ far atoms. z of
      S(ρ) − S(0.4) = difference / √(SE² + SE²), read as a t with Welch's degrees of freedom and converted to z
      (exp-013's convention, stricter when n_eff is small): z_welch decides (A2.1). The plain ratio is reported as z.
  D3  Far = d ≥ 4.7σ from the vent edge r_e = 1.2 R_v = 9.6σ (r ≥ 14.3σ), as in exp-013 to exp-016, for S, O1–O3
      and the budget, and for C (A2.2: exp-017's function is called with this boundary; exp-017 itself used 12.7σ).
      A1.3's area shares (96 / 92 / 84 %) are those of 12.7σ; both are reported.
  D4  O1, O3: composition-standardised to F0's far type fractions at the same density and seed (F0 plays the base role
      A0 had). "Relative" = / |mean F0|.
  D5  Row 2 for O1, O3: every condition of A1.1 (|rel| ≥ 0.02, |z| ≥ 3.8, and ≥ 0.02 from the same quantity at 0.4)
      must hold in both versions (without and with the storage-capable pairs), with one sign (A1.2). Each version is
      compared with its own version at 0.4.
  D6  Seed-2 repeat of O1–O3: same metric and sign, |rel| ≥ 0.02 and ≥ 0.02 from the seed-2 0.4 contrast, both
      versions, no z. C: C ≥ 1.5 on seed 2 (no CI). Stock: ratio ≥ 2 against the seed-2 0.4 stock.
  D7  Row 3: the ≥ 2 chemistries must pass at the same density. S(0.4) ≤ 0 gives no ratio and fails.
  D8  Gel: a chemistry and density whose start state has its largest molecule > 50 % of the atoms is not run in the
      main set and never scored; it counts as "no effect" in the 2 of 3.
  D9  Row 1: exp-015's ledger check (strict: closure ≤ 2e-11 kT, light line exact), snapshot checks, config checks,
      start-state protocol checks and the smoke. F0's dilute-gas excited fraction (row 1 in exp-015) is reported only:
      this README does not list it.
  D10 "Free excited partners" need e, which only the final state stores: far atoms of a stored-pair type that are
      excited and below full valence, per 100σ² of far area and per 10⁴ far atoms (one snapshot per run).
  D11 "Seed 2 only for the chemistries and density that fire": stock targets are requested only if ≥ 2 chemistries fire
      at that density (row 3 would fire); organisation targets always.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import contextlib
import dataclasses
import importlib.util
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
import exp003 as P3  # noqa: E402  (the start-state protocol)
import exp012c as C12  # noqa: E402  (components)
import exp015 as E  # noqa: E402

M, W, X, Z = E.M, E.W, E.X, E.Z
_SRC_STATE_04 = M.src_state         # bound here: build and check_export patch M.src_state
REPO, BIN, RUNS = E.REPO, E.BIN, E.RUNS
_spec = importlib.util.spec_from_file_location(
    "exp017_analyze", REPO / "lab" / "experiments" / "exp-017-organisation-seed2" / "analyze.py")
O17 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(O17)

EXP_ID = "exp-018"
EXP_DIR = REPO / "lab" / "experiments" / "exp-018-density"
INIT = RUNS / "exp-018-init"
EXPORTS = RUNS / "exp-018-exports"
LOG_ROOT = RUNS / "exp-018-logs"
STATUS = RUNS / "exp-018-runner.json"
SMOKE_DIR = RUNS / "exp-018-smoke"
SIDECAR = "exp018-run.json"

# ============================================================================ preregistered constants (one block)
CHEMS = (1007, 1016, 1043)
RHO_REF = 0.4                       # reused from exp-015 (F9, F0; seeds 1 and 2)
RHO_NEW = (0.2, 0.8)
STOCK_RATIO = 2.0                   # row 3: S(ρ) / S(0.4) ≥ 2 (seed 1 and seed 2)
STOCK_Z = 3.5                       # row 3: z of S(ρ) − S(0.4) (seed 1)
STOCK_MORE = 10.0                   # row 3: at least 10 more bonds per 10⁴ far atoms (seed 1)
STOCK_MIN_CHEMS = 2                 # row 3: in ≥ 2 of 3 chemistries
ORG_DELTA = 0.02                    # row 2: |[F9 − F0] / F0| ≥ 0.02
ORG_Z = 3.8                         # row 2: |z| ≥ 3.8 (seed 1)
ORG_VS_REF = 0.02                   # A1.1: differs from the same contrast at 0.4 by ≥ 0.02
C_MIN, C_CI_LOW = O17.C_MIN, 1.0    # row 2: C ≥ 1.5 with the CI lower bound > 1 (seed 1)
GEL_FRACTION = 0.5                  # stop: largest molecule > 50 % of the atoms
ORG_VERSIONS = {"O1": {"without": "ends_ex", "with": "ends_in"}, "O3": {"without": "eb_ex", "with": "eb_in"},
                "O2": {"all": "o2_bw"}}   # A1.2: O1 and O3 without and with the storage-capable pairs
ACTIONS = {
    1: "A check fails: stop and debug.",
    2: "Organisation at a new density, repeated on seed 2: study what forms there first. That density becomes the "
       "working condition.",
    3: "No organisation, but the stock is ≥ 2x in ≥ 2 of 3 chemistries: adopt that density for the organisation work "
       "(ADR), then test a larger world there.",
    4: "Neither: density is not the lever. Next: composition, by picking drawn chemistries whose storing partners are "
       "abundant and unsaturated. No law change.",
}
# ---------------------------------------------------------------------------- setup constants
PARTNER = {c: E.README_TABLE[c][2] for c in CHEMS}           # D1
ARMS = ("F9", "F0")
SPEC = W.SPEC_V06                   # "v0.6": engine and export label of the new F runs
SPEC_START = "v0.2.3"
T_L, START_STEP = E.T_L, E.START_STEP
START_TAU = 700
R_FAR = X.R_E + X.ELL_S             # D3: 14.3 σ from the vent centre
SMOKE_CHEM, SMOKE_TAU = 1007, 25
MAX_JOBS = 4
DEFINITIONS = {
    "stock": "10⁴ x far stored-pair bonds / far atoms (all types), per snapshot; S = [F9 − F0], mean of 15 blocks",
    "far": "d ≥ 4.7σ from the vent edge r_e = 9.6σ (r ≥ 14.3σ); C uses exp-017's r ≥ 12.7σ",
    "organisation": "[F9 − F0] / |mean F0|, standardised to F0's far type fractions; without / with the "
                    "storage-capable pairs for O1 and O3",
    "spec_labels": {"F9": SPEC, "F0": SPEC, "start": SPEC_START},
}


# ============================================================================ geometry, names
def box_L(rho):
    """L = √(N/ρ) rounded to f32 (exp-003's own rule at another density)."""
    with patched(P3, DENSITY=float(rho)):
        return P3.box_L()


@contextlib.contextmanager
def patched(mod, **kw):
    """Module globals set for the duration of the block (exp-003 and exp-013 read theirs at call time)."""
    old = {k: getattr(mod, k) for k in kw}
    try:
        for k, v in kw.items():
            setattr(mod, k, v)
        yield
    finally:
        for k, v in old.items():
            setattr(mod, k, v)


def dtag(rho):
    return f"d{int(round(rho * 10)):02d}"


def key(chem, rho):
    return f"{chem}@{rho:g}"


def far_share(L, r=R_FAR):
    """Share of the box area outside the four discs of radius r (< L/4, so they do not overlap)."""
    assert r < L / 4
    return 1.0 - 4 * math.pi * r * r / (L * L)


# ============================================================================ start states (the exp-003 protocol)
def p3_plan(rho, root=None, chems=CHEMS):
    pl = P3.Plan()
    pl.chems, pl.experiment, pl.prefix = list(chems), EXP_ID, EXP_ID
    pl.init_root = pathlib.Path(root or INIT) / dtag(rho)
    return pl


def make_initial(rho, root=None, chems=CHEMS):
    """exp003.cmd_init itself (D and its unused E twin), at density rho."""
    pl = p3_plan(rho, root, chems)
    with patched(P3, DENSITY=float(rho)):
        P3.cmd_init(pl)
    return pl.init_root


def start_run(chem, rho):
    return {"arm": "start", "chem": chem, "rho": float(rho), "seed": 1, "cond": "D", "set": "init",
            "id": f"{EXP_ID}-c{chem}-{dtag(rho)}-start", "start_step": 0, "steps": START_TAU * 1000,
            "state": str(INIT / dtag(rho) / f"c{chem}-D"), "light": False, "lock": None, "G1": None}


def start_dir(chem, rho):
    """The 700 τ start state: exp-003's at 0.4, this experiment's otherwise."""
    return _SRC_STATE_04(chem, "D") if rho == RHO_REF else RUNS / start_run(chem, rho)["id"] / "final_state"


def cmd_init():
    for rho in RHO_NEW:
        make_initial(rho)
    return True


def cmd_repro(gpu=False):
    """The init path at 0.4 for 1007 against exp-003's own files; --gpu also runs the 700 τ and compares the start
    state with runs/exp-003-c1007-D/final_state."""
    chem, out = SMOKE_CHEM, RUNS / "exp-018-repro"
    shutil.rmtree(out, ignore_errors=True)
    new = make_initial(RHO_REF, out, (chem,)) / f"c{chem}-D"
    ref = P3.WORK / "exp003-init" / f"c{chem}-D"
    rep = {"initial_state": compare_states(new, ref)}
    if gpu:
        r = {**start_run(chem, RHO_REF), "state": str(new), "id": "start"}
        E.run_batch([(r, "start")], out, r["steps"], cmd=engine_cmd)
        rep["start_state_700tau"] = compare_states(out / "start" / "final_state", M.src_state(chem, "D"))
        st = [1000 * k for k in range(START_TAU + 1)]
        rf = RUNS / f"exp-003-c{chem}-D"
        rep["rows"] = {f: {k: v for k, v in W.compare_csv(out / "start" / f, rf / f, st).items()
                           if k in ("n_steps", "n_columns", "n_mismatches", "identical")}
                       for f in ("ledger.csv", "metrics.csv")}
        rep["config"] = config_diff(load_cfg(out / "start"), load_cfg(rf))
    ok = all(v["data_identical"] for v in (rep["initial_state"], rep.get("start_state_700tau")) if v) \
        and all(v["identical"] for v in rep.get("rows", {}).values()) and not rep.get("config", {}).get("errors")
    print(json.dumps({**rep, "pass": ok}, indent=1))
    return ok


def compare_states(a, b):
    a, b = pathlib.Path(a), pathlib.Path(b)
    fs = [f for f in ("pos.f64", "types.i32", "bonds.i32", "events.json") if (a / f).exists() or (b / f).exists()]
    same = {f: (a / f).exists() and (b / f).exists() and E.sha(a / f) == E.sha(b / f) for f in fs}
    ma, mb = (json.loads((d / "meta.json").read_text()) for d in (a, b))
    return {"files": same, "sha256": {f: E.sha(a / f) for f in fs if (a / f).exists()},
            "data_identical": all(same.values()),
            "meta_keys_differing": sorted(k for k in set(ma) & set(mb) if ma[k] != mb[k]),
            "meta_keys_added": sorted(set(ma) - set(mb)), "meta_keys_missing": sorted(set(mb) - set(ma))}


def state_facts(d):
    """Structure of one state directory (start or final): §11.2 observables, partner saturation, far shares."""
    from ark_oracle.observe import max_local_density
    d = pathlib.Path(d)
    m = json.loads((d / "meta.json").read_text())
    N, L, chem = m["n"], float(m["l"]), m["chem_seed"]
    pos = np.fromfile(d / "pos.f64", "<f8").reshape(N, 2)
    bonds = np.fromfile(d / "bonds.i32", "<i4").reshape(N, 4)
    ty = np.fromfile(d / "types.i32", "<i4")
    deg, val = (bonds >= 0).sum(1), np.asarray(m["valence"])
    lab, _, _ = C12.components(bonds)
    largest = int(np.bincount(lab).max())
    vc = [[v["x"], v["y"]] for v in m["vents_cfg"]]
    dv = Z.vent_d(pos, L, vc)
    far, far17 = Z.is_far(dv), dv + X.R_E >= O17.FAR
    p = PARTNER[chem]
    sat = float((deg[ty == p] == val[p]).mean())
    out = {"L": L, "density": N / L ** 2, "n_bonds": int((bonds >= 0).sum() // 2), "largest_molecule": largest,
           "largest_fraction": largest / N, "gel": bool(largest / N > GEL_FRACTION),
           "max_atoms_within_1sigma": max_local_density(pos, L), "partner_type": p, "partner_saturation": sat,
           "partner_free_fraction": 1.0 - sat,
           "far_area_share": far_share(L), "far_atom_share": float(far.mean()),
           "far_area_share_r12.7": far_share(L, O17.FAR), "far_atom_share_r12.7": float(far17.mean())}
    if (d / "e.i8").exists():
        e = np.fromfile(d / "e.i8", "i1") != 0
        A = L * L * far_share(L)
        out["free_excited_far"] = {}
        for t in sorted(set(E.PRIMARY[chem])):
            n = int((far & e & (ty == t) & (deg < val[t])).sum())
            out["free_excited_far"][str(t)] = {"n": n, "per_100_sigma2": 100 * n / A, "per_1e4_far_atoms":
                                               1e4 * n / int(far.sum())}
    return out


def start_report(chems=CHEMS, rhos=(RHO_REF,) + RHO_NEW):
    """Pilot report (README, A1.3, A1.5) of every start state that exists."""
    out = {}
    for rho in rhos:
        for c in chems:
            d = start_dir(c, rho)
            if rho != RHO_REF and not is_done(start_run(c, rho)):
                continue
            f = state_facts(d)
            f["protocol_errors"] = check_config(start_run(c, rho), d.parent) if rho != RHO_REF else []
            f["ledger"] = ledger_rows(d.parent)
            f["steps_per_sec"] = Z.engine_sps(d.parent)
            out[key(c, rho)] = f
    return out


def ledger_rows(rdir):
    """The engine's own ledger over a run without a reaction histogram (the start-state runs)."""
    import csv
    rows = list(csv.DictReader(open(pathlib.Path(rdir) / "ledger.csv")))
    lt = json.loads((pathlib.Path(rdir) / "progress.json").read_text())["latest"]
    return {"rows": len(rows), "ok": bool(rows and lt.get("ledger_error") == 0.0 and all(
        r["ledger_ok"] == r["atoms_ok"] == r["bonds_ok"] == "1" and float(r["ledger_error"]) == 0.0 for r in rows))}


# ============================================================================ F9 / F0 exports
def export_dir(arm, chem, rho):
    return EXPORTS / f"{arm}-c{chem}-{dtag(rho)}"


START_FILES = ("pos.f64", "types.i32", "bonds.i32", "events.json")


def stage_start(chem, rho):
    """The start state in the form exp013.build_export was written for: the same bytes, and a meta.json without the
    tables and constants of later laws. Today's exporter and engine write those into every state, also when the laws
    are off, as in the start runs; exp-003's states lack them. build_export then sets each one itself."""
    src, out = start_dir(chem, rho), EXPORTS / f"start-c{chem}-{dtag(rho)}"
    m = json.loads((src / "meta.json").read_text())
    assert m["spec_version"] == SPEC_START and not any(v for k, v in m.items() if k.startswith("law_")), m["spec_version"]
    assert not (src / "e.i8").exists(), "a start state has no excited atoms"
    for k in ("Estar", "chi", "dG"):
        m.pop(k, None)
    m["physics"] = {k: v for k, v in m["physics"].items() if k not in LATER_CONSTANTS}
    m["start_state"] = str(src)
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    for f in START_FILES:
        shutil.copyfile(src / f, out / f)
    (out / "meta.json").write_text(json.dumps(m, indent=1))
    return out


def build_one(arm, chem, rho):
    """exp-015's route (its B2): exp013.build_export on the start state, then exp014.build_light_export with arm F."""
    base, out = export_dir(E.ARM_SRC13[arm], chem, rho), export_dir(arm, chem, rho)
    staged = stage_start(chem, rho)
    with patched(M, src_state=lambda c, drive: staged):
        M.build_export(E.ARM_SRC13[arm], chem, base)
    return W.build_light_export(base, out, T_L, E.ARM_G1[arm], f"{arm}: v0.6, G1 {E.ARM_G1[arm]:g}, density {rho:g}",
                                lock_arm="F", experiment=EXP_ID, spec=SPEC)


def check_export(arm, chem, rho):
    d, base = export_dir(arm, chem, rho), export_dir(E.ARM_SRC13[arm], chem, rho)
    if not (d / "meta.json").exists():
        return None
    errs = [f"{f} not a byte copy" for f in ("pos.f64", "types.i32", "bonds.i32", "e.i8", "events.json")
            if E.sha(d / f) != E.sha(base / f)]
    errs += [f"{f} is not the start state's" for f in START_FILES if E.sha(d / f) != E.sha(start_dir(chem, rho) / f)]
    m, sm = (json.loads((x / "meta.json").read_text()) for x in (d, base))
    errs += W.meta_diff_errors(m, sm, T_L, "F", SPEC)
    with patched(M, src_state=lambda c, drive: EXPORTS / f"start-c{chem}-{dtag(rho)}"):
        errs += E.m_check_export(E.ARM_SRC13[arm], chem, base) or []
    if m["physics"]["G1"] != E.ARM_G1[arm] or m["l"] != box_L(rho):
        errs.append(f"G1 {m['physics']['G1']} L {m['l']}")
    want = P3.vents_for(P3.T_HOT, m["l"])
    if [{k: v[k] for k in w} for v, w in zip(m["vents_cfg"], want)] != want or len(m["vents_cfg"]) != len(want):
        errs.append(f"vents {m['vents_cfg']}")
    return errs


def cmd_build(force=False, rhos=RHO_NEW, chems=CHEMS):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    ok = True
    for rho in rhos:
        for c in chems:
            if rho != RHO_REF and not is_done(start_run(c, rho)):
                print(f"{key(c, rho)}: start state missing (run --set init first)", flush=True)
                ok = False
                continue
            for arm in ARMS:
                if force or not (export_dir(arm, c, rho) / "meta.json").exists():
                    build_one(arm, c, rho)
                errs = check_export(arm, c, rho)
                ok &= not errs
                print(f"{export_dir(arm, c, rho).name}: {'ok' if not errs else errs}", flush=True)
    return ok


# ============================================================================ runs
def arm_run(arm, chem, rho, seed=1):
    """0.4 = exp-015's own run (read only); otherwise a new run of this experiment."""
    if rho == RHO_REF:
        return {**E.arm_run(arm, chem, seed), "rho": rho, "reused": True}
    return {"arm": arm, "chem": chem, "rho": float(rho), "seed": seed, "start_step": START_STEP,
            "steps": E.tstep(E.RUN_TAU), "light": True, "lock": "F", "G1": E.ARM_G1[arm], "src13": E.ARM_SRC13[arm],
            "state": str(export_dir(arm, chem, rho)), "reused": False,
            "id": f"{EXP_ID}-c{chem}-{dtag(rho)}-{arm}" + (E.SEED2_SUFFIX if seed == 2 else "")}


def plan(which, targets=None):
    if which == "init":
        return [start_run(c, rho) for rho in RHO_NEW for c in CHEMS]
    if which == "seed2":
        if not targets:
            raise SystemExit("seed2 needs --targets (or a result.json whose seed2.needed is not empty)")
        bad = [t for t in targets if t[0] not in CHEMS or t[1] not in RHO_NEW]
        if bad:
            raise SystemExit(f"not an exp-018 chemistry and density: {bad}")
    tg = targets if which == "seed2" else [(c, rho) for rho in RHO_NEW for c in CHEMS]
    return [{**arm_run(a, c, rho, 2 if which == "seed2" else 1), "set": which} for c, rho in tg for a in ARMS]


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None, snap_every=None):
    if r["arm"] == "start":
        return P3.engine_cmd(p3_plan(r["rho"]), r, steps=steps or r["steps"], run_id=run_id_ or r["id"], out=out)
    cmd = E.engine_cmd(r, out=out, run_id_=run_id_, steps=steps, hist_every=hist_every, snap_every=snap_every)
    cmd[cmd.index("--experiment") + 1] = EXP_ID
    return cmd


def is_done(r, root=None):
    if r.get("reused"):                                          # one of exp-015's own F runs
        return E.is_done({**r, "reused": False}, root)
    rdir = pathlib.Path(root or RUNS) / r["id"]
    try:
        sc = json.loads((rdir / SIDECAR).read_text())
    except Exception:
        return False
    if any(sc.get(k) != r[k] for k in ("arm", "chem", "seed", "start_step", "steps", "state", "lock")):
        return False
    if r["arm"] == "start":
        return P3.run_done(rdir, r["steps"])
    return X.run_done(rdir, r["start_step"] + r["steps"]) and M.kept_complete(rdir)


# ---------------------------------------------------------------------------- config checks
LABEL_KEYS = ("spec_version", "export_spec_version", "candidate_laws", "experiment", "run_id", "created", "git_commit")
GEOMETRY_KEYS = ("L", "density", "vents", "reactions")
OFF = (None, False, [], {}, {"on": False})
# Constants of laws written after exp-003 (ADR-0017, -0022, -0023, -0024). An exp-003 config has neither them nor the
# laws' flags; the flags must be off in the new config (config_diff), so the constants are inert.
LATER_CONSTANTS = ("A_s", "sigma_s", "kappa_max", "psi0_min", "psi0_max", "Estar_lo", "Estar_hi", "G_x", "p_x", "G1",
                   "T_L")


def load_cfg(rdir):
    return json.loads((pathlib.Path(rdir) / "config.json").read_text())


def config_diff(cfg, ref, ignore=()):
    """Differences between two run configs. Geometry (L, density, vent x and y, and the reaction grid that follows
    from L) and the state path and labels may differ; everything else is an error. A key the older engine did not
    write is fine if the law it names is off."""
    errs, geo = [], []
    for k in sorted(set(cfg) | set(ref)):
        a, b = cfg.get(k), ref.get(k)
        if a == b or k in LABEL_KEYS + ("state_dir",) + tuple(ignore) or (k not in ref and a in OFF):
            continue
        if k == "physics" and isinstance(b, dict) and "law_excitation" not in ref and {
                q: v for q, v in a.items() if q in b or q not in LATER_CONSTANTS} == b:
            continue
        if k in GEOMETRY_KEYS:
            geo.append(k)
            if k == "vents":
                a, b = ([{q: w for q, w in v.items() if q not in ("x", "y")} for v in s] for s in (a, b))
            elif k == "reactions":
                a, b = ({q: w for q, w in s.items() if q not in ("grid_cells_per_axis", "cell_side")} for s in (a, b))
            if k in ("L", "density") or a == b:
                continue
        errs.append(f"{k} differs: {str(cfg.get(k))[:120]} vs {str(ref.get(k))[:120]}")
    return {"geometry_differs": geo, "errors": errs}


def ref_run_dir(r):
    """The 0.4 run with the same chemistry, arm and seed."""
    return RUNS / (f"exp-003-c{r['chem']}-D" if r["arm"] == "start" else E.arm_run(r["arm"], r["chem"], r["seed"])["id"])


def check_config(r, rdir, ignore=()):
    """Reused 0.4 runs: exp-015's check. New runs: the arm (exp-014's check), the labels, L, density and vents of the
    density, and no other difference from the same run at 0.4."""
    if r.get("reused"):
        return E.check_config(r, rdir)
    cfg = load_cfg(rdir)
    L = box_L(r["rho"])
    errs = [] if r["arm"] == "start" else W.check_config(r, rdir, T_L, lock_arm="F")
    want = SPEC_START if r["arm"] == "start" else SPEC
    if (cfg.get("spec_version"), cfg.get("export_spec_version")) != (want, want):
        errs.append(f"labels {cfg.get('spec_version')} / {cfg.get('export_spec_version')} (want {want})")
    if cfg["L"] != L or float(np.float32(L)) != L or abs(cfg["density"] - r["rho"]) > 1e-6 * r["rho"]:
        errs.append(f"L {cfg['L']} density {cfg['density']} (want {L}, {r['rho']})")
    if cfg["vents"] != P3.vents_for(P3.T_HOT, L):
        errs.append(f"vents {cfg['vents']}")
    if cfg["start_step"] != r["start_step"] or cfg["run_seed"] != r["seed"] or cfg["chemistry"]["seed"] != r["chem"]:
        errs.append("start step, run seed or chemistry seed")
    return errs + config_diff(cfg, load_cfg(ref_run_dir(r)), ignore)["errors"]


# ---------------------------------------------------------------------------- run, status
def smoke_doc(name="smoke.json"):
    try:
        return json.loads((SMOKE_DIR / name).read_text())
    except Exception:
        return None


def seed2_default():
    try:
        return [(int(c), float(r)) for c, r in json.loads((EXP_DIR / "result.json").read_text())["seed2"]["needed"]]
    except Exception:
        return None


def parse_targets(s):
    return [(int(c), float(r)) for c, r in (t.split(":") for t in s.split(","))] if s else None


def cmd_run(which, jobs, targets=None):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    if which != "init" and not (smoke_doc() or {}).get("pass"):
        raise SystemExit("smoke has not passed (runs/exp-018-smoke/smoke.json): run `smoke` first")
    runs = plan(which, targets or (seed2_default() if which == "seed2" else None))
    log = Z.Logger(RUNS / f"{EXP_ID}-{which}.stdout")
    if which != "init":
        gel = sorted({(r["chem"], r["rho"]) for r in runs if is_done(start_run(r["chem"], r["rho"]))
                      and state_facts(start_dir(r["chem"], r["rho"]))["gel"]})
        runs = [r for r in runs if (r["chem"], r["rho"]) not in gel]
        if gel:
            log(f"[{X.now_iso()}] gel at the start state, not run (stopping rule): {gel}")
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"state missing: {r['state']} (run `{'init' if which == 'init' else 'build'}` first)")
    log(f"[{X.now_iso()}] {EXP_ID} run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs, git "
        f"{X.git_commit()}")
    import exp018 as T
    return E.run_jobs(runs, jobs, log, which, T)


def cmd_status():
    rs = plan("init") + plan("main") + [r for r in plan("seed2", [(c, d) for d in RHO_NEW for c in CHEMS])
                                        if (RUNS / r["id"]).exists()]
    for r in rs:
        p = RUNS / r["id"] / "progress.json"
        s = "missing"
        if p.exists():
            try:
                pr = json.loads(p.read_text())
                s = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
            except Exception:
                s = "progress.json unreadable"
        print(f"{r['set']:6s} {r['id']:28s} {'DONE' if is_done(r) else '    '} {s}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ smoke (GPU)
def cmd_smoke(rhos=RHO_NEW, chem=SMOKE_CHEM):
    """25 τ of F9 twice per density, at the main cadence: ledger, determinism, config, speed. At 0.4 (a test of this
    code path) the runs must also reproduce the first 25 τ of exp-015's own F9 run."""
    test = tuple(rhos) != RHO_NEW
    name = "smoke.json" if not test else "smoke-" + "-".join(dtag(r) for r in rhos) + ".json"
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    recs = {}
    for rho in rhos:
        if test and not (export_dir("F9", chem, rho) / "meta.json").exists():
            cmd_build(rhos=(rho,), chems=(chem,))
        r = {**arm_run("F9", chem, rho), "state": str(export_dir("F9", chem, rho)), "reused": False}
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"export missing: {r['state']} (run `build` first)")
        recs[rho] = r
    batch = [(recs[rho], f"{dtag(rho)}-F9{s}") for rho in rhos for s in ("", "-dup")]
    wall = E.run_batch(batch, SMOKE_DIR, SMOKE_TAU * 1000, hist_every=M.HIST_EVERY, snap_every=E.tstep(M.SNAP_TAU),
                       cmd=engine_cmd)
    rep = {"chem": chem, "tau": SMOKE_TAU, "git_commit": X.git_commit(), "created": X.now_iso(), "wall_s": round(wall, 1),
           "jobs": len(batch), "densities": {}, "start_states": start_report(rhos=(RHO_REF,) + tuple(
               r for r in rhos if r != RHO_REF))}
    for rho in rhos:
        d, dup = SMOKE_DIR / f"{dtag(rho)}-F9", SMOKE_DIR / f"{dtag(rho)}-F9-dup"
        led = E.ledger15(d, recs[rho]["state"])
        h1, h2 = Z.final_hashes(d), Z.final_hashes(dup)
        errs = check_config(recs[rho], d, ignore=("steps",))
        sps = [Z.engine_sps(x) for x in (d, dup)]
        q = {"ledger_ok": led["ok"], "ledger": led, "determinism_ok": h1 == h2, "config_errors": errs,
             "geometry_differs": config_diff(load_cfg(d), load_cfg(ref_run_dir(recs[rho])), ("steps",))[
                 "geometry_differs"],
             "steps_per_sec": sps, "hours_per_3000tau_run": round(E.tstep(E.RUN_TAU) / float(np.mean(sps)) / 3600, 2),
             "end_state": state_facts(d / "final_state")}
        q["pass"] = bool(led["ok"] and h1 == h2 and not errs)
        if rho == RHO_REF:
            st = [START_STEP + 1000 * k for k in range(SMOKE_TAU + 1)]
            rf = ref_run_dir(recs[rho])
            q["reproduces_exp015"] = {f: W.compare_csv(d / f, rf / f, st)["identical"] for f in ("ledger.csv",
                                                                                                "metrics.csv")}
            q["pass"] = bool(q["pass"] and all(q["reproduces_exp015"].values()))
        rep["densities"][f"{rho:g}"] = q
    rep["pass"] = all(v["pass"] for v in rep["densities"].values())
    (SMOKE_DIR / name).write_text(json.dumps(M.strip(rep), indent=1, default=float))
    print(json.dumps(M.strip({"pass": rep["pass"], "start_states": rep["start_states"], "densities": {
        k: {q: v[q] for q in v if q != "ledger"} for k, v in rep["densities"].items()}}), indent=1, default=float))
    return rep["pass"]


# ============================================================================ measurements
def summarise_run(job):
    """exp015.summarise_run (snapshots, histogram, ledger) + this tool's config check and final-state facts."""
    r = job["run"]
    S = E.summarise_run({**job, "rec": None})
    S["config_errors"] = check_config(r, job["rdir"])
    S["final_facts"] = state_facts(pathlib.Path(job["rdir"]) / "final_state")
    return S


def stock_blocks(S, tp):
    """D2: far stored-pair bonds per 10⁴ far atoms, block means."""
    return 1e4 * M.block_mean(S["t"], M.ratio(np.asarray(S["pair_far"], float)[:, 0],
                                              np.asarray(S["nt_far"], float).sum(1)), tp)


def stock(runs, tp):
    b = {a: stock_blocks(runs[a], tp) for a in ARMS}
    r = M.ar1_sample(b["F9"] - b["F0"])
    return {"S": r["mean"], "se": r["se"], "z": r["z"], "n_eff": r["n_eff"], "rho_hat": r["rho_hat"],
            "means": {a: float(b[a].mean()) for a in ARMS}, "blocks_F9_minus_F0": (b["F9"] - b["F0"]).tolist()}


def org_contrasts(runs, tp):
    """[F9 − F0] / |mean F0| for O1, O3 (both versions) and O2, by exp-014's contrast (AR(1) z)."""
    at = {a: M.block_sum(runs[a]["t"], runs[a]["nt_far"], tp) for a in ARMS}
    f0 = at["F0"].sum(0) / at["F0"].sum()
    out = {}
    for m, vers in ORG_VERSIONS.items():
        out[m] = {}
        for v, k in vers.items():
            s = {a: (M.block_mean(runs[a]["t"], runs[a][k], tp) if m == "O2" else
                     M.std_blocks(at[a], M.block_sum(runs[a]["t"], runs[a][k], tp), f0)[0]) for a in ARMS}
            q = W.org_contrast(s["F9"], s["F0"], s["F0"], ORG_Z)
            out[m][v] = {"rel": q["delta"], "z": q["z"], "n_eff": q["n_eff"],
                         "min_detectable_rel": ORG_Z * q["se"] / abs(q["base"]) if q["base"] else None,
                         "means": {a: float(np.mean(s[a])) for a in ARMS}}
    return out


def patches(rdir, ci):
    """exp-017's C on one F9 run, with the project's far boundary (r ≥ 14.3σ, A2.2). Too few stored bonds to form any random pair: no C, no effect."""
    a, b = ci["pairs"][0]
    try:
        with np.errstate(invalid="ignore", divide="ignore"):
            q = O17.clumping(pathlib.Path(rdir), a, b, ci["scarce"][0], far=X.R_E + E.M.ELL_S)
        return q if math.isfinite(q["C"]) else {"C": None, "ci95": [None, None], "note": "no random pair within 5σ"}
    except (IndexError, ValueError) as e:
        return {"C": None, "ci95": [None, None], "note": f"not computable: {e}"}


def budget(S, ci, tp):
    """Births and losses of the stored pair by channel (late window, far), S(100), valence, free excited partners."""
    b, sc, p = M.bmask(S, tp), ci["scarce"][0], PARTNER.get(ci["seed"], ci["pairs"][0][0])
    nfar = float(np.asarray(S["nt_far"], float)[b].sum(1).mean())
    per = 1e4 / nfar / (tp.late[1] - tp.late[0])
    out = {"S100": E.s100(S["series"], tp).get("S"), "far_atoms_mean": nfar,
           "far_scarce_atoms_mean": M.mean_count(S, "nt_far", sc, tp),
           "far_stored_bonds_mean": float(np.asarray(S["pair_far"], float)[b, 0].mean())}
    sat = float(S["sat_far"][b, p].sum() / max(S["nt_far"][b, p].sum(), 1))
    out.update(partner_type=p, partner_saturation_far_late=sat, partner_free_fraction_far_late=1 - sat)
    if S.get("hist"):
        u = {k: float(np.sum(v)) for k, v in S["hist"]["units"][0].items()}
        ch = {"births": {"coupled": u["cf"], "plain": u["pf"], "swap": u["sg"]},
              "losses": {"coupled": u["cb"], "plain": u["pb"], "swap": u["sl"]}}
        out["channels_events_late"] = ch
        out["channels_per_1e4_far_atoms_per_tau"] = {k: {q: n * per for q, n in v.items()} for k, v in ch.items()}
    if S.get("final_facts"):
        out["free_excited_far_final"] = S["final_facts"].get("free_excited_far")
    return out


# ============================================================================ rules and rows
def stock_test(s, ref):
    """Row 3, one chemistry at one density against the same chemistry at 0.4 (same seed)."""
    diff, se = s["S"] - ref["S"], math.hypot(s["se"], ref["se"])
    ratio = s["S"] / ref["S"] if ref["S"] > 0 else None
    z = diff / se if se > 0 else 0.0
    den = sum(x["se"] ** 4 / (x["n_eff"] - 1) for x in (s, ref))
    zw = float(C12.z_equiv(z, se ** 4 / den)) if den > 0 else 0.0                                   # decides (A2.1)
    return {"S": s["S"], "S_ref": ref["S"], "ratio": ratio, "more": diff, "se": se, "z": z, "z_welch": zw,
            "repeat_ok": bool(ratio is not None and ratio >= STOCK_RATIO),                          # seed 2
            "fires": bool(ratio is not None and ratio >= STOCK_RATIO and zw >= STOCK_Z and diff >= STOCK_MORE)}


def org_test(q, ref):
    """Row 2, one metric at one density: q and ref (0.4) = {version: {rel, z}}. Every version must pass every
    condition, with one sign (A1.1, A1.2). repeat_ok drops the z (seed 2)."""
    rel, vs = {v: q[v]["rel"] for v in q}, {v: q[v]["rel"] - ref[v]["rel"] for v in q}
    size = {v: bool(abs(rel[v]) >= ORG_DELTA and abs(vs[v]) >= ORG_VS_REF) for v in q}
    zok = {v: bool(abs(q[v]["z"]) >= ORG_Z) for v in q}
    signs = {int(np.sign(rel[v])) if math.isfinite(rel[v]) else 0 for v in q}
    one = len(signs) == 1 and 0 not in signs
    return {"rel": rel, "z": {v: q[v]["z"] for v in q}, "minus_ref": vs, "size_ok": size, "z_ok": zok,
            "sign": signs.pop() if one else 0, "repeat_ok": bool(one and all(size.values())),
            "fires": bool(one and all(size.values()) and all(zok.values()))}


def patch_test(q):
    c, lo = q.get("C"), (q.get("ci95") or [None])[0]
    return {"C": c, "ci95": q.get("ci95"), "sign": 1, "repeat_ok": bool(c is not None and c >= C_MIN),
            "fires": bool(c is not None and c >= C_MIN and lo is not None and lo > C_CI_LOW)}


def tests_for(per, ref):
    """All tests of one chemistry and density: {"stock": …, "O1": …, "O2": …, "O3": …, "C": …}."""
    out = {"stock": stock_test(per["stock"], ref["stock"]), "C": patch_test(per["C"])}
    out.update({m: org_test(per["organisation"][m], ref["organisation"][m]) for m in ORG_VERSIONS})
    return out


ORG_NAMES = ("O1", "O2", "O3", "C")


def decide(check_ok, seed1, seed2, gels=()):
    """README rows with amendment A1. seed1, seed2: {(chem, rho): tests_for(...)}; gels are never scored (D8)."""
    if not check_ok:
        return {"row": 1, "action": ACTIONS[1], "seed2_needed": []}
    s1 = {k: t for k, t in seed1.items() if k not in set(gels)}
    org = [(k, m) for k, t in sorted(s1.items()) for m in ORG_NAMES if t[m]["fires"]]
    st = {rho: [k for k, t in sorted(s1.items()) if k[1] == rho and t["stock"]["fires"]] for rho in RHO_NEW}
    st = {rho: v for rho, v in st.items() if len(v) >= STOCK_MIN_CHEMS}
    need = sorted({k for k, _ in org} | {k for v in st.values() for k in v})
    missing = [k for k in need if k not in seed2]
    org_c = [(k, m) for k, m in org if k in seed2 and seed2[k][m]["repeat_ok"] and seed2[k][m]["sign"] == s1[k][m]["sign"]]
    st_c = {rho: [k for k in v if k in seed2 and seed2[k]["stock"]["repeat_ok"]] for rho, v in st.items()}
    rows3 = [rho for rho, v in st_c.items() if len(v) >= STOCK_MIN_CHEMS]
    d = {"organisation_seed1": org, "stock_seed1": st, "organisation_confirmed": org_c, "stock_confirmed": st_c,
         "seed2_needed": need, "gels_not_scored": sorted(gels)}
    if org_c:
        d.update(row=2, densities=sorted({k[1] for k, _ in org_c}))
    elif missing:
        d.update(row=None, why=f"seed 2 missing for {missing}", provisional_if_all_repeat=2 if org else 3)
        return d
    elif rows3:
        d.update(row=3, densities=rows3)
    else:
        d.update(row=4)
    d["action"] = ACTIONS[d["row"]]
    return d


# ============================================================================ analyze
def load(keys, seed, root, jobs_n):
    """{(chem, rho): {arm: summary}} for every key whose two arms are done; the ids of the missing runs."""
    import exp018 as T
    jobs, missing = [], []
    for c, rho in keys:
        rs = [arm_run(a, c, rho, seed) for a in ARMS]
        miss = [r["id"] for r in rs if not is_done(r, root)]
        missing += miss
        if not miss:
            ci = E.ci15(c)
            jobs += [{"rdir": str(pathlib.Path(root) / r["id"]), "state": r["state"], "ci": ci, "tp": E.TP_MAIN,
                      "start_step": START_STEP, "census": False, "run": r} for r in rs]
    pool = None
    if jobs_n > 1 and len(jobs) > 1:
        try:
            pool = cf.ProcessPoolExecutor(max_workers=min(jobs_n, len(jobs)))
        except (OSError, PermissionError) as e:
            print(f"process pool unavailable ({e}); summarising serially", flush=True)
    if pool is not None:
        with pool as ex:
            res = list(ex.map(T.summarise_run, jobs))
    else:
        res = [T.summarise_run(j) for j in jobs]
    out = {}
    for j, s in zip(jobs, res):
        out.setdefault((j["run"]["chem"], j["run"]["rho"]), {})[j["run"]["arm"]] = s
    return out, missing


def analyse(chem, rho, seed, runs, root, tp=E.TP_MAIN):
    ci = E.ci15(chem)
    out = {"chem": chem, "density": rho, "seed": seed, "pair": list(ci["pairs"][0]), "stock": stock(runs, tp),
           "organisation": org_contrasts(runs, tp),
           "C": patches(pathlib.Path(root) / arm_run("F9", chem, rho, seed)["id"], ci),
           "budget": {a: budget(runs[a], ci, tp) for a in ARMS},
           "final_state": {a: runs[a]["final_facts"] for a in ARMS},
           "dilute_check_F0_descriptive": W.dilute_check(runs["F0"]["final_exc"], ci["Estar"], T_L),
           "steps_per_sec": {a: runs[a]["steps_per_sec"] for a in ARMS},
           "ledger": {a: runs[a]["ledger"] for a in ARMS}, "ledger_ok": all(runs[a]["ledger"]["ok"] for a in ARMS),
           "config_errors": {a: runs[a]["config_errors"] for a in ARMS if runs[a]["config_errors"]},
           "snapshot_errors": {a: runs[a]["snapshot_errors"] for a in ARMS if runs[a]["snapshot_errors"]}}
    out["check_ok"] = bool(out["ledger_ok"] and not out["config_errors"] and not out["snapshot_errors"])
    return out


def cmd_analyze(out_dir=None, jobs=4, root=None):
    t0 = time.time()
    root, out_dir = pathlib.Path(root or RUNS), pathlib.Path(out_dir or EXP_DIR)
    starts = start_report()
    gels = [(c, rho) for rho in RHO_NEW for c in CHEMS if starts.get(key(c, rho), {}).get("gel")]
    keys = [(c, rho) for rho in RHO_NEW for c in CHEMS]
    ref_keys = [(c, RHO_REF) for c in CHEMS]
    runs1, miss1 = load(ref_keys + keys, 1, root, jobs)
    per1 = {k: analyse(*k, 1, r, root) for k, r in runs1.items()}
    miss1 = [i for i in miss1 if not any(i in {arm_run(a, *g)["id"] for a in ARMS} for g in gels)]
    t1 = {k: tests_for(per1[k], per1[(k[0], RHO_REF)]) for k in keys if k in per1 and (k[0], RHO_REF) in per1}
    need = decide(True, t1, {}, gels)["seed2_needed"]
    have2 = [k for k in need if all(is_done(arm_run(a, *k, 2), root) for a in ARMS)]
    runs2, _ = load([(c, RHO_REF) for c in sorted({k[0] for k in have2})] + have2, 2, root, jobs)
    per2 = {k: analyse(*k, 2, r, root) for k, r in runs2.items()}
    t2 = {k: tests_for(per2[k], per2[(k[0], RHO_REF)]) for k in have2}
    sm = smoke_doc() or {}
    checks = {"smoke_pass": bool(sm.get("pass")),
              "start_states": {k: not v["protocol_errors"] and v["ledger"]["ok"] for k, v in starts.items()},
              "runs_seed1": {key(*k): v["check_ok"] for k, v in per1.items()},
              "runs_seed2": {key(*k): v["check_ok"] for k, v in per2.items()}}
    ok = bool(checks["smoke_pass"] and all(v for g in ("start_states", "runs_seed1", "runs_seed2")
                                           for v in checks[g].values()))
    if miss1:
        dec = {"row": None, "why": f"incomplete: missing {miss1}", "row1_would_fail": not ok, "seed2_needed": []}
    else:
        dec = decide(ok, t1, t2, gels)
    s = lambda d: {key(*k): v for k, v in d.items()}
    doc = {"id": EXP_ID, "created": X.now_iso(), "analysis_git_commit": X.git_commit(), "definitions": DEFINITIONS,
           "constants": {k: globals()[k] for k in ("STOCK_RATIO", "STOCK_Z", "STOCK_MORE", "STOCK_MIN_CHEMS", "ORG_DELTA",
                                                   "ORG_Z", "ORG_VS_REF", "C_MIN", "C_CI_LOW", "GEL_FRACTION")}
           | {"time_plan": dataclasses.asdict(E.TP_MAIN)},
           "decision": dec, "checks": {**checks, "ok": ok}, "seed2": {"needed": dec["seed2_needed"], "done": have2},
           "start_states": starts, "tests_seed1": s(t1), "tests_seed2": s(t2),
           "reference_contrast_0.4": {str(c): per1[(c, RHO_REF)]["organisation"] for c in CHEMS if (c, RHO_REF) in per1},
           "per_run_seed1": s(per1), "per_run_seed2": s(per2), "missing": miss1, "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    print(f"{'':12s} {'S':>7s} {'se':>5s} {'ratio':>6s} {'z':>6s} {'free':>5s}  O1 without/with, O2, O3 without/with "
          "[F9 − F0]/F0 (z)   C")
    for sd, per, t in ((1, per1, t1), (2, per2, t2)):
        for k, v in per.items():
            o, q = v["organisation"], t.get(k, {}).get("stock", {})
            f = lambda m: "/".join(f"{100 * x['rel']:+.1f}%({x['z']:.1f})" for x in o[m].values())
            print(f"{key(*k)} s{sd}  {v['stock']['S']:7.1f} {v['stock']['se']:5.1f} "
                  f"{(q.get('ratio') or float('nan')):6.2f} {q.get('z', float('nan')):6.1f} "
                  f"{v['budget']['F9']['partner_free_fraction_far_late']:5.2f}  {f('O1')} {f('O2')} {f('O3')}  "
                  f"{v['C']['C']} {v['C']['ci95']}  {'' if v['check_ok'] else 'CHECK FAILS'}")
    print(json.dumps(M.strip({"decision": dec, "checks_ok": ok}), indent=1, default=float))
    return doc


# ============================================================================ selftest (CPU)
def synth_pair(rng, stock_f9, stock_f0, take_valence=False):
    """Two synthetic F arms (exp-015's generator). take_valence: the extra stored bonds of F9 replace other bonds one
    for one, so the totals with the storage pairs do not move and those without them fall."""
    tp = E.TP_MAIN
    ci = {"K": 3, "pairs": [(0, 1), (1, 2)], "scarce": [0, 1], "fractions": [0.2, 0.3, 0.5], "valence": [1, 2, 2],
          "Estar": [3.0, 5.0, 7.0], "seed": 0}
    r = E.synth_runs(rng, tp, ci, {"F9": stock_f9, "F0": stock_f0, "A9": 0.02, "A0": 0.02}, noise=1e-4)
    runs = {a: r[a] for a in ARMS}
    for a in ARMS:
        n, K = np.asarray(runs[a]["nt_far"], float).shape
        nt = np.asarray(runs[a]["nt_far"], float)
        w = 1 + 1e-4 * rng.standard_normal((n, 1))
        runs[a]["ends_in"], runs[a]["eb_in"] = 1.2 * nt * w, -3.0 * nt * w
        lost = np.zeros((n, K))
        if take_valence:
            lost[:, 0] = lost[:, 1] = np.asarray(runs[a]["pair_far"], float)[:, 0]
        runs[a]["ends_ex"], runs[a]["eb_ex"] = runs[a]["ends_in"] - lost, runs[a]["eb_in"] + 2.5 * lost
        runs[a]["o2_bw"] = 5.0 + 0.01 * rng.standard_normal(n)
    return runs, ci


def cmd_selftest():
    t0, res = time.time(), []

    def check(name, cond, info=""):
        res.append(bool(cond))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)

    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    tp = E.TP_MAIN
    # --- geometry and the exp-003 protocol
    Ls = {rho: box_L(rho) for rho in (0.2, 0.4, 0.8)}
    check("L: 223.6, 158.1, 111.8 at N = 10⁴, each exactly an f32; exp-003's DENSITY is restored",
          [round(v, 1) for v in Ls.values()] == [223.6, 158.1, 111.8] and P3.DENSITY == 0.4
          and all(float(np.float32(v)) == v for v in Ls.values()), str(Ls))
    check("vents: 4, R = 8, T_v = 3, at L/4 and 3L/4 of each L",
          all(sorted({v["x"] / L for v in P3.vents_for(3.0, L)}) == [0.25, 0.75]
              and {(v["R"], v["T"]) for v in P3.vents_for(3.0, L)} == {(8.0, 3.0)} for L in Ls.values()))
    rng = np.random.Generator(np.random.PCG64(18))
    for rho, L in Ls.items():
        vc = [[v["x"], v["y"]] for v in P3.vents_for(3.0, L)]
        mc = float(Z.is_far(Z.vent_d(rng.random((400_000, 2)) * L, L, vc)).mean())
        check(f"far-zone area share at {rho:g}: formula = Monte Carlo", abs(mc - far_share(L)) < 0.003,
              f"{far_share(L):.3f} (r ≥ 14.3), {far_share(L, O17.FAR):.3f} (r ≥ 12.7)")
    geo = E.Y.geometry()
    far = E.M.E.zone_bins(geo)["far"]
    check("histogram far bins do not depend on L and include the open last bin (farthest point: 79σ at 0.2, last bin "
          "from 56σ)", far[-1] == X.HIST_BINS - 1 and geo["edges"][far[0]] >= R_FAR - X.HIST_W
          and max(Ls.values()) / (2 * math.sqrt(2)) > geo["edges"][-1])
    tmp = pathlib.Path(tempfile.mkdtemp())
    try:
        with contextlib.redirect_stdout(open(os.devnull, "w")):
            new = make_initial(RHO_REF, tmp, (1007,)) / "c1007-D"
            hi = make_initial(0.8, tmp, (1007,)) / "c1007-D"
        q = compare_states(new, P3.WORK / "exp003-init" / "c1007-D")
        check("init at 0.4 reproduces exp-003's initial state of 1007 byte for byte (pos, types, bonds)",
              q["data_identical"] and set(q["files"]) == {"pos.f64", "types.i32", "bonds.i32"},
              f"meta: differing {q['meta_keys_differing']}, added {q['meta_keys_added']}")
        a, b = (json.loads((x / "meta.json").read_text()) for x in (new, hi))
        check("init at 0.8 differs from 0.4 only in L, density, vents and what follows from the positions",
              {k for k in a if a[k] != b[k]} <= {"l", "density", "vents_cfg", "vents", "observables"}
              and b["l"] == Ls[0.8], str(sorted(k for k in a if a[k] != b[k])))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    f4 = {c: state_facts(start_dir(c, RHO_REF)) for c in CHEMS}
    check("0.4 start states: partner saturation = exp-015's table (0.79, 0.48, 0.80), no gel",
          all(round(f4[c]["partner_saturation"], 2) == E.README_TABLE[c][3] and not f4[c]["gel"] for c in CHEMS),
          str({c: (f4[c]["largest_molecule"], f4[c]["max_atoms_within_1sigma"]) for c in CHEMS}))
    lt = json.loads((RUNS / "exp-003-c1007-D" / "progress.json").read_text())["latest"]
    check("largest molecule and atoms within 1σ = the engine's own values for the same state",
          (f4[1007]["largest_molecule"], f4[1007]["max_atoms_within_1sigma"], f4[1007]["n_bonds"])
          == (lt["largest_molecule"], lt["max_local_density"], lt["n_bonds"]))
    # --- plans and commands
    pi, pm, p2 = plan("init"), plan("main"), plan("seed2", [(1016, 0.8), (1043, 0.8)])
    check("plans: init 6 x 700 τ, main 12 x 3000 τ, seed 2 = 2 runs per target; ids unique, all exp-018",
          (len(pi), len(pm), len(p2)) == (6, 12, 4) and len({r["id"] for r in pi + pm + p2}) == 22
          and all(r["id"].startswith("exp-018-") for r in pi + pm + p2)
          and {r["steps"] for r in pi} == {700_000} and {r["steps"] for r in pm} == {3_000_000})
    check("seed 2 refuses an empty list, another chemistry and the reused density",
          E._raises(lambda: plan("seed2")) and E._raises(lambda: plan("seed2", [(1029, 0.8)]))
          and E._raises(lambda: plan("seed2", [(1007, 0.4)])))
    r4 = arm_run("F0", 1016, 0.4, 2)
    check("0.4 = exp-015's own runs, seeds 1 and 2, all done", r4["id"] == "exp-015-c1016-F0s2"
          and all(is_done(arm_run(a, c, 0.4, s)) for a in ARMS for c in CHEMS for s in (1, 2)))
    strip = lambda cmd, drop: [x for i, x in enumerate(cmd) if x not in drop and cmd[i - 1] not in drop]
    dr = ("--state", "--run-id", "--experiment")
    p3 = P3.engine_cmd(P3.Plan(), {"state": "s", "id": "i", "cond": "D"})
    check("engine command of a start run = exp-003's D command (paths and names aside)",
          strip(engine_cmd(pi[0]), dr) == strip(p3, dr) and "--molecules-log" in p3)
    check("engine command of a main / seed-2 run = exp-015's (paths and names aside)",
          strip(engine_cmd(pm[0]), dr) == strip(E.engine_cmd(E.arm_run("F9", 1007)), dr)
          and strip(engine_cmd(p2[0]), dr) == strip(E.engine_cmd(E.arm_run("F9", 1007, 2)), dr)
          and engine_cmd(p2[0])[-2:] == ["--run-seed", "2"]
          and engine_cmd(pm[0])[engine_cmd(pm[0]).index("--experiment") + 1] == EXP_ID)
    # --- config checks
    ref = load_cfg(RUNS / "exp-015-c1007-F9")
    good = json.loads(json.dumps(ref))
    L = Ls[0.8]
    good.update(L=L, density=1e4 / L ** 2, vents=P3.vents_for(3.0, L), spec_version=SPEC, export_spec_version=SPEC,
                experiment=EXP_ID, run_id="x", candidate_laws=["y"], state_dir="z")
    good["reactions"].update(grid_cells_per_axis=36, cell_side=L / 36)
    dg = config_diff(good, ref)
    check("config: L, density, vent positions, the grid that follows, state path and labels may differ from exp-015",
          not dg["errors"] and dg["geometry_differs"] == ["L", "density", "reactions", "vents"])
    bad = []
    for f in (lambda c: c["physics"].update(kappa0=4.0), lambda c: c["vents"][0].update(R=9.0),
              lambda c: c["vents"][1].update(T=2.0), lambda c: c["reactions"].update(p_att=0.2),
              lambda c: c.update(steps=5), lambda c: c["light"].update(T_L=2.0), lambda c: c.update(new_law=True),
              lambda c: c["rxn_hist"].update(hist_every=1)):
        c = json.loads(json.dumps(good))
        f(c)
        bad.append(len(config_diff(c, ref)["errors"]) == 1)
    check("config: a constant, vent radius or temperature, attempt rate, length, T_L, new law or cadence is caught",
          all(bad), str(bad))
    tmp = pathlib.Path(tempfile.mkdtemp())
    try:
        def cfg_errs(mut=None):
            c = json.loads(json.dumps(good))
            (mut or (lambda c: None))(c)
            (tmp / "config.json").write_text(json.dumps(c))
            return check_config({**arm_run("F9", 1007, 0.8), "state": str(E.export_dir("F9", 1007))}, tmp)
        check("check_config: a v0.6 run at 0.8 passes; the old label, L of 0.4 or an off-centre vent fail",
              not cfg_errs() and cfg_errs(lambda c: c.update(spec_version="v0.5-draft"))
              and cfg_errs(lambda c: c.update(L=ref["L"])) and cfg_errs(lambda c: c["vents"][0].update(x=1.0)),
              str(cfg_errs()))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    check("check_config: the reused exp-015 runs pass with their own labels (v0.5-draft, v0.6-draft-FL)",
          all(not check_config(arm_run(a, c, 0.4, s), RUNS / arm_run(a, c, 0.4, s)["id"])
              for a in ARMS for c in CHEMS for s in (1, 2)) and ref["spec_version"] == "v0.5-draft")
    old = load_cfg(RUNS / "exp-003-c1007-D")
    st = json.loads(json.dumps(old))
    st.update(L=L, density=1e4 / L ** 2, vents=good["vents"], experiment=EXP_ID, law_excitation=False, law_light=False,
              law_kinetic_lock=False, excitation={"on": False}, rxn_hist={"on": False}, candidate_laws=[])
    st["physics"].update({k: 1.0 for k in LATER_CONSTANTS})
    st["reactions"].update(grid_cells_per_axis=36, cell_side=L / 36)
    muts = []
    for f in (lambda c: c.update(law_excitation=True), lambda c: c["physics"].update(kappa0=4.0),
              lambda c: c["physics"].update(unknown=1.0), lambda c: c["physics"].pop("mu"),
              lambda c: c.update(steps=5)):
        c = json.loads(json.dumps(st))
        f(c)
        muts.append(len(config_diff(c, old)["errors"]) == 1)
    tmp = pathlib.Path(tempfile.mkdtemp())
    try:
        (tmp / "config.json").write_text(json.dumps(st))
        errs = check_config(start_run(1007, 0.8), tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    check("config of a start run against exp-003's: constants of later laws are fine while those laws are off; a law "
          "switched on, a changed, unknown or missing constant, or another length is caught",
          not errs and all(muts), f"{errs} {muts}")
    # --- stock
    mk = lambda S, se=1.0: {"S": S, "se": se, "n_eff": 15.0}
    check("stock rule: ratio 2 with z and 10 more bonds fires; ratio 1.99, z 3.4 or 9.9 more bonds do not",
          stock_test(mk(40), mk(20))["fires"] and not stock_test(mk(39.8), mk(20))["fires"]
          and not stock_test(mk(40, 5.8), mk(20, 1))["fires"] and not stock_test(mk(19.8), mk(9.9))["fires"])
    check("stock rule: SEs add in quadrature; S(0.4) ≤ 0 gives no ratio; seed 2 needs only the ratio",
          abs(stock_test(mk(40, 3), mk(20, 4))["z"] - 4.0) < 1e-12 and stock_test(mk(40), mk(-1))["ratio"] is None
          and not stock_test(mk(40), mk(-1))["repeat_ok"] and stock_test(mk(8, 9), mk(4, 9))["repeat_ok"])
    q = stock_test({"S": 90.0, "se": 4.0, "n_eff": 5.0}, {"S": 45.0, "se": 4.0, "n_eff": 5.0})
    q2 = stock_test({"S": 90.0, "se": 8.0, "n_eff": 5.0}, {"S": 45.0, "se": 8.0, "n_eff": 5.0})
    check("stock rule: z_welch uses 8 degrees of freedom for two SEs of n_eff 5, is below z, and decides (A2.1)",
          abs(q["z_welch"] - C12.z_equiv(q["z"], 8.0)) < 1e-9 and q["z_welch"] < q["z"] and q["fires"]
          and q2["z"] >= STOCK_Z > q2["z_welch"] and not q2["fires"],
          f"z {q['z']:.2f}, z_welch {q['z_welch']:.2f}")
    runs, ci = synth_pair(rng, 0.10, 0.02)
    nf = float(np.asarray(runs["F9"]["nt_far"], float).sum(1).mean())
    s = stock(runs, tp)
    check("stock: 0.08 per scarce atom x 1000 scarce atoms = 80 bonds, per 10⁴ far atoms", abs(s["S"] / (8e5 / nf) - 1)
          < 0.05, f"{s['S']:.1f} vs {8e5 / nf:.1f}")
    # --- organisation: arithmetic against exp-017, the 0.4 comparison, the valence guard
    o = org_contrasts(runs, tp)
    four = {**runs, "A9": runs["F0"], "A0": runs["F0"]}
    m17 = O17.metrics(four, tp)
    check("organisation arithmetic = exp-017's with its A arms set to F0",
          all(abs(o[m][v]["rel"] - m17[m]["rel"]) < 1e-12 and abs(o[m][v]["z"] - m17[m]["z"]) < 1e-9
              for m, v in (("O1", "without"), ("O2", "all"), ("O3", "without"))))
    V = lambda rel, z, rel2=None, z2=None: {"without": {"rel": rel, "z": z},
                                            "with": {"rel": rel if rel2 is None else rel2, "z": z if z2 is None else z2}}
    zero = V(0.0, 0.0)
    check("row 2 rule: 2 % at z 3.8 fires; 1.9 % or z 3.7 does not", org_test(V(0.02, 3.8), zero)["fires"]
          and not org_test(V(0.019, 9), zero)["fires"] and not org_test(V(0.05, 3.7), zero)["fires"])
    check("A1.1: an effect also seen at 0.4 does not fire unless it differs by ≥ 0.02 (either way)",
          not org_test(V(0.05, 9), V(0.04, 9))["fires"] and org_test(V(0.07, 9), V(0.04, 9))["fires"]
          and org_test(V(0.03, 9), V(0.06, 9))["fires"] and org_test(V(0.03, 9), V(-0.03, 9))["fires"])
    check("A1.2: O1 needs both versions and one sign", not org_test(V(-0.05, -9, 0.0, 0.0), zero)["fires"]
          and not org_test(V(-0.05, -9, 0.05, 9), zero)["fires"] and not org_test(V(-0.05, -9, -0.05, -3), zero)["fires"]
          and org_test(V(-0.05, -9, -0.03, -5), zero)["fires"])
    check("O2 has one version", org_test({"all": {"rel": -0.05, "z": -9.0}}, {"all": {"rel": 0.0, "z": 0.0}})["fires"])
    big, _ = synth_pair(rng, 0.50, 0.02, take_valence=True)
    ob, base = org_contrasts(big, tp), org_contrasts(synth_pair(rng, 0.02, 0.02)[0], tp)
    tb = {m: org_test(ob[m], base[m]) for m in ORG_VERSIONS}
    check("A1.2: a large stock that only takes valence lowers O1 and O3 without the storage pairs (alone they would "
          "fire) and must not fire row 2",
          all(org_test({"x": ob[m]["without"]}, {"x": base[m]["without"]})["fires"] and not tb[m]["fires"]
              for m in ("O1", "O3")) and ob["O1"]["without"]["rel"] < -ORG_DELTA and not tb["O2"]["fires"],
          str({m: {v: round(x["rel"], 4) for v, x in ob[m].items()} for m in ("O1", "O3")}))
    real = {a: {**runs[a]} for a in ARMS}
    for k in ("ends_in", "ends_ex", "eb_in", "eb_ex"):
        real["F9"][k] = 1.05 * np.asarray(runs["F9"][k], float)
    to = {m: org_test(org_contrasts(real, tp)[m], base[m]) for m in ("O1", "O3")}
    check("a 5 % rise in all bonds fires O1 and O3 in both versions", to["O1"]["fires"] and to["O3"]["fires"],
          str(to["O1"]["rel"]))
    check("patch rule: C ≥ 1.5 and CI low > 1; seed 2 needs only C; no C never fires",
          patch_test({"C": 1.5, "ci95": [1.01, 2]})["fires"] and not patch_test({"C": 1.6, "ci95": [1.0, 2]})["fires"]
          and not patch_test({"C": 1.4, "ci95": [1.2, 2]})["fires"] and patch_test({"C": 1.6, "ci95": [0.5, 2]})["repeat_ok"]
          and not patch_test({"C": None, "ci95": [None, None]})["fires"])
    # --- rows
    none_ = {"stock": {"fires": False, "repeat_ok": False}, **{m: {"fires": False, "repeat_ok": False, "sign": 0}
                                                               for m in ORG_NAMES}}

    def T(**kw):
        d = json.loads(json.dumps(none_))
        for k, v in kw.items():
            d[k].update(v)
        return d
    grid = lambda **o: {(c, rho): o.get(f"c{c}_{dtag(rho)}", none_) for c in CHEMS for rho in RHO_NEW}
    up, dn, S1 = {"fires": True, "sign": 1}, {"repeat_ok": True, "sign": -1}, T(stock={"fires": True})
    yes, S2 = {"repeat_ok": True, "sign": 1}, T(stock={"repeat_ok": True})
    check("rows: a failed check → 1; nothing → 4 with no seed 2 needed", decide(False, grid(), {})["row"] == 1
          and decide(True, grid(), {})["row"] == 4 and decide(True, grid(), {})["seed2_needed"] == [])
    g = grid(c1016_d08=T(O2=up))
    k = (1016, 0.8)
    check("rows: one organisation effect → seed 2 needed for that chemistry and density only; repeated → 2; not "
          "repeated or the other sign or another metric → 4",
          decide(True, g, {})["row"] is None and decide(True, g, {})["seed2_needed"] == [k]
          and decide(True, g, {k: T(O2=yes)})["row"] == 2 and decide(True, g, {k: T(O2=yes)})["densities"] == [0.8]
          and decide(True, g, {k: none_})["row"] == 4 and decide(True, g, {k: T(O2=dn)})["row"] == 4
          and decide(True, g, {k: T(O1=yes)})["row"] == 4)
    g3 = grid(c1016_d08=S1, c1043_d08=S1)
    k3 = [(1016, 0.8), (1043, 0.8)]
    check("rows: stock in 2 of 3 at one density → seed 2 for those two; both repeat → 3; one repeats → 4",
          decide(True, g3, {})["seed2_needed"] == k3 and decide(True, g3, {q: S2 for q in k3})["row"] == 3
          and decide(True, g3, {q: S2 for q in k3})["densities"] == [0.8]
          and decide(True, g3, {k3[0]: S2, k3[1]: none_})["row"] == 4)
    check("rows: stock in one chemistry per density is not row 3 and needs no seed 2",
          decide(True, grid(c1016_d08=S1, c1043_d02=S1), {})["row"] == 4)
    gb = grid(c1016_d08=T(stock={"fires": True}, C=up), c1043_d08=S1)
    check("rows: organisation comes before stock; if it does not repeat, the stock decides",
          decide(True, gb, {k3[0]: T(stock={"repeat_ok": True}, C=yes), k3[1]: S2})["row"] == 2
          and decide(True, gb, {k3[0]: S2, k3[1]: S2})["row"] == 3)
    check("rows: a gel is not scored", decide(True, g3, {}, [k3[0]])["row"] == 4 and decide(True, g, {}, [k])["row"] == 4)
    # --- build from a start state written by today's exporter (it carries the later laws' tables), at a new density
    tmp = pathlib.Path(tempfile.mkdtemp())
    try:
        out = {}
        for rho in RHO_NEW:
            d = tmp / start_run(1007, rho)["id"] / "final_state"
            with contextlib.redirect_stdout(open(os.devnull, "w")):
                shutil.copytree(make_initial(rho, tmp / "init", (1007,)) / "c1007-D", d)
            m = json.loads((d / "meta.json").read_text())
            m["step"] = START_STEP
            (d / "meta.json").write_text(json.dumps(m))
            (d / "events.json").write_text("{}")
            had = "Estar" in m and "G_x" in m["physics"]
            with patched(sys.modules[__name__], RUNS=tmp, EXPORTS=tmp / "exports"):
                for a in ARMS:
                    build_one(a, 1007, rho)
                    x = json.loads((export_dir(a, 1007, rho) / "meta.json").read_text())
                    out[(a, rho)] = (had, check_export(a, 1007, rho), x["l"] == Ls[rho], x["spec_version"] == SPEC,
                                     x["physics"]["G1"] == E.ARM_G1[a])
        check("build at 0.2 and 0.8 from a state of today's exporter: checks pass, label v0.6, G1 9 and 0, new L",
              all(v == (True, [], True, True, True) for v in out.values()), str(out))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    # --- the runner's interface and the exports, if built
    import exp018 as T_
    check("runner interface of exp015.run_jobs is complete", all(hasattr(T_, x) for x in (
        "EXP_ID", "STATUS", "LOG_ROOT", "SIDECAR", "DEFINITIONS", "is_done", "check_config", "engine_cmd"))
        and all(set(("arm", "chem", "seed", "set", "start_step", "steps", "state", "light", "G1", "lock")) <= set(r)
                and r["arm"] in DEFINITIONS["spec_labels"] for r in pi + pm + p2))
    for rho in (RHO_REF,) + RHO_NEW:
        for c in CHEMS:
            for a in ARMS:
                errs = check_export(a, c, rho)
                if errs is not None:
                    check(f"export {export_dir(a, c, rho).name}: byte copies, laws, label, L", not errs, "; ".join(errs))
    d4 = export_dir("F9", 1007, RHO_REF)
    if (d4 / "meta.json").exists():
        q = compare_states(d4, E.export_dir("F9", 1007))
        check("build at 0.4 = exp-015's F9 export of 1007 (data byte for byte; meta: labels and source only)",
              q["data_identical"] and set(q["meta_keys_differing"]) <= {"spec_version", "experiment", "condition",
                                                                        "source_export", "source_state"}
              and q["meta_keys_added"] == ["start_state"] and not q["meta_keys_missing"], str(q["meta_keys_differing"]))
    print(f"selftest: {sum(res)}/{len(res)} passed in {time.time() - t0:.1f}s")
    return all(res)


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("init")
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    p = sub.add_parser("repro")
    p.add_argument("--gpu", action="store_true")
    sub.add_parser("pilot")
    p = sub.add_parser("smoke")
    p.add_argument("--density", type=float, default=None, help="one density only (0.4 tests the code path)")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=("init", "main", "seed2"))
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--targets", default=None, help="seed2: chem:density,... (default: result.json's seed2.needed)")
    sub.add_parser("status")
    sub.add_parser("selftest")
    p = sub.add_parser("analyze")
    p.add_argument("--out")
    p.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.cmd == "init":
        ok = cmd_init()
    elif a.cmd == "build":
        ok = cmd_build(a.force)
    elif a.cmd == "repro":
        ok = cmd_repro(a.gpu)
    elif a.cmd == "pilot":
        print(json.dumps(M.strip(start_report()), indent=1, default=float))
        ok = True
    elif a.cmd == "smoke":
        ok = cmd_smoke((a.density,) if a.density else RHO_NEW)
    elif a.cmd == "run":
        ok = cmd_run(a.set, a.jobs, parse_targets(a.targets))
    elif a.cmd == "status":
        cmd_status()
        ok = True
    elif a.cmd == "selftest":
        ok = cmd_selftest()
    else:
        ok = cmd_analyze(a.out, a.jobs) is not None
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
