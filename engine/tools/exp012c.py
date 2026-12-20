"""exp-012c "carrier, Track B" on the GPU engine, as preregistered in
lab/experiments/exp-012c-carrier-trackB/README.md (spec v0.3-draft: ADR-0022 + A1, G_x = 10; drawn chemistries).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp012c.py build [--force]                  # v0.3 exports (D, E, smoke p_x = 0) from exp-003
    $PY engine/tools/exp012c.py selftest [--quick]               # synthetic known-answer tests (CPU)
    $PY engine/tools/exp012c.py smoke                            # GPU: p_x = 0 ≡ v0.2.3; a law-on run; steps/s
    $PY engine/tools/exp012c.py throughput [--steps N]           # GPU: 4 concurrent law-on D runs → budget
    $PY engine/tools/exp012c.py run --set pilot|main|extension [--jobs 4]   # GPU, resumable, detached-friendly
    $PY engine/tools/exp012c.py status
    $PY engine/tools/exp012c.py analyze --pilot                  # pilot-diagnostics.json (README "Pilot" only)
    $PY engine/tools/exp012c.py analyze [--with-extension]       # result.json + media/ (README "Measurements")
    $PY engine/tools/exp012c.py debug-d1 build|code-check|run|analyze   # README Deviation D1 (G1 debug; placebo)

Detached: nohup caffeinate -i $PY engine/tools/exp012c.py run --set pilot --jobs 4 >> runs/exp-012c-logs/runner.log 2>&1 &
GPU commands (smoke, throughput, run) need the Metal device: outside the Claude Code sandbox.
READ-ONLY on runs/exp-003-* and runs/exp-010b-long-*: start states and reused data are only read.

Runs (README "Setup"). Every run continues an exp-003 700 τ final state for 4300 τ (run seed 1, Philox counters from
step 700 000, exactly as exp-010b), with exp-012b's observation flags plus snapshots:
  D   law on,  T_v = 3   runs/exp-012c-exports/D-c<s>  (exp-003-c<s>-D final + E*_t, e = 0, G_x = 10) -> exp-012c-c<s>-D
  E   law on,  T_v = 1   runs/exp-012c-exports/E-c<s>  (exp-003-c<s>-E final, same additions)         -> exp-012c-c<s>-E
  D0  law off, T_v = 3   runs/exp-003-c<s>-D/final_state itself (v0.2.3, as exp-010b)                 -> exp-012c-c<s>-D0
The exports change nothing but meta.json (law flag, E*_t = the oracle's §3.6 CHEM group-4 draw, G_x = 10, labels) and
add e.i8 = 0; positions, types, bonds and events.json are byte copies. So D and D0 share every motion and reaction
random number (README "Common random numbers").

Analysis (README "Measurements"), per chemistry, from rxn_hist.jsonl (cumulative per 25 τ block) and snapshots/:
  H    nominal chemical energy absorbed: plain Form/Break/Swap Σ B (exp010b.load_run) + the coupled-move B part
       (xpair) + H_x; H_x = Σ_t E*_t·Δe (xes, all four kinds, all types); H_b = H − H_x.
  Reach   K0 fit of the H_x release profile (exp-010b fit, d ∈ [0, 29.6) σ), window [1000, 4300] τ past the start.
          h_E(H_x): pilot from E, main exactly 0 (conditional on pilot G1). Bootstrap over 200 τ units, PCG64(12023).
  Pooled  stratum-weighted median of ℓ_x over detected sources (S_x z ≥ 3); CI by the two-level bootstrap.
  O1–O3   D vs D0 in the far zone over the late window [2300, 4300] τ, paired 200 τ blocks, t(9) → equivalent z.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import pathlib
import shutil
import statistics
import subprocess
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp010b as X  # noqa: E402
import exp012b as Y  # noqa: E402  (geometry, boot_weights, run helpers; nothing in it is changed)

REPO = X.REPO
RUNS = X.RUNS
BIN = X.BIN
EXP_DIR = REPO / "lab" / "experiments" / "exp-012c-carrier-trackB"
EXPORTS = RUNS / "exp-012c-exports"
LOG_ROOT = RUNS / "exp-012c-logs"
STATUS = RUNS / "exp-012c-runner.json"
SMOKE_DIR = RUNS / "exp-012c-smoke"
TPUT_DIR = RUNS / "exp-012c-throughput"

# ============================================================================ preregistered constants (README)
PILOT = (1109, 1015)                                    # exp-010b's long chemistries
MAIN = (1111, 1024, 1044, 1088, 1062, 1042)             # in this order; the drop order is 1042, then 1062
EXTENSION = (1091, 1077, 1107, 1030)                    # exp-010b extension list, first 4 (row 4 only; D only)
STRATA_EXPECTED = {"gas": {1109, 1111}, "clusters-T1": {1024, 1042}, "clusters-T2": {1015, 1044},
                   "clusters-T3": {1088, 1062}}
STRATUM_TOTAL = 120                                     # exp-003 chemistries (12 + 3 × 36)
REUSE_D0 = {1109: "exp-010b-long-c1109-D", 1015: "exp-010b-long-c1015-D"}   # README; O2 needs our own rerun
G_X = 10.0                                              # ADR-0022 A1, set explicitly in every law-on export
ESTAR_RANGE = (3.0, 7.0)                                # §3.6 (oracle Physics defaults; asserted)
START_STEP = 700_000                                    # exp-003 final state (700 τ)
RUN_STEPS = 4_300_000                                   # 4300 τ past the start (total age 5000 τ)
END_STEP = START_STEP + RUN_STEPS
REACH_WIN = (1000.0, 4300.0)                            # τ past the start: reach, use, P_far, λ_x, pilot
LATE_WIN = (2300.0, 4300.0)                             # τ past the start: organisation
UNIT_TAU = 200.0                                        # pairing unit of O1–O3 (acceptance review R4); pilot G1
REACH_UNIT_TAU = 400.0                                  # README D2 R1: reach, P_far, U_far and H_x G1 inference
U_SHIFT = 1e-6                                          # README D2 R2: U_far sensitivity shift (per atom per τ)
XTC_TAU = 200.0                                         # README D2 R3: excited-fraction time course step
SNAP_EVERY = 20_000                                     # snapshots every 20 τ; only the late window is kept
HIST_BLOCK_TAU = 25.0
N_BOOT = 10_000
BOOT_SEED = 12023
ELL_S = X.ELL_S                                         # 4.7 σ
SOURCE_Z = 3.0                                          # source detected
NO_SOURCE_Z = 2.0                                       # row 2: S_x z < 2 in both pilot chemistries
Z_G1 = Y.Z_G1                                           # 2.5758: 99 % two-sided
G1_REL = 0.1                                            # |relative| < 0.1
ORG_DELTA = 0.05                                        # |Δ| ≥ 0.05 (practical floor)
ORG_Z = 3.5                                             # |z| ≥ 3.5 (Bonferroni 8 × 3 at FWER ≈ 0.01)
EFOLD_D = (2.0, 25.0)                                   # λ_x fit range (bin centres)
TIMECOURSE_TAU = 500.0                                  # descriptive O1 time course
MAIN_BUDGET_H = 5.0                                     # drop rule: main set above 5 h → drop 1042, then 1062
ORG_METRICS = ("O1", "O2", "O3")
ZONES = ("far", "near", "vent")


def T_past(t_abs):
    return t_abs - START_STEP / 1000.0


def win_abs(w):
    return (START_STEP / 1000.0 + w[0], START_STEP / 1000.0 + w[1])


# ============================================================================ chemistry selection
def strata_and_weights(chems=None):
    """exp-010b strata (exp010b.strata_of on exp-003's labels), checked against the README; weights
    (stratum size / 120) / (number drawn from the stratum), over the chemistries given."""
    rows, _ = X.load_exp003()
    st = X.strata_of(rows)
    sizes = {k: len(v) for k, v in st.items()}
    chems = list(chems if chems is not None else PILOT + MAIN)
    of = {}
    for c in chems:
        hit = [k for k, v in st.items() if c in v]
        if len(hit) != 1:
            raise SystemExit(f"chemistry {c}: stratum {hit}")
        of[c] = hit[0]
    n_in = {k: sum(1 for c in chems if of[c] == k) for k in sizes}
    w = {c: sizes[of[c]] / STRATUM_TOTAL / n_in[of[c]] for c in chems}
    return {"stratum": of, "sizes": sizes, "weights": w, "n_in": n_in}


def check_selection():
    """README "Chemistries": strata, sizes, weights and the exp-010b provenance of the main and extension lists."""
    sw = strata_and_weights()
    errs = []
    if sum(sw["sizes"].values()) != STRATUM_TOTAL:
        errs.append(f"stratum sizes {sw['sizes']} do not sum to {STRATUM_TOTAL}")
    for k, v in STRATA_EXPECTED.items():
        got = {c for c, s in sw["stratum"].items() if s == k}
        if got != v:
            errs.append(f"stratum {k}: {sorted(got)} ≠ README {sorted(v)}")
    sel = X.selection()
    main010 = [c for c, _ in sel["main"]]
    if not set(MAIN) <= set(main010):
        errs.append(f"main {MAIN} not all in exp-010b's main set")
    first_ext = tuple(next(c for c, s in sel["extension"] if s == st) for st in X.STRATA)
    if first_ext != EXTENSION:      # README lists the first extension entry of each stratum (not extension[:4])
        errs.append(f"extension {EXTENSION} ≠ exp-010b's first extension entry per stratum {first_ext}")
    return sw, errs


# ============================================================================ exports
def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def src_state(chem, cond):
    return RUNS / f"exp-003-c{chem}-{cond}" / "final_state"


def export_dir(arm, chem):
    return EXPORTS / f"{arm}-c{chem}"


def drawn_estar(meta):
    """§3.6 E*_t of the chemistry seed (the oracle's CHEM group-4 draw), from an oracle Simulation rebuilt from the
    exp-003 meta; the chemistry tables and type layout are checked against the state."""
    import ark_export as ax
    from ark_oracle.simulation import Simulation
    cfg = ax.make_config(meta["n"], meta["l"], meta["chem_seed"], meta["run_seed"], meta["vents_cfg"],
                         integrator=meta["integrator"], dt=meta["physics"]["dt"], chemistry=meta["chemistry_cfg"],
                         overrides={"G_x": G_X}, law_excitation=True)
    sim = Simulation(cfg)
    ph = sim.phys
    assert ph.G_x == G_X and (ph.Estar_lo, ph.Estar_hi) == ESTAR_RANGE, (ph.G_x, ph.Estar_lo, ph.Estar_hi)
    assert abs(sim.p_x - 0.1) < 1e-15, sim.p_x
    assert np.allclose(sim.Btab, meta["b"], rtol=0, atol=1e-12), "B table differs from the state's"
    assert np.allclose(sim.eps, meta["eps"], rtol=0, atol=1e-12), "eps differs"
    assert np.allclose(sim.lam, meta["lam"], rtol=0, atol=1e-12), "lam differs"
    assert [int(v) for v in sim.valence] == meta["valence"], "valence differs"
    es = [float(x) for x in sim.Estar]
    assert all(ESTAR_RANGE[0] <= x <= ESTAR_RANGE[1] for x in es), es
    return es, sim.types


def build_export(arm, chem, out, p_x=None):
    """README "v0.3 additions": the exp-003 final state with the law switched on, E*_t drawn, e = 0, G_x = 10 (and,
    for the smoke only, the §6.7 test override p_x = 0)."""
    cond = "E" if arm == "E" else "D"
    src = src_state(chem, cond)
    meta = json.loads((src / "meta.json").read_text())
    assert meta["step"] == START_STEP and meta["run_seed"] == 1 and meta["chem_seed"] == chem, meta["step"]
    assert meta["chemistry"].get("track") == "B" and meta["spec_version"] == "v0.2.3"
    assert all(v["T"] == (1.0 if arm == "E" else 3.0) and v["R"] == X.R_V for v in meta["vents_cfg"])
    es, otypes = drawn_estar(meta)
    types = np.fromfile(src / "types.i32", "<i4")
    assert np.array_equal(types, otypes), "type layout differs from the oracle's INIT draw"
    m = dict(meta)
    m["spec_version"] = "v0.3-draft"
    m["Estar"] = es
    m["law_excitation"] = True
    m["n_excited"] = 0
    m["physics"] = {**meta["physics"], "G_x": G_X, "Estar_lo": ESTAR_RANGE[0], "Estar_hi": ESTAR_RANGE[1]}
    m["physics_overrides"] = {**meta.get("physics_overrides", {}), "G_x": G_X}
    if p_x is not None:
        m["physics_overrides"]["p_x"] = float(p_x)
    m.update({"experiment": "exp-012c", "condition": arm, "source_state": str(src),
              "track": "B (drawn; E*_t from CHEM group 4)"})
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    for f in ("pos.f64", "types.i32", "bonds.i32", "events.json"):
        shutil.copyfile(src / f, tmp / f)
    np.zeros(meta["n"], np.int8).tofile(tmp / "e.i8")
    (tmp / "meta.json").write_text(json.dumps(m, indent=1))
    # nothing but the law entries and labels differs from the source meta
    changed = sorted(k for k in set(m) | set(meta) if m.get(k) != meta.get(k))
    allowed = {"spec_version", "Estar", "law_excitation", "n_excited", "physics", "physics_overrides", "experiment",
               "condition", "source_state", "track"}
    assert set(changed) <= allowed, changed
    pch = sorted(k for k in set(m["physics"]) | set(meta["physics"]) if m["physics"].get(k) != meta["physics"].get(k))
    assert set(pch) == {"G_x", "Estar_lo", "Estar_hi"}, pch
    out = pathlib.Path(out)
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    return {"arm": arm, "chem": chem, "dir": str(out), "Estar": es, "p_x_override": p_x,
            "pos_sha256": sha(out / "pos.f64"), "bonds_sha256": sha(out / "bonds.i32"),
            "same_bytes_as_source": all(sha(out / f) == sha(src / f) for f in ("pos.f64", "types.i32", "bonds.i32"))}


def export_plan():
    out = [("D", c) for c in PILOT + MAIN + EXTENSION] + [("E", c) for c in PILOT]
    return out


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    sw, errs = check_selection()
    print(json.dumps({"strata": {c: s for c, s in sw["stratum"].items()}, "weights": sw["weights"],
                      "sizes": sw["sizes"], "selection_errors": errs}, indent=1), flush=True)
    if errs:
        raise SystemExit("selection does not match the README")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep = []
    jobs = [(a, c, None) for a, c in export_plan()] + [("px0", 1015, 0.0)]
    for arm, c, px in jobs:
        d = export_dir(arm, c)
        if (d / "meta.json").exists() and not force:
            r = {"arm": arm, "chem": c, "dir": str(d), "existing": True,
                 "Estar": json.loads((d / "meta.json").read_text())["Estar"]}
        else:
            t0 = time.time()
            r = build_export("D" if arm == "px0" else arm, c, d, p_x=px)
            r["arm"] = arm
            r["seconds"] = round(time.time() - t0, 1)
        rep.append(r)
        print(json.dumps(r), flush=True)
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "G_x": G_X, "exports": rep}, indent=1))
    return rep


# ============================================================================ runs
def run_id(arm, chem):
    return f"exp-012c-c{chem}-{arm}"


def plan(which):
    """pilot: D and E of the pilot chemistries, plus their D0 rerun with exp-012c's flags (the reused exp-010b long
    runs have no snapshots; see `analyze`); main: D and D0 of the main chemistries (interleaved); extension: D."""
    if which == "pilot":
        pairs = [(a, c) for c in PILOT for a in ("D", "E")] + [("D0", c) for c in PILOT]
    elif which == "main":
        pairs = [(a, c) for c in MAIN for a in ("D", "D0")]
    elif which == "extension":
        pairs = [("D", c) for c in EXTENSION]
    else:
        raise SystemExit(f"unknown set {which}")
    out = []
    for arm, c in pairs:
        state = src_state(c, "D") if arm == "D0" else export_dir(arm, c)
        out.append({"id": run_id(arm, c), "arm": arm, "chem": c, "set": which, "steps": RUN_STEPS,
                    "state": str(state), "snapshots": arm in ("D", "D0")})
    return out


def engine_cmd(r, out=None, steps=None, run_id_=None, snapshots=None):
    cmd = [str(BIN), "run", "--state", r["state"], "--steps", str(steps or r["steps"]), "--n-obs", str(X.N_OBS),
           "--run-id", run_id_ or r["id"], "--experiment", "exp-012c", "--out", str(out or RUNS),
           "--rxn-hist-width", str(X.HIST_W), "--rxn-hist-bins", str(X.HIST_BINS),
           "--hist-every", str(X.HIST_EVERY), "--profile-every", str(X.PROFILE_EVERY)]
    if r["snapshots"] if snapshots is None else snapshots:
        cmd += ["--snapshot-every", str(SNAP_EVERY)]
    return cmd


def late_snapshot_steps():
    a, b = win_abs(LATE_WIN)
    return list(range(int(a * 1000) + SNAP_EVERY, int(b * 1000) + 1, SNAP_EVERY))      # (3000, 5000] τ: 100


def prune_snapshots(rdir):
    keep = set(late_snapshot_steps())
    sd = pathlib.Path(rdir) / "snapshots"
    if not sd.exists():
        return 0
    n = 0
    for f in sd.iterdir():
        st = int(f.stem.split("_")[1])
        if st not in keep:
            f.unlink()
            n += 1
    return n


def is_done(r):
    rdir = RUNS / r["id"]
    if not X.run_done(rdir, END_STEP):
        return False
    if r.get("snapshots"):
        sd = rdir / "snapshots"
        return all((sd / f"pos_{s}.f32").exists() and (sd / f"bonds_{s}.i32").exists() for s in late_snapshot_steps())
    return True


def in_progress_elsewhere(r, stale_s=600):
    """A run directory whose progress.json says running and was updated in the last 10 min belongs to another
    runner: skip it (never delete it)."""
    p = RUNS / r["id"] / "progress.json"
    if not p.exists():
        return False
    try:
        pr = json.loads(p.read_text())
    except Exception:
        return False
    return pr.get("status") != "done" and time.time() - p.stat().st_mtime < stale_s


def cmd_run(which, jobs):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    runs = plan(which)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    busy = [r["id"] for r in runs if not is_done(r) and in_progress_elsewhere(r)]
    if busy:
        print(f"skipping runs in progress elsewhere: {busy}", flush=True)
    runs = [r for r in runs if r["id"] not in busy]
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    logf = LOG_ROOT / "runner.log"

    def log(msg):
        print(msg, flush=True)
        with open(logf, "a") as f:
            f.write(msg + "\n")
    log(f"[{X.now_iso()}] exp-012c run --set {which} --jobs {jobs}: {len(runs)} runs")
    return X.run_jobs(runs, jobs, engine_cmd, is_done, LOG_ROOT, STATUS, "exp-012c", which,
                      finish=lambda r: prune_snapshots(RUNS / r["id"]) if r.get("snapshots") else None, log=log)


def cmd_status():
    for which in ("pilot", "main", "extension"):
        for r in plan(which):
            rdir = RUNS / r["id"]
            p = rdir / "progress.json"
            st = "missing"
            if p.exists():
                pr = json.loads(p.read_text())
                st = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
            print(f"{which:9s} {r['id']:28s} {'DONE' if is_done(r) else '    '} {st}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ data
class Run:
    """Block increments of one run (first axis = 25 τ block). H, Hx, Hb [b, bin] (kT); xc [b, 4 kind, bin] (flip up,
    flip down, coupled Form, coupled Break; all types); xp [b, Form/Break, K·K pair lo·K + hi, bin]; exc, At, deg,
    ebond [b, K, bin] (mean excited atoms, atoms, bond ends, Σ B over bond ends); A [b, bin]; tau, t0 [b] (absolute τ)."""
    ARR = ("H", "Hx", "Hb", "xc", "xp", "exc", "At", "deg", "ebond", "A", "tau", "t0")

    def __init__(self, **kw):
        for f in self.ARR:
            setattr(self, f, kw.get(f))
        self.info = kw.get("info", {})

    def window(self, a, b):
        m = (self.t0 >= a - 1e-9) & (self.t0 + self.tau <= b + 1e-9)
        return Run(info=self.info, **{f: (None if getattr(self, f) is None else getattr(self, f)[m]) for f in self.ARR})


def load_run(rdir):
    """README "Components": H = plain Σ B (exp010b.load_run) + coupled-move B part (xpair) + H_x, H_x = Σ xes."""
    rdir = pathlib.Path(rdir)
    R = X.load_run(rdir)
    cfg = json.loads((rdir / "config.json").read_text())
    h = cfg["rxn_hist"]
    nv, nd, K = h["nvents"], h["nbins"], h["K"]
    lines = [json.loads(s) for s in (rdir / "rxn_hist.jsonl").read_text().splitlines()]
    nl, nb = len(lines), len(lines) - 1
    Bt = np.array(json.loads((rdir / "final_state" / "meta.json").read_text())["b"], float)
    wB = np.array([Bt[a][b] if a <= b else 0.0 for a in range(K) for b in range(K)])
    xc = np.zeros((nb, 4, nd))
    xp = None
    Hx = np.zeros((nb, nd))
    bond_c = np.zeros((nb, nd))
    exc = None
    info = {"rdir": str(rdir), "K": K, "law": bool((cfg.get("excitation") or {}).get("on", False)),
            "Estar": (cfg.get("excitation") or {}).get("Estar"), "B": Bt.tolist(),
            "vents": [[v["x"], v["y"]] for v in cfg["vents"]], "L": cfg["L"], "dt": cfg["dt"]}
    if "xcnt" in lines[0]:
        f = lambda key: np.diff(np.array([x[key] for x in lines], dtype=np.int64).reshape(nl, 4, nv, nd), axis=0).sum(2)
        xc = f("xcnt").astype(float)
        Hx = f("xes").sum(1) / Y.Q32
        if "xpair" not in lines[0]:
            raise ValueError(f"{rdir}: law on without xpair (engine before 2026-12-20)")
        xp = np.diff(np.array([x["xpair"] for x in lines], dtype=np.int64).reshape(nl, 2, K * K, nd), axis=0)
        bond_c = (wB[None, :, None] * xp[:, 0]).sum(1) - (wB[None, :, None] * xp[:, 1]).sum(1)
    prof = [x.get("profile") for x in lines[1:]]
    if "exc" in (prof[0] or {}):
        ns = np.array([p["samples"] for p in prof], float)
        exc = np.array([p["exc"] for p in prof], float).reshape(nb, nv, K, nd).sum(1) / ns[:, None, None]
    H = R.H + bond_c + Hx
    Hb = R.H + bond_c
    pr = rdir / "progress.json"
    if pr.exists():
        info["steps_per_sec"] = json.loads(pr.read_text()).get("steps_per_sec")
    return Run(H=H, Hx=Hx, Hb=Hb, xc=xc, xp=xp, exc=exc, At=R.atoms_t, deg=R.deg, ebond=R.ebond, A=R.A,
               tau=R.tau, t0=R.t0, info=info)


def unit_ids(t0, w0, unit=UNIT_TAU):
    """200 τ units anchored at the window start w0 (absolute τ); a window that is not a multiple of 200 τ ends in a
    shorter unit (reach window: 3300 τ = 16 × 200 + 100)."""
    return np.floor((np.asarray(t0) - w0) / unit + 1e-9).astype(int)


def to_units(x, ids):
    x = np.asarray(x, float)
    n = ids.max() + 1
    out = np.zeros((n,) + x.shape[1:])
    np.add.at(out, ids, x)
    return out


# ============================================================================ statistics
def t_sf2(t, nu):
    """Two-sided p of Student's t: I_{ν/(ν+t²)}(ν/2, 1/2) (regularised incomplete beta, Lentz continued fraction)."""
    t = abs(float(t))
    if not math.isfinite(t):
        return 0.0
    x = nu / (nu + t * t)
    return _betainc(nu / 2.0, 0.5, x)


def _betainc(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1.0 - math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + b * math.log1p(-x)
                          + a * math.log(x)) * _betacf(b, a, 1 - x) / b


def _betacf(a, b, x, itmax=500, eps=1e-15):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > tiny else tiny)
        c = 1 + aa / c
        c = c if abs(c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > tiny else tiny)
        c = 1 + aa / c
        c = c if abs(c) > tiny else tiny
        de = d * c
        h *= de
        if abs(de - 1) < eps:
            break
    return h


def z_equiv(t, nu):
    """Equivalent two-sided normal z of a t(ν) statistic (sign kept)."""
    p = t_sf2(t, nu)
    if p <= 0:
        return math.copysign(40.0, t)
    z = -statistics.NormalDist().inv_cdf(min(p / 2, 0.5))
    return math.copysign(z, t)


def paired_t(dD, d0):
    """README "Few blocks": Δ = mean paired difference / |mean D0|; t = mean d / (sd d / √n), referred to t(n−1)
    and converted to an equivalent two-sided z."""
    dD, d0 = np.asarray(dD, float), np.asarray(d0, float)
    d = dD - d0
    n = len(d)
    m0 = float(d0.mean())
    md = float(d.mean())
    sd = float(d.std(ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 1 else 0.0
    t = md / se if se > 0 else (0.0 if md == 0 else math.copysign(math.inf, md))
    z = z_equiv(t, n - 1) if n > 1 else 0.0
    delta = md / abs(m0) if m0 != 0 else float("nan")
    return {"X_D": float(dD.mean()), "X_D0": m0, "delta": delta, "t": float(t), "df": n - 1, "z": float(z),
            "se_diff": se, "n_blocks": n,
            "effect": bool(np.isfinite(delta) and abs(delta) >= ORG_DELTA and abs(z) >= ORG_Z)}


def wmedian_rows(vals, wts):
    """Weighted median of every row (lower median: the first value at cumulative weight ≥ 1/2); rows of zero
    weight give NaN."""
    vals, wts = np.atleast_2d(vals), np.atleast_2d(wts)
    o = np.argsort(vals, axis=1, kind="stable")
    vs = np.take_along_axis(vals, o, 1)
    cw = np.cumsum(np.take_along_axis(wts, o, 1), 1)
    tot = cw[:, -1:]
    with np.errstate(invalid="ignore", divide="ignore"):
        cw = cw / tot
    idx = np.argmax(cw >= 0.5 - 1e-12, axis=1)
    out = vs[np.arange(len(vs)), idx]
    return np.where(tot[:, 0] > 0, out, np.nan)


def two_level(point, boot, wt, use, rng, nboot=N_BOOT, stat="median"):
    """README "Pooled reach": resample chemistries with replacement (unstratified, keeping their weights), then a
    block-bootstrap replicate within each picked chemistry. point [n], boot [n, B], wt [n], use [n] bool."""
    n = len(point)
    pick = rng.integers(0, n, size=(nboot, n))
    rep = rng.integers(0, boot.shape[1], size=(nboot, n))
    vals = boot[pick, rep]
    w = (wt * use)[pick]
    if stat == "median":
        pt = float(wmedian_rows(point[None, :], (wt * use)[None, :])[0])
        b = wmedian_rows(vals, w)
    else:
        ww = wt * use
        pt = float((ww * point).sum() / ww.sum()) if ww.sum() > 0 else float("nan")
        with np.errstate(invalid="ignore", divide="ignore"):
            b = (w * vals).sum(1) / w.sum(1)
    ok = np.isfinite(b)
    lo, hi = np.quantile(b[ok], [0.025, 0.975]) if ok.sum() > 100 else (float("nan"), float("nan"))
    return {"point": pt, "ci95": [float(lo), float(hi)], "valid_frac": float(ok.mean())}


# ============================================================================ per-chemistry reach / use
def baseline(E, attr):
    return float(getattr(E, attr).sum() / (E.A * E.tau[:, None]).sum())


def chem_reach(D, E, geo, rng, nboot=N_BOOT, pilot_only=False, unit=UNIT_TAU):
    """One chemistry over the reach window. h_E from E (pilot) or exactly 0 (E is None: main). Bootstrap over 200 τ
    units (D and E jointly, same unit weights). pilot_only: S_x, z and G1 only (README "Pilot")."""
    w0 = D.t0[0]
    ids = unit_ids(D.t0, w0, unit)
    if E is not None and (len(E.tau) != len(D.tau) or not np.allclose(E.t0, D.t0)):
        raise ValueError("D and E windows differ")
    hx = baseline(E, "Hx") if E is not None else 0.0
    hH = baseline(E, "H") if E is not None else 0.0
    inner, ks, near, area = geo["inner"], geo["ks"], geo["near"], geo["area"]
    far = np.where(geo["d"] >= ELL_S - 1e-9)[0]
    UX = to_units(D.Hx - hx * D.A * D.tau[:, None], ids)
    UH = to_units(D.H - hH * D.A * D.tau[:, None], ids)
    Ut = to_units(D.tau, ids)
    T = Ut.sum()
    W = Y.boot_weights(rng, len(Ut), nboot)
    Tb = W @ Ut
    Sx = UX[:, inner].sum() / T
    Sxb = (W @ UX[:, inner].sum(1)) / Tb
    se = float(Sxb.std(ddof=1))
    z = Sx / se if se > 0 else float("inf")
    out = {"h_E_Hx": hx, "h_E_H": hH, "S_x": float(Sx), "S_x_se": se, "S_x_z": float(z),
           "source_detected": bool(Sx > 0 and z >= SOURCE_Z), "n_units": int(len(Ut)),
           "unit_tau": [float(v) for v in Ut], "window_tau": float(T)}
    if E is not None:
        UEX = to_units(E.Hx - hx * E.A * E.tau[:, None], ids)
        g1 = {}
        for name, x in (("E_vent_uptake", UEX[:, inner].sum(1)), ("E_near_release", -UEX[:, near].sum(1))):
            pt = x.sum() / T
            s = float(((W @ x) / Tb).std(ddof=1))
            zz = pt / s if s > 0 else 0.0
            rel = pt / Sx if Sx else float("inf")
            g1[name] = {"point_kT_per_tau": float(pt), "se": s, "z": float(zz), "relative_to_S_x": float(rel),
                        "ci99": [float(pt - Z_G1 * s), float(pt + Z_G1 * s)],
                        "pass": bool(abs(zz) <= Z_G1 and abs(rel) < G1_REL)}
        g1["pass"] = all(v["pass"] for v in g1.values() if isinstance(v, dict))
        # use-flux G1: E's net coupled flux per atom per τ in the far zone; scale = D's gross coupled Form rate there
        nE = to_units((E.xp[:, 0] - E.xp[:, 1]).sum(1)[:, far].sum(1), ids)
        aE = to_units((E.A * E.tau[:, None])[:, far].sum(1), ids)
        fD = to_units(D.xp[:, 0].sum(1)[:, far].sum(1), ids)
        aD = to_units((D.A * D.tau[:, None])[:, far].sum(1), ids)
        uE = nE.sum() / aE.sum()
        s = float(((W @ nE) / (W @ aE)).std(ddof=1))
        zz = uE / s if s > 0 else 0.0
        scale = fD.sum() / aD.sum()
        rel = uE / scale if scale > 0 else float("inf")
        g1["use_flux"] = {"U_E_far_per_atom_tau": float(uE), "se": s, "z": float(zz),
                          "scale_D_gross_coupled_form_far": float(scale), "relative": float(rel),
                          "ci99": [float(uE - Z_G1 * s), float(uE + Z_G1 * s)],
                          "pass": bool(abs(zz) <= Z_G1 and abs(rel) < G1_REL)}
        g1["pass_all"] = bool(g1["pass"] and g1["use_flux"]["pass"])
        out["G1"] = g1
    if pilot_only:
        return out
    # reach ℓ_x
    p = -UX[:, ks].sum(0) / (T * area[ks]) / Sx if Sx != 0 else np.full(len(ks), np.nan)
    ell, amp = X.fit_ell(p, geo["w"], geo["G"]) if Sx > 0 else (np.array([0.0]), np.array([0.0]))
    relb = (W @ -UX[:, ks]) / (Tb[:, None] * area[ks])
    with np.errstate(invalid="ignore", divide="ignore"):
        pb = relb / Sxb[:, None]
    ellb, _ = X.fit_ell(np.where(Sxb[:, None] > 0, pb, -1.0), geo["w"], geo["G"])
    lo, hi = np.quantile(ellb, [0.025, 0.975])
    good = Sxb > 0
    out.update({"ell_x": float(ell[0]), "amp": float(amp[0]), "ell_x_ci95": [float(lo), float(hi)],
                "profile": p.tolist(),
                "profile_ci95": np.quantile(pb[good], [0.025, 0.975], 0).tolist() if good.sum() > 10 else None,
                "_ellb": ellb})
    # P_far: share of the total S released at d ≥ ℓ_S (bin centres), overall and the H_x part
    SH = UH[:, inner].sum() / T
    SHb = (W @ UH[:, inner].sum(1)) / Tb
    pf = {}
    for name, U in (("H", UH), ("H_x", UX)):
        rel = -U[:, far].sum(1)
        b = (W @ rel) / Tb / SHb
        pf[name] = {"P_far": float(rel.sum() / T / SH), "ci95": np.quantile(b, [0.025, 0.975]).tolist(), "_b": b}
    relx = -UX[:, far].sum(1)
    pf["H_x_of_S_x"] = {"P_far": float(relx.sum() / T / Sx) if Sx else float("nan"),
                        "ci95": np.quantile((W @ relx) / Tb / Sxb, [0.025, 0.975]).tolist()}
    out["S"] = float(SH)
    out["S_se"] = float(SHb.std(ddof=1))
    out["P_far"] = pf
    out["far_bins_from_r"] = float(geo["edges"][far[0]])
    # use U_far: all pairs, per atom (all types) per τ, minus U_E (pilot) or 0 (main)
    nD = to_units((D.xp[:, 0] - D.xp[:, 1]).sum(1)[:, far].sum(1), ids)
    aD = to_units((D.A * D.tau[:, None])[:, far].sum(1), ids)
    uD = nD.sum() / aD.sum()
    bD = (W @ nD) / (W @ aD)
    if E is not None:
        nE = to_units((E.xp[:, 0] - E.xp[:, 1]).sum(1)[:, far].sum(1), ids)
        aE = to_units((E.A * E.tau[:, None])[:, far].sum(1), ids)
        uE, bE = nE.sum() / aE.sum(), (W @ nE) / (W @ aE)
    else:
        uE, bE = 0.0, np.zeros(nboot)
    out["U_far"] = {"U": float(uD - uE), "ci95": np.quantile(bD - bE, [0.025, 0.975]).tolist(),
                    "U_D": float(uD), "U_E": float(uE), "U_E_source": "E arm" if E is not None else "0 (pilot G1)",
                    "form_D": int(D.xp[:, 0].sum(1)[:, far].sum()), "break_D": int(D.xp[:, 1].sum(1)[:, far].sum()),
                    "_b": bD - bE}
    return out


def efold(d, y):
    """λ of log(y) = a − d/λ (least squares over y > 0)."""
    m = (y > 0) & np.isfinite(y)
    if m.sum() < 3:
        return float("nan"), int(m.sum())
    sl = np.polyfit(d[m], np.log(y[m]), 1)[0]
    return (float(-1.0 / sl) if sl != 0 else float("inf")), int(m.sum())


def excess_efold(D, geo):
    """README λ_x (descriptive): excited fraction minus its T = 1 equilibrium e^{−E*}/(1 + e^{−E*}), per type and
    atom-weighted over types, over bin centres d ∈ [2, 25) σ."""
    bins = np.where((geo["d"] >= EFOLD_D[0] - 1e-9) & (geo["d"] < EFOLD_D[1] - 1e-9))[0]
    d = geo["d"][bins]
    es = np.array(D.info["Estar"], float)
    eq = np.exp(-es) / (1 + np.exp(-es))
    et = (D.exc * D.tau[:, None, None]).sum(0)[:, bins]
    at = (D.At * D.tau[:, None, None]).sum(0)[:, bins]
    out = {"per_type": []}
    with np.errstate(invalid="ignore", divide="ignore"):
        for t in range(len(es)):
            ex = et[t] / at[t] - eq[t]
            lam, n = efold(d, ex)
            out["per_type"].append({"type": t, "Estar": float(es[t]), "eq_T1": float(eq[t]),
                                    "atom_time": float(at[t].sum()), "lambda": lam, "n_bins_positive": n})
        exs = (et - eq[:, None] * at).sum(0) / at.sum(0)
    out["all_types"] = dict(zip(("lambda", "n_bins_positive"), efold(d, exs)))
    out["excess_profile_all_types"] = exs.tolist()
    out["d"] = d.tolist()
    return out


def pilot_quantities(D, E, geo):
    """README "Pilot": τ_eff and the loss split (bulk d > 15 σ, and all space), excited fractions in the core and the
    bulk (per type and total), for one chemistry's D (and E)."""
    out = {}
    for name, R in (("D", D), ("E", E)):
        if R is None:
            continue
        q = {}
        for zone, b in (("bulk", geo["bulk"]), ("core", geo["core"]), ("all", np.arange(len(geo["d"])))):
            et = (R.exc * R.tau[:, None, None]).sum(0)[:, b].sum(1)
            at = (R.At * R.tau[:, None, None]).sum(0)[:, b].sum(1)
            z = {"excited_fraction": float(et.sum() / at.sum()),
                 "excited_fraction_per_type": (et / np.where(at > 0, at, np.nan)).tolist(), "atom_time": float(at.sum())}
            if zone in ("bulk", "all"):
                down = R.xc[:, 1][:, b].sum()
                cform = R.xc[:, 2][:, b].sum()
                z["tau_eff"] = float(et.sum() / (down + cform)) if down + cform > 0 else None
                z["loss_split"] = {"flip_down": float(down / (down + cform)) if down + cform else None,
                                   "coupled_form": float(cform / (down + cform)) if down + cform else None,
                                   "n_flip_down": int(down), "n_coupled_form": int(cform),
                                   "n_flip_up": int(R.xc[:, 0][:, b].sum()), "n_coupled_break": int(R.xc[:, 3][:, b].sum())}
            q[zone] = z
        q["Estar"] = R.info["Estar"]
        q["steps_per_sec"] = R.info.get("steps_per_sec")
        out[name] = q
    return out


# ============================================================================ organisation (O1–O3)
def zone_bins(geo):
    d = geo["d"]
    return {"far": np.where(d >= ELL_S - 1e-9)[0], "near": np.where((d >= -1e-9) & (d < ELL_S - 1e-9))[0],
            "vent": np.where(d < -1e-9)[0]}


def profile_blocks(R, bins, ids):
    """Per 200 τ unit and type: atom-time, bond-end-time and Σ B-time over the bins."""
    w = R.tau[:, None]
    at = to_units((R.At[:, :, bins].sum(2)) * w, ids)
    dg = to_units((R.deg[:, :, bins].sum(2)) * w, ids)
    eb = to_units((R.ebond[:, :, bins].sum(2)) * w, ids)
    return at, dg, eb


def std_series(at, x, f):
    """Σ_t f_t·X_t per block, X_t = x_t / (2 a_t) (bonds per atom: each bond has two ends). A type with no atoms in
    a block takes its window value."""
    with np.errstate(invalid="ignore", divide="ignore"):
        Xt = x / (2 * at)
        Xw = x.sum(0) / (2 * at.sum(0))
    Xt = np.where(at > 0, Xt, np.where(np.isfinite(Xw), Xw, 0.0)[None, :])
    return (Xt * f[None, :]).sum(1), int((at <= 0).sum())


def org_profile(D, D0, geo, zone="far"):
    """O1 (bonds per atom) and O3 (Σ B per atom), composition-standardised to D0's zone type fractions (README R4),
    plus the raw values and the type fractions; paired 200 τ blocks of the late window, t(9)."""
    a, b = win_abs(LATE_WIN)
    Dw, Zw = D.window(a, b), D0.window(a, b)
    if len(Dw.tau) != len(Zw.tau) or not np.allclose(Dw.t0, Zw.t0):
        raise ValueError("D and D0 late windows differ")
    ids = unit_ids(Dw.t0, a)
    bins = zone_bins(geo)[zone]
    aD, gD, eD = profile_blocks(Dw, bins, ids)
    a0, g0, e0 = profile_blocks(Zw, bins, ids)
    f0 = a0.sum(0) / a0.sum()
    fD = aD.sum(0) / aD.sum()
    out = {"type_fraction_D": fD.tolist(), "type_fraction_D0": f0.tolist(), "n_blocks": int(len(a0))}
    for name, xD, x0 in (("O1", gD, g0), ("O3", eD, e0)):
        sD, nmiss = std_series(aD, xD, f0)
        s0, _ = std_series(a0, x0, f0)
        r = paired_t(sD, s0)
        r["missing_type_blocks_D"] = nmiss
        rawD = xD.sum(1) / (2 * aD.sum(1))
        raw0 = x0.sum(1) / (2 * a0.sum(1))
        r["raw"] = paired_t(rawD, raw0)
        r["blocks_D_std"], r["blocks_D0"] = sD.tolist(), s0.tolist()
        out[name] = r
    return out


def components(bonds):
    """Bond-graph components: labels (smallest atom id of the component) by min-label propagation + pointer jumping."""
    N = len(bonds)
    i, k = np.nonzero(bonds >= 0)
    j = bonds[i, k]
    m = i < j
    i, j = i[m], j[m]
    lab = np.arange(N)
    for _ in range(10_000):
        mn = np.minimum(lab[i], lab[j])
        new = lab.copy()
        np.minimum.at(new, i, mn)
        np.minimum.at(new, j, mn)
        np.minimum.at(new, lab, new)        # hook the old root
        new = new[new]
        while True:
            nn = new[new]
            if np.array_equal(nn, new):
                break
            new = nn
        if np.array_equal(new, lab):
            break
        lab = new
    assert np.all(lab[i] == lab[j]), "component labelling did not converge"
    return lab, i, j


def molecules(pos, bonds, L, vents):
    """Per molecule: size n, bond count b, torus-unwrapped centroid → d = distance to the nearest vent centre − r_e."""
    lab, i, j = components(bonds)
    N = len(pos)
    up = np.full((N, 2), np.nan)
    root = lab == np.arange(N)
    up[root] = pos[root]
    known = root.copy()
    a = np.concatenate([i, j])
    b = np.concatenate([j, i])
    for _ in range(N):
        m = known[a] & ~known[b]
        if not m.any():
            break
        aa, bb = a[m], b[m]
        dv = pos[bb] - pos[aa]
        dv -= L * np.round(dv / L)
        up[bb] = up[aa] + dv            # several parents may write; each gives a consistent image (bonds ≪ L/2)
        known[bb] = True
    assert known.all()
    roots, inv = np.unique(lab, return_inverse=True)
    n = np.bincount(inv)
    cx = np.bincount(inv, up[:, 0]) / n
    cy = np.bincount(inv, up[:, 1]) / n
    c = np.stack([cx % L, cy % L], 1)
    nb = np.bincount(inv[i], minlength=len(roots))
    r = np.full(len(roots), np.inf)
    for v in vents:
        dv = c - np.asarray(v)[None, :]
        dv -= L * np.round(dv / L)
        r = np.minimum(r, np.hypot(dv[:, 0], dv[:, 1]))
    return n, nb, r - X.R_E


def o2_snapshot(pos, bonds, L, vents):
    """O2 per zone: bond-weighted mean molecule size Σ b_m n_m / Σ b_m over molecules whose centroid is in the
    zone; also the atom-weighted Σ n² / Σ n (monomers included), descriptive."""
    n, nb, d = molecules(pos, bonds, L, vents)
    zones = {"far": d >= ELL_S - 1e-9, "near": (d >= -1e-9) & (d < ELL_S - 1e-9), "vent": d < -1e-9}
    out = {}
    for z, m in zones.items():
        out[z] = {"bond_weighted": float((nb[m] * n[m]).sum() / nb[m].sum()) if nb[m].sum() > 0 else float("nan"),
                  "atom_weighted": float((n[m] ** 2).sum() / n[m].sum()) if n[m].sum() > 0 else float("nan")}
    return out


def o2_series(rdir, info):
    """O2 per late-window snapshot, averaged per 200 τ block (10 snapshots each)."""
    rdir = pathlib.Path(rdir)
    steps = late_snapshot_steps()
    if not all((rdir / "snapshots" / f"pos_{s}.f32").exists() for s in steps):
        return None
    L = info["L"]
    vents = info["vents"]
    per = {z: {k: [] for k in ("bond_weighted", "atom_weighted")} for z in ZONES}
    for s in steps:
        pos = np.fromfile(rdir / "snapshots" / f"pos_{s}.f32", "<f4").astype(np.float64).reshape(-1, 2)
        bonds = np.fromfile(rdir / "snapshots" / f"bonds_{s}.i32", "<i4").reshape(-1, 4)
        o = o2_snapshot(pos, bonds, L, vents)
        for z in ZONES:
            for k in per[z]:
                per[z][k].append(o[z][k])
    a = win_abs(LATE_WIN)[0]
    ids = unit_ids(np.array(steps) / 1000.0 - SNAP_EVERY / 1000.0, a)   # snapshot at the end of its 20 τ
    out = {}
    for z in ZONES:
        out[z] = {k: [float(np.nanmean(np.array(v)[ids == u])) for u in range(ids.max() + 1)] for k, v in per[z].items()}
    return out


def organisation(D_dir, D0_dir, D, D0, geo):
    out = {"D": str(D_dir), "D0": str(D0_dir)}
    for zone in ZONES:
        out[zone] = org_profile(D, D0, geo, zone)
    oD, o0 = o2_series(D_dir, D.info), o2_series(D0_dir, D0.info)
    for zone in ZONES:
        if oD is None or o0 is None:
            out[zone]["O2"] = {"available": False,
                               "why": f"late-window snapshots missing in {D_dir if oD is None else D0_dir}"}
        else:
            r = paired_t(oD[zone]["bond_weighted"], o0[zone]["bond_weighted"])
            r["atom_weighted"] = paired_t(oD[zone]["atom_weighted"], o0[zone]["atom_weighted"])
            r["available"] = True
            out[zone]["O2"] = r
    far = out["far"]
    out["effect"] = bool(any(far[m].get("effect", False) for m in ORG_METRICS))
    out["effect_metrics"] = [m for m in ORG_METRICS if far[m].get("effect", False)]
    # descriptive: O1 time course in 500 τ blocks over the whole run (raw and standardised to each block's D0)
    tc = []
    bins = zone_bins(geo)["far"]
    ids = np.floor((D.t0 - D.t0[0]) / TIMECOURSE_TAU + 1e-9).astype(int)
    if len(D.t0) == len(D0.t0) and np.allclose(D.t0, D0.t0):
        aD, gD, _ = profile_blocks(D, bins, ids)
        a0, g0, _ = profile_blocks(D0, bins, ids)
        for u in range(len(aD)):
            f0 = a0[u] / a0[u].sum()
            sD, _ = std_series(aD[u:u + 1], gD[u:u + 1], f0)
            s0, _ = std_series(a0[u:u + 1], g0[u:u + 1], f0)
            rawD, raw0 = gD[u].sum() / (2 * aD[u].sum()), g0[u].sum() / (2 * a0[u].sum())
            tc.append({"t_past_start": float(u * TIMECOURSE_TAU), "delta_std": float((sD[0] - s0[0]) / abs(s0[0])),
                       "delta_raw": float((rawD - raw0) / abs(raw0))})
    out["O1_time_course_far"] = tc
    return out


# ============================================================================ decision
ACTIONS = {
    1: "G1 fails (or p_x = 0 is not bit-identical to v0.2.3): stop and debug. Nothing below is interpreted.",
    2: "No carrier source: record that drawn E* in [3, 7] does not load carriers at T_v = 3; skip the main set; "
       "diagnose from the pilot; next step an ADR question on the E* range.",
    3: "Reach fails: Track A's reach does not transfer. Diagnose (D of bound carriers, coupled loss). STRATEGY "
       "rethink; condensate detector not built.",
    4: "Reach ambiguous: run the extension chemistries (D only, same length) and re-decide once; if still ambiguous, "
       "row 3 for queue purposes.",
    5: "Drive without organisation at 5000 τ: condensate detector not built; exp-011a stays queued; STRATEGY gets a "
       "storage design question (Ember review before any ADR).",
    6: "Reach holds and ≥ 1 chemistry shows an organisation effect: preregister exp-013, build the condensate "
       "detector, unpark exp-011a.",
}


def decide(g1_pass, smoke_identical, pilot_z, median, org_effects, extended):
    """README "Outcome → action": rows in order, the first that matches decides. pilot_z: S_x z of the pilot
    chemistries; median: {"point", "ci95"} or None (no detected source); org_effects: chemistries with an effect."""
    if not g1_pass or smoke_identical is False:
        return {"row": 1, "action": ACTIONS[1]}
    if all(z < NO_SOURCE_Z for z in pilot_z):
        return {"row": 2, "action": ACTIONS[2]}
    if median is None or not np.isfinite(median["ci95"][1]):
        return {"row": 3, "action": ACTIONS[3], "why": "no chemistry with a detected source"}
    lo, hi = median["ci95"]
    if hi < ELL_S:
        return {"row": 3, "action": ACTIONS[3], "organisation_effects_descriptive": org_effects}
    if lo < ELL_S:
        if extended:
            return {"row": 4, "action": ACTIONS[4], "then": "still ambiguous after the extension: row 3 for queue purposes",
                    "queue_row": 3, "organisation_effects_descriptive": org_effects}
        return {"row": 4, "action": ACTIONS[4], "next": "run --set extension, then analyze --with-extension",
                "organisation_effects_descriptive": org_effects}
    if not org_effects:
        return {"row": 5, "action": ACTIONS[5]}
    return {"row": 6, "action": ACTIONS[6], "organisation_effects": org_effects}


# ============================================================================ analyze
def strip(x):
    """Drop the private bootstrap arrays (keys starting with "_") before writing json."""
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if not str(k).startswith("_")}
    if isinstance(x, list):
        return [strip(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def load_reach(chem, arm, root=None):
    root = root or RUNS
    a, b = win_abs(REACH_WIN)
    rdir = root / run_id(arm, chem)
    if not X.run_done(rdir, END_STEP):
        raise SystemExit(f"{rdir} missing or incomplete")
    return load_run(rdir).window(a, b)


def smoke_flag():
    p = SMOKE_DIR / "smoke.json"
    if not p.exists():
        return None
    return bool(json.loads(p.read_text()).get("px0_identical"))


def cmd_analyze_pilot(out_dir=None, root=None):
    """README "Pilot": only S_x and z (h_E from E), τ_eff and the loss split, the excited fractions in the core and
    the bulk, steps/s, and G1 for H_x and for the use flux. No ℓ_x, λ_x, P_far, D-arm U_far or O1–O3."""
    root = root or RUNS
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    geo = Y.geometry()
    rng = np.random.Generator(np.random.PCG64(BOOT_SEED))
    per = []
    for c in PILOT:
        D, E = load_reach(c, "D", root), load_reach(c, "E", root)
        r = chem_reach(D, E, geo, rng, pilot_only=True)
        r["chem"] = c
        r["pilot_quantities"] = pilot_quantities(D, E, geo)
        per.append(r)
    g1 = all(r["G1"]["pass_all"] for r in per)
    sm = smoke_flag()
    if not g1 or sm is False:
        gate = {"row": 1, "action": ACTIONS[1]}
    elif all(r["S_x_z"] < NO_SOURCE_Z for r in per):
        gate = {"row": 2, "action": ACTIONS[2]}
    else:
        gate = {"row": None, "action": "run the main set unchanged (README stopping rule)"}
    doc = {"id": "exp-012c", "stage": "pilot", "analysis_git_commit": X.git_commit(), "window_tau_past_start": REACH_WIN,
           "boot": {"seed": BOOT_SEED, "n": N_BOOT, "unit_tau": UNIT_TAU}, "smoke_px0_identical": sm,
           "G1_pass_all_pilots": g1, "gate": gate, "per_chem": per}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(strip(doc), indent=1))
    print(json.dumps(strip({"gate": gate, "G1": g1, "smoke": sm,
                            "per_chem": [{k: r[k] for k in ("chem", "S_x", "S_x_z", "h_E_Hx")} for r in per]}), indent=1))
    return doc


def d0_dir(chem, root=None):
    """Our own D0 (exp-012c flags, snapshots) if done, else the reused exp-010b long D run (README; O2 then n/a)."""
    root = root or RUNS
    own = root / run_id("D0", chem)
    if X.run_done(own, END_STEP):
        return own, "exp-012c rerun"
    if chem in REUSE_D0 and X.run_done(root / REUSE_D0[chem], END_STEP):
        return root / REUSE_D0[chem], "reused exp-010b long D (no snapshots: O2 not available)"
    return None, "missing"


def cmd_analyze(with_extension=False, out_dir=None, root=None, only=None):
    """README "Measurements" with Deviation D2: 400 τ units for reach / P_far / U_far / H_x G1 (R1); G1 decides on
    H_x only (vent uptake and near release, both pilots), the use-flux G1 is descriptive; U_far also with the
    +1e-6 shift (R2); excited-fraction time course (R3). Organisation: 10 paired 200 τ blocks, t(9). `only`: restrict
    the chemistries (dry runs)."""
    root = root or RUNS
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    t_start = time.time()
    pj = out_dir / "pilot-diagnostics.json"
    if not pj.exists():
        pj = EXP_DIR / "pilot-diagnostics.json"
    if not pj.exists():
        raise SystemExit("pilot-diagnostics.json missing: analyze --pilot first (README: commit it before this)")
    chems = list(PILOT) + [c for c in MAIN if X.run_done(root / run_id("D", c), END_STEP)]
    if only is not None:
        chems = [c for c in chems if c in only]
    dropped = [c for c in MAIN if c not in chems]
    if with_extension:
        chems += [c for c in EXTENSION if X.run_done(root / run_id("D", c), END_STEP)]
    sw = strata_and_weights(chems)
    geo = Y.geometry()
    rng = np.random.Generator(np.random.PCG64(BOOT_SEED))
    per = []
    for c in chems:           # the pilots come first: G1 (H_x, 400 τ, README D2) is known before the main set
        D = load_reach(c, "D", root)
        E = load_reach(c, "E", root) if c in PILOT else None
        r = chem_reach(D, E, geo, rng, unit=REACH_UNIT_TAU)
        if E is not None:
            r["G1"]["use_flux"]["decides"] = False          # README D2 R1: descriptive only
            r["G1"]["decides_on"] = "H_x vent uptake and near release (README D2)"
        r.update({"chem": c, "stratum": sw["stratum"][c], "weight": sw["weights"][c],
                  "h_E_source": "E arm" if E is not None else "0 (pilot G1, README D2 R2)",
                  "lambda_x": excess_efold(D, geo)})
        u = r["U_far"]
        u["shifted_sensitivity"] = {"shift": U_SHIFT, "U": u["U"] + U_SHIFT,
                                    "ci95": [x + U_SHIFT for x in u["ci95"]]} if E is None else None
        per.append(r)
    g1_chems = [r for r in per if r["chem"] in PILOT]
    g1 = bool(len(g1_chems) == len(PILOT) and all(r["G1"]["pass"] for r in g1_chems))
    wt = np.array([r["weight"] for r in per])
    det = np.array([r["source_detected"] for r in per])
    ell = np.array([r["ell_x"] for r in per])
    ellb = np.array([r["_ellb"] for r in per])
    med = two_level(ell, ellb, wt, det, rng, stat="median") if det.any() else None
    pooled_U = two_level(np.array([r["U_far"]["U"] for r in per]), np.array([r["U_far"]["_b"] for r in per]),
                         wt, np.ones(len(per), bool), rng, stat="mean")
    shift_vec = np.array([0.0 if r["chem"] in PILOT else U_SHIFT for r in per])   # E-measured U_E: no shift
    pooled_U["shifted_sensitivity"] = {
        "shift_main_only": U_SHIFT, "U": float((wt * (np.array([r["U_far"]["U"] for r in per]) + shift_vec)).sum()
                                             / wt.sum()),
        "ci95": [pooled_U["ci95"][0] + float((wt * shift_vec).sum() / wt.sum()),
                 pooled_U["ci95"][1] + float((wt * shift_vec).sum() / wt.sum())]}
    pooled_P = {k: two_level(np.array([r["P_far"][k]["P_far"] for r in per]),
                             np.array([r["P_far"][k]["_b"] for r in per]), wt, np.ones(len(per), bool), rng, stat="mean")
                for k in ("H", "H_x")}
    # organisation: every chemistry with a D0, whatever the row (README)
    org = {}
    a_full = (START_STEP / 1000.0, END_STEP / 1000.0)
    for c in chems:
        dd, how = d0_dir(c, root)
        if dd is None:
            org[c] = {"available": False, "why": how}
            continue
        Df = load_run(root / run_id("D", c)).window(*a_full)
        D0f = load_run(dd).window(*a_full)
        org[c] = organisation(root / run_id("D", c), dd, Df, D0f, geo)
        org[c]["D0_source"] = how
        if dd.name != REUSE_D0.get(c) and c in REUSE_D0 and X.run_done(root / REUSE_D0[c], END_STEP):
            same = all(sha(dd / "final_state" / f) == sha(root / REUSE_D0[c] / "final_state" / f)
                       for f in ("pos.f64", "bonds.i32"))
            org[c]["D0_rerun_identical_to_exp010b_long"] = same
    # descriptive: v0.2.3 D − E for the pilots from exp-010b's long runs (O1, O3; no snapshots there)
    v023 = {}
    for c in PILOT:
        dD, dE = root / f"exp-010b-long-c{c}-D", root / f"exp-010b-long-c{c}-E"
        if X.run_done(dD, END_STEP) and X.run_done(dE, END_STEP):
            v023[c] = {z: {k: v for k, v in org_profile(load_run(dD).window(*a_full), load_run(dE).window(*a_full),
                                                         geo, z).items()} for z in ("far",)}
    effects = [c for c in chems if org.get(c, {}).get("effect")]
    extended = bool(with_extension and any(c in chems for c in EXTENSION))
    dec = decide(g1, smoke_flag(), [r["S_x_z"] for r in per if r["chem"] in PILOT], med, effects, extended)
    # README D2 R2: the U_far shift cannot change the row (decide() takes no U_far input); stated and checked
    dec_shift = decide(g1, smoke_flag(), [r["S_x_z"] for r in per if r["chem"] in PILOT], med, effects, extended)
    u_shift_check = {"row_as_is": dec["row"], "row_with_shift": dec_shift["row"],
                     "row_changes": dec_shift != dec, "why": "no row condition depends on U_far (decide() has no "
                                                             "U_far input)"}
    xtc = {}
    for c in chems:
        xtc[str(c)] = {"D": excited_timecourse(load_run(root / run_id("D", c)), geo)}
        if c in PILOT:
            xtc[str(c)]["E"] = excited_timecourse(load_run(root / run_id("E", c)), geo)
    doc = {"id": "exp-012c", "analysis_git_commit": X.git_commit(), "chemistries": chems, "dropped_main": dropped,
           "extended": extended, "strata": sw["stratum"], "weights": sw["weights"],
           "deviations_applied": ["D2: R1 400 τ units for reach / P_far / U_far / H_x G1; use-flux G1 descriptive; "
                                  "R2 U_far +1e-6 sensitivity; R3 excited-fraction time course"],
           "U_far_shift_row_check": u_shift_check,
           "excited_fraction_timecourse": xtc,
           "constants": {"ELL_S": ELL_S, "REACH_WIN": REACH_WIN, "LATE_WIN": LATE_WIN, "UNIT_TAU_ORG": UNIT_TAU,
                         "UNIT_TAU_REACH": REACH_UNIT_TAU, "U_SHIFT": U_SHIFT,
                         "BOOT_SEED": BOOT_SEED, "N_BOOT": N_BOOT, "SOURCE_Z": SOURCE_Z, "ORG_DELTA": ORG_DELTA,
                         "ORG_Z": ORG_Z, "G_X": G_X},
           "pilot_G1": g1, "pilot_G1_rule": "H_x vent uptake and near release, both pilots, 400 τ units (README D2 R1)",
           "pilot_G1_z": {str(r["chem"]): {k: r["G1"][k]["z"] for k in ("E_vent_uptake", "E_near_release", "use_flux")}
                          for r in g1_chems},
           "smoke_px0_identical": smoke_flag(),
           "headline": {"median_ell_x": med, "P_far_pooled": pooled_P, "U_far_pooled": pooled_U,
                        "undetected_sources": [r["chem"] for r in per if not r["source_detected"]],
                        "organisation_effects": effects},
           "decision": dec, "per_chem": per, "organisation": {str(k): v for k, v in org.items()},
           "descriptive": {"v023_D_minus_E_pilots": {str(k): v for k, v in v023.items()}},
           "seconds": round(time.time() - t_start, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(strip(doc), indent=1, default=float))
    try:
        plots(strip(doc), geo, out_dir / "media")
    except Exception as e:     # not a decision input
        print(f"plots failed: {e}")
    try:
        plot_xtc(xtc, out_dir / "media")
    except Exception as e:     # not a decision input
        print(f"excited time-course plot failed: {e}")
    print(json.dumps(strip({"decision": dec, "headline": doc["headline"]}), indent=1, default=float))
    return doc


def excited_timecourse(R, geo, step=XTC_TAU):
    """README D2 R3: excited fraction (all types) over the whole run in 200 τ steps, overall and bulk (d > 15 σ)."""
    ids = np.floor((R.t0 - R.t0[0]) / step + 1e-9).astype(int)
    out = {"t_past_start": [float(u * step) for u in range(ids.max() + 1)]}
    for zone, b in (("all", np.arange(len(geo["d"]))), ("bulk", geo["bulk"])):
        et = to_units((R.exc[:, :, b].sum((1, 2))) * R.tau, ids)
        at = to_units((R.At[:, :, b].sum((1, 2))) * R.tau, ids)
        out[zone] = (et / at).tolist()
    return out


def plot_xtc(xtc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
    for ax, zone in zip(axs, ("all", "bulk")):
        for c, v in xtc.items():
            for arm, ls in (("D", "-"), ("E", "--")):
                if arm in v:
                    ax.plot(v[arm]["t_past_start"], v[arm][zone], ls, lw=0.9, label=f"c{c} {arm}")
        ax.set_yscale("log")
        ax.set_xlabel("τ past the start (200 τ steps)")
        ax.set_ylabel("excited fraction")
        ax.set_title("all space" if zone == "all" else "bulk (d > 15 σ)", fontsize=9)
        ax.legend(fontsize=6, ncol=2)
    fig.tight_layout()
    fig.savefig(media / "excited_timecourse.png", dpi=120)
    plt.close(fig)


def plots(doc, geo, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    ks = geo["ks"]
    d = geo["d"][ks]
    per = doc["per_chem"]
    n = len(per)
    cols = 4
    rows = (n + cols - 1) // cols
    fig, axs = plt.subplots(rows, cols, figsize=(3.2 * cols, 2.6 * rows), squeeze=False)
    for ax, r in zip(axs.ravel(), per):
        ax.plot(d, r["profile"], "k.", ms=2)
        if r["ell_x"] > 0:
            i = int(np.argmin(abs(X.ELL_GRID - r["ell_x"])))
            ax.plot(d, r["amp"] * geo["G"][i], "r-", lw=1)
        ax.axvline(ELL_S, color="0.5", ls="--", lw=0.8)
        ax.axhline(0, color="0.5", lw=0.5)
        ax.set_title(f"c{r['chem']}: ℓ_x {r['ell_x']:.1f} [{r['ell_x_ci95'][0]:.1f}, {r['ell_x_ci95'][1]:.1f}] "
                     f"z {r['S_x_z']:.1f}", fontsize=7)
        ax.tick_params(labelsize=6)
    for ax in axs.ravel()[n:]:
        ax.axis("off")
    fig.supxlabel("d = r − r_e (σ)", fontsize=8)
    fig.supylabel("H_x release per σ² per τ / S_x", fontsize=8)
    fig.tight_layout()
    fig.savefig(media / "release_hx.png", dpi=120)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 3.2))
    for k, r in enumerate(per):
        lo, hi = r["ell_x_ci95"]
        ax.errorbar(k, r["ell_x"], yerr=[[r["ell_x"] - lo], [hi - r["ell_x"]]], fmt="o" if r["source_detected"] else "x",
                    color="k" if r["source_detected"] else "0.6", ms=4, capsize=2)
    m = doc["headline"]["median_ell_x"]
    if m:
        ax.axhspan(*m["ci95"], color="tab:red", alpha=0.15)
        ax.axhline(m["point"], color="tab:red", lw=1, label=f"weighted median {m['point']:.2f} σ")
    ax.axhline(ELL_S, color="0.4", ls="--", lw=0.8, label="ℓ_S")
    ax.set_xticks(range(len(per)), [str(r["chem"]) for r in per], fontsize=7)
    ax.set_ylabel("ℓ_x (σ)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "ell_x.png", dpi=120)
    plt.close(fig)
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
    org = doc["organisation"]
    for ax, mname in zip(axs, ORG_METRICS):
        xs, ys, zs = [], [], []
        for k, c in enumerate(doc["chemistries"]):
            o = org.get(str(c), {})
            v = o.get("far", {}).get(mname, {})
            if v.get("delta") is None or not v.get("available", True):
                continue
            xs.append(k)
            ys.append(v["delta"])
            zs.append(v["z"])
        ax.bar(xs, ys, color=["tab:red" if abs(z) >= ORG_Z else "0.6" for z in zs])
        for x_, y_, z_ in zip(xs, ys, zs):
            ax.text(x_, y_, f"z {z_:.1f}", fontsize=6, ha="center", va="bottom")
        ax.axhline(ORG_DELTA, color="0.4", ls="--", lw=0.7)
        ax.axhline(-ORG_DELTA, color="0.4", ls="--", lw=0.7)
        ax.set_xticks(range(len(doc["chemistries"])), [str(c) for c in doc["chemistries"]], fontsize=6)
        ax.set_title(f"{mname} far: Δ (D vs D0)", fontsize=8)
    fig.tight_layout()
    fig.savefig(media / "organisation.png", dpi=120)
    plt.close(fig)


# ============================================================================ README Deviation D1: G1 debug (placebo)
D1_OFFSETS = {"p1": (0.25, 0.0), "p2": (0.0, 0.25), "p3": (0.25, 0.25)}   # vent lattice translation, units of L
D1_CHEM = 1109
D1_SMOKE_STEPS = 20_000
D1_BLOCKS = (100.0, 200.0, 400.0)
D1_RMS_MAX = 1.6
D1_OUTLIER = 3.0
D1_DIR = RUNS / "exp-012c-debug-d1"


def build_translated(off_key, chem=D1_CHEM):
    """E-arm export with the vent lattice translated by (dx, dy)·L; nothing else differs (asserted)."""
    src = export_dir("E", chem)
    out = EXPORTS / f"E-c{chem}-{off_key}"
    meta = json.loads((src / "meta.json").read_text())
    L = meta["l"]
    fx, fy = D1_OFFSETS[off_key]
    sh = lambda v, f: float((v + f * L) % L) if f else v      # untranslated coordinates stay byte-identical
    m = dict(meta)
    m["vents_cfg"] = [{**v, "x": sh(v["x"], fx), "y": sh(v["y"], fy)} for v in meta["vents_cfg"]]
    m["vents"] = [[sh(v[0], fx), sh(v[1], fy), v[2], v[3]] for v in meta["vents"]]
    m["vent_translation_L"] = [fx, fy]
    changed = sorted(k for k in set(m) | set(meta) if m.get(k) != meta.get(k))
    assert set(changed) <= {"vents_cfg", "vents", "vent_translation_L"}, changed
    assert all(v["T"] == 1.0 for v in m["vents_cfg"])
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    for f in ("pos.f64", "types.i32", "bonds.i32", "events.json", "e.i8"):
        shutil.copyfile(src / f, tmp / f)
    (tmp / "meta.json").write_text(json.dumps(m, indent=1))
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    # region sets: the translated vent discs (r < r_e) are disjoint from the original and from each other
    return {"dir": str(out), "vents": m["vents"]}


def d1_plan():
    return [{"id": f"{run_id('E', D1_CHEM)}-{k}", "arm": "E", "chem": D1_CHEM, "set": "debug-d1", "steps": RUN_STEPS,
             "state": str(EXPORTS / f"E-c{D1_CHEM}-{k}"), "snapshots": False} for k in D1_OFFSETS]


def final_hashes(rdir):
    fs = pathlib.Path(rdir) / "final_state"
    ev = json.loads((fs / "events.json").read_text())
    out = {"pos": sha(fs / "pos.f64"), "bonds": sha(fs / "bonds.i32"),
           "totals": {k: ev["totals"][k] for k in ("form", "break", "swap")},
           "x_totals": (ev.get("excitation") or {}).get("totals")}
    if (fs / "e.i8").exists():
        out["e"] = sha(fs / "e.i8")
    return out


def d1_code_check():
    """(a) 20 τ of 1109-E, untranslated and with each translated lattice: identical final state and counters."""
    D1_DIR.mkdir(parents=True, exist_ok=True)
    rep = {"steps": D1_SMOKE_STEPS, "runs": {}}
    variants = [("p0", export_dir("E", D1_CHEM))] + [(k, EXPORTS / f"E-c{D1_CHEM}-{k}") for k in D1_OFFSETS]
    for k, state in variants:
        rid = f"a-{k}"
        shutil.rmtree(D1_DIR / rid, ignore_errors=True)
        r = {"state": str(state), "snapshots": False, "id": rid}
        with open(D1_DIR / f"{rid}.log", "w") as lf:
            rc = subprocess.call(engine_cmd(r, out=D1_DIR, steps=D1_SMOKE_STEPS), stdout=lf, stderr=subprocess.STDOUT)
        rep["runs"][k] = {"rc": rc, **(final_hashes(D1_DIR / rid) if rc == 0 else {})}
        cfg = json.loads((D1_DIR / rid / "config.json").read_text()) if rc == 0 else {}
        rep["runs"][k]["vents"] = [[v["x"], v["y"], v["T"]] for v in cfg.get("vents", [])]
    ref = rep["runs"]["p0"]
    keys = ("pos", "bonds", "totals", "x_totals", "e")
    rep["identical"] = all(v.get("rc") == 0 and all(v.get(x) == ref.get(x) for x in keys) for v in rep["runs"].values())
    # the histograms must differ (they bin around different regions): otherwise the translation did not take effect
    hs = {k: (D1_DIR / f"a-{k}" / "rxn_hist.jsonl").read_text().splitlines()[-1] for k in rep["runs"]}
    rep["histograms_differ_from_p0"] = {k: hs[k] != hs["p0"] for k in D1_OFFSETS}
    rep["engine_T_of_x"] = ("engine/ark-engine/src/shaders/engine.wgsl temp_class(): `var T = P.t0;` then per vent "
                            "`let c = (tables[o + 3u] - P.t0) * smoothstep_q(q); T = T + c;` — with T_v = T0 = 1.0 "
                            "(both exact in f32) c = 0.0 · s = 0 for every s ∈ [0, 1], so T = 1.0 exactly everywhere; "
                            "the bath class is 0 everywhere (|T − T0| > hot_thr is false)")
    (D1_DIR / "code_check.json").write_text(json.dumps(rep, indent=1))
    return rep


def g1_stats(D, E, geo, unit, seed=BOOT_SEED):
    """The pilot's three G1 statistics for one D/E pair with a fresh PCG64(seed) stream (the pilot's 1109 stream:
    1109 was the first chemistry it analysed) and `unit` τ blocks."""
    rng = np.random.Generator(np.random.PCG64(seed))
    r = chem_reach(D, E, geo, rng, pilot_only=True, unit=unit)
    g = r["G1"]
    return {"S_x": r["S_x"], "S_x_z": r["S_x_z"], "n_units": r["n_units"],
            **{k: {kk: g[k][kk] for kk in ("z", "pass") if kk in g[k]} | {"relative": g[k].get("relative_to_S_x", g[k].get("relative")),
                                                                       "point": g[k].get("point_kT_per_tau", g[k].get("U_E_far_per_atom_tau"))}
               for k in ("E_vent_uptake", "E_near_release", "use_flux")},
            "pass_all": bool(g["pass_all"])}


def cmd_debug_d1(step, jobs=3):
    if step == "build":
        out = {k: build_translated(k) for k in D1_OFFSETS}
        print(json.dumps(out, indent=1))
        return True
    if step == "code-check":
        rep = d1_code_check()
        print(json.dumps(rep, indent=1))
        return rep["identical"]
    if step == "run":
        if not json.loads((D1_DIR / "code_check.json").read_text())["identical"]:
            raise SystemExit("(a) failed: the placebo is not launched (README D1)")
        LOG_ROOT.mkdir(parents=True, exist_ok=True)

        def log(msg):
            print(msg, flush=True)
            with open(LOG_ROOT / "debug-d1.log", "a") as f:
                f.write(msg + "\n")
        log(f"[{X.now_iso()}] exp-012c debug-d1 placebo: {len(d1_plan())} runs, {jobs} jobs")
        return X.run_jobs(d1_plan(), jobs, engine_cmd, is_done, LOG_ROOT, RUNS / "exp-012c-debug-d1-runner.json",
                          "exp-012c", "debug-d1", log=log)
    if step == "analyze":
        return d1_analyze()
    raise SystemExit(step)


def d1_analyze(out_dir=None, root=None):
    """(b) placebo z-values and hashes, (c) block sensitivity, and D1's reading rules → debug-d1.json."""
    root = root or RUNS
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    geo = Y.geometry()
    code = json.loads((D1_DIR / "code_check.json").read_text())
    D = load_reach(D1_CHEM, "D", root)
    E = load_reach(D1_CHEM, "E", root)
    doc = {"id": "exp-012c", "analysis": "Deviation D1 (README): G1 debug", "analysis_git_commit": X.git_commit(),
           "a_code_check": {"identical": code["identical"], "runs": code["runs"],
                            "histograms_differ_from_p0": code["histograms_differ_from_p0"],
                            "engine_T_of_x": code["engine_T_of_x"]}}
    orig = g1_stats(D, E, geo, UNIT_TAU)
    doc["original_200tau"] = orig
    # (c) block sensitivity: 1109 with 100 τ and 400 τ blocks (and both pilots' full G1 with 400 τ for the rule)
    doc["c_block_sensitivity_1109"] = {f"{int(u)}tau": g1_stats(D, E, geo, u) for u in D1_BLOCKS}
    g400 = {}
    for c in PILOT:
        g400[str(c)] = g1_stats(load_reach(c, "D", root), load_reach(c, "E", root), geo, 400.0)
    doc["G1_400tau_both_pilots"] = {"per_chem": g400, "pass": all(v["pass_all"] for v in g400.values())}
    # (b) placebo
    ref = final_hashes(root / run_id("E", D1_CHEM))
    pl = {}
    for r in d1_plan():
        rdir = root / r["id"]
        if not X.run_done(rdir, END_STEP):
            pl[r["id"]] = {"done": False}
            continue
        h = final_hashes(rdir)
        Ep = load_run(rdir).window(*win_abs(REACH_WIN))
        pl[r["id"]] = {"done": True, "final_state_identical_to_E": all(h.get(k) == ref.get(k) for k in ref),
                       "G1_200tau": g1_stats(D, Ep, geo, UNIT_TAU)}
    doc["b_placebo"] = pl
    done = [v for v in pl.values() if v["done"]]
    zs = [v["G1_200tau"][k]["z"] for v in done for k in ("E_vent_uptake", "E_near_release", "use_flux")]
    rms = float(np.sqrt(np.mean(np.square(zs)))) if zs else None
    doc["placebo_z"] = zs
    doc["placebo_rms_z"] = rms
    doc["placebo_complete"] = len(done) == len(pl)
    # reading (README D1, fixed before computing)
    if doc["placebo_complete"]:
        z0 = orig["E_vent_uptake"]["z"]
        hashes_ok = all(v["final_state_identical_to_E"] for v in done)
        bug = (not code["identical"]) or (not hashes_ok) or abs(z0) > D1_OUTLIER * rms
        if bug:
            reading = {"case": "bug", "action": "engine debugging; no main set",
                       "why": {"a_identical": code["identical"], "placebo_hashes_identical": hashes_ok,
                               "abs_z_uptake": abs(z0), "3x_rms": D1_OUTLIER * rms}}
        elif rms > D1_RMS_MAX:
            reading = {"case": "miscalibrated SE", "action": "all exp-012c inference uses 400 τ blocks; G1 re-evaluated "
                       "once with them and decides", "G1_400tau_pass": doc["G1_400tau_both_pilots"]["pass"]}
        else:
            reading = {"case": "chance", "action": "G1 treated as passed; the main set runs after an Ember review of D1"}
        reading.update({"placebo_rms_z": rms, "threshold_rms": D1_RMS_MAX, "abs_z_uptake_original": abs(z0),
                        "outlier_threshold": D1_OUTLIER * rms})
        doc["reading"] = reading
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "debug-d1.json").write_text(json.dumps(strip(doc), indent=1, default=float))
    print(json.dumps(strip(doc), indent=1, default=float))
    return doc


# ============================================================================ smoke / throughput (GPU)
def cmd_smoke(steps=20_000):
    """README precondition: a 20 τ v0.3 run at p_x = 0 from exp-003-c1015-D (law on, override p_x = 0) hashes
    identically (positions, bonds, Form/Break/Swap totals) to a v0.2.3 run of the same length from the same state;
    a 20 τ law-on run from the same state completes; steps/s; histogram / xpair / ledger checks."""
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    for arm in ("px0", "D"):
        if not (export_dir(arm, 1015) / "meta.json").exists():
            raise SystemExit("exports missing: run `build` first")
    variants = [("v023", {"state": str(src_state(1015, "D")), "snapshots": False}),
                ("v03_px0", {"state": str(export_dir("px0", 1015)), "snapshots": False}),
                ("v03_law_on", {"state": str(export_dir("D", 1015)), "snapshots": True})]
    rep = {"steps": steps, "variants": {}}
    for name, r in variants:
        rid = f"smoke-{name}"
        shutil.rmtree(SMOKE_DIR / rid, ignore_errors=True)
        cmd = engine_cmd({**r, "id": rid, "steps": steps}, out=SMOKE_DIR)
        t0 = time.time()
        with open(SMOKE_DIR / f"{rid}.log", "w") as lf:
            rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
        wall = time.time() - t0
        fs = SMOKE_DIR / rid / "final_state"
        if rc != 0:
            rep["variants"][name] = {"rc": rc}
            continue
        ev = json.loads((fs / "events.json").read_text())
        pr = json.loads((SMOKE_DIR / rid / "progress.json").read_text())
        cfg = json.loads((SMOKE_DIR / rid / "config.json").read_text())
        rep["variants"][name] = {"rc": rc, "wall_s": round(wall, 2), "engine_steps_per_s": pr.get("steps_per_sec"),
                                 "sha256_pos": sha(fs / "pos.f64"), "sha256_bonds": sha(fs / "bonds.i32"),
                                 "totals": {k: ev["totals"][k] for k in ("form", "break", "swap")},
                                 "x_totals": (ev.get("excitation") or {}).get("totals"),
                                 "law": (cfg.get("excitation") or {}).get("on"),
                                 "p_x": (cfg.get("excitation") or {}).get("p_x_effective"),
                                 "Estar": (cfg.get("excitation") or {}).get("Estar"),
                                 "ledger_error": pr.get("latest", {}).get("ledger_error")}
    v = rep["variants"]
    ok_runs = all(x.get("rc") == 0 for x in v.values())
    rep["px0_identical"] = bool(ok_runs and all(v["v03_px0"][k] == v["v023"][k]
                                                for k in ("sha256_pos", "sha256_bonds", "totals")))
    checks = {}
    if ok_runs:
        checks["p_x = 0 run has the law on with p_x 0"] = bool(v["v03_px0"]["law"]) and v["v03_px0"]["p_x"] == 0.0
        checks["law-on run: law on, p_x = 0.1, G_x 10, E* = the export's"] = bool(v["v03_law_on"]["law"]) and \
            abs(v["v03_law_on"]["p_x"] - 0.1) < 1e-15 and \
            v["v03_law_on"]["Estar"] == json.loads((export_dir("D", 1015) / "meta.json").read_text())["Estar"]
        checks["law-on run differs from v0.2.3 (the law acts)"] = v["v03_law_on"]["sha256_pos"] != v["v023"]["sha256_pos"]
        R = load_run(SMOKE_DIR / "smoke-v03_law_on")
        lines = [json.loads(s) for s in (SMOKE_DIR / "smoke-v03_law_on" / "rxn_hist.jsonl").read_text().splitlines()]
        K = R.info["K"]
        xp = np.array(lines[-1]["xpair"], np.int64).reshape(2, K * K, -1).sum((1, 2))
        xtot = v["v03_law_on"]["x_totals"] or {}
        checks["Σ xpair = coupled Form / Break counters (> 0)"] = bool(xtot) and xtot["xform"] > 0 and \
            [int(x) for x in xp] == [xtot["xform"], xtot["xbreak"]]
        checks["xcnt totals = events.json excitation totals"] = [int(x) for x in R.xc.sum((0, 2))] == \
            [xtot.get("flip_up"), xtot.get("flip_down"), xtot.get("xform"), xtot.get("xbreak")]
        px0 = v["v03_px0"]["x_totals"] or {}
        checks["p_x = 0 run: no flips, no coupled moves"] = bool(px0) and all(px0.get(k, 0) == 0 for k in
                                                                         ("flip_up", "flip_down", "xform", "xbreak"))
        checks["profile exc present, K types"] = R.exc is not None and R.exc.shape[1] == K
        checks["H_x + H_b = H exactly"] = float(np.abs(R.Hx + R.Hb - R.H).max()) == 0.0
        checks["ledger error 0 (all three)"] = all(abs(x.get("ledger_error") or 0) < 1e-9 for x in v.values())
        snaps = sorted((SMOKE_DIR / "smoke-v03_law_on" / "snapshots").glob("pos_*.f32"))
        checks["snapshots written every 20 τ"] = len(snaps) >= 1
        if snaps:
            st = int(snaps[-1].stem.split("_")[1])
            pos = np.fromfile(snaps[-1], "<f4").astype(np.float64).reshape(-1, 2)
            bonds = np.fromfile(SMOKE_DIR / "smoke-v03_law_on" / "snapshots" / f"bonds_{st}.i32", "<i4").reshape(-1, 4)
            o = o2_snapshot(pos, bonds, R.info["L"], R.info["vents"])
            rep["o2_last_snapshot"] = o
            ii, kk = np.nonzero(bonds >= 0)
            jj = bonds[ii, kk]
            checks["last snapshot: bonds symmetric"] = bool(np.all((bonds[jj] == ii[:, None]).any(1)))
            fsb = np.fromfile(SMOKE_DIR / "smoke-v03_law_on" / "final_state" / "bonds.i32", "<i4").reshape(-1, 4)
            if st == START_STEP + steps:
                checks["last snapshot = final state bonds"] = bool(np.array_equal(np.sort(bonds, 1), np.sort(fsb, 1)))
            rep["snapshot_n_bonds"] = int(len(ii) // 2)
    rep["checks"] = checks
    rep["pass"] = bool(rep["px0_identical"] and all(checks.values()))
    (SMOKE_DIR / "smoke.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))
    return rep["pass"]


def cmd_throughput(chems=(1015, 1088, 1109, 1111), steps=150_000):
    """4 concurrent law-on D runs (Track B) → steps/s per process and aggregate, and the projected budget."""
    TPUT_DIR.mkdir(parents=True, exist_ok=True)
    procs = []
    t0 = time.time()
    for c in chems:
        if not (export_dir("D", c) / "meta.json").exists():
            raise SystemExit(f"export D-c{c} missing: build first")
        rid = f"tput-c{c}"
        shutil.rmtree(TPUT_DIR / rid, ignore_errors=True)
        r = {"state": str(export_dir("D", c)), "snapshots": True, "id": rid}
        lf = open(TPUT_DIR / f"{rid}.log", "w")
        procs.append((c, rid, subprocess.Popen(engine_cmd(r, out=TPUT_DIR, steps=steps), stdout=lf,
                                               stderr=subprocess.STDOUT), lf))
    res = {}
    for c, rid, p, lf in procs:
        rc = p.wait()
        lf.close()
        pr = json.loads((TPUT_DIR / rid / "progress.json").read_text()) if (TPUT_DIR / rid / "progress.json").exists() else {}
        res[c] = {"rc": rc, "engine_steps_per_s": pr.get("steps_per_sec")}
    wall = time.time() - t0
    rates = [v["engine_steps_per_s"] for v in res.values() if v["engine_steps_per_s"]]
    agg = sum(rates)
    per_job = agg / len(rates) if rates else float("nan")
    rep = {"steps_each": steps, "wall_s": round(wall, 1), "per_chem": res, "aggregate_steps_per_s": agg,
           "aggregate_from_wall": len(chems) * steps / wall}
    # projection at 4 jobs: pilot = 4 law-on + 2 law-off (D0 rerun); main = 6 law-on + 6 law-off. Law-off at the
    # same per-job rate is conservative (exp-012b: no throughput change from the law).
    for name, n in (("pilot", 6), ("main", 12), ("extension", 4), ("total_planned", 18)):
        rep[f"projected_hours_{name}"] = n * RUN_STEPS / agg / 3600 * (4 / min(4, n) if n < 4 else 1.0) if agg else None
    rep["main_over_5h"] = bool(rep["projected_hours_main"] and rep["projected_hours_main"] > MAIN_BUDGET_H)
    (TPUT_DIR / "throughput.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))
    return rep


# ============================================================================ selftest (CPU, synthetic)
def cmd_selftest(quick=False):
    t_start = time.time()
    res = []

    def check(name, ok, info=""):
        res.append((name, bool(ok)))
        print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}", flush=True)

    geo = Y.geometry()
    L = X.box_L()
    nd = len(geo["d"])
    area = geo["area"]
    # --- statistics helpers
    check("t(9) → z: t = 3.2498 (p = 0.01) gives z = 2.5758; t = 2.2622 (p = 0.05) gives 1.9600",
          abs(z_equiv(3.249835542, 9) - 2.5758293) < 1e-5 and abs(z_equiv(2.262157163, 9) - 1.959964) < 1e-5,
          f"{z_equiv(3.249835542, 9):.6f} {z_equiv(2.262157163, 9):.6f}")
    tt = np.linspace(0, 6.0, 600_001)
    pdf = math.exp(math.lgamma(5.0) - math.lgamma(4.5)) / math.sqrt(9 * math.pi) * (1 + tt ** 2 / 9) ** -5.0
    p_num = 1 - 2 * float(((pdf[1:] + pdf[:-1]) / 2 * np.diff(tt)).sum())
    check("t(9) two-sided p at t = 6 equals direct numerical integration of the t(9) density",
          abs(t_sf2(6.0, 9) - p_num) < 1e-9, f"{t_sf2(6.0, 9):.6e} vs {p_num:.6e}; z {z_equiv(6.0, 9):.3f}")
    ids = unit_ids(700 + 1000 + 25.0 * np.arange(132), 1700.0)
    check("reach window [1000, 4300] τ → 17 units of 200 τ, the last one 100 τ",
          ids.max() + 1 == 17 and np.bincount(ids).tolist() == [8] * 16 + [4], str(np.bincount(ids).tolist()))
    ids = unit_ids(700 + 1000 + 25.0 * np.arange(132), 1700.0, REACH_UNIT_TAU)
    check("README D2 R1: reach window → 9 units of 400 τ, the last one 100 τ",
          np.bincount(ids).tolist() == [16] * 8 + [4], str(np.bincount(ids).tolist()))
    ids = unit_ids(3000 + 25.0 * np.arange(80), 3000.0)
    check("late window [2300, 4300] τ → 10 units of 8 blocks; 100 late snapshots, 10 per unit",
          np.bincount(ids).tolist() == [8] * 10 and len(late_snapshot_steps()) == 100
          and np.bincount(unit_ids(np.array(late_snapshot_steps()) / 1000.0 - 0.02, 3000.0)).tolist() == [10] * 10)
    # --- stratum weights
    sw, errs = check_selection()
    w = sw["weights"]
    check("strata as README (gas 1109, 1111; T1 1024, 1042; T2 1015, 1044; T3 1088, 1062); weights 0.05 / 0.15; Σ 1",
          not errs and all(abs(w[c] - 0.05) < 1e-12 for c in (1109, 1111))
          and all(abs(w[c] - 0.15) < 1e-12 for c in (1024, 1042, 1015, 1044, 1088, 1062))
          and abs(sum(w.values()) - 1) < 1e-12, f"{errs}")
    w2 = strata_and_weights([c for c in PILOT + MAIN if c != 1042])["weights"]
    check("drop rule: without 1042, T1's 1024 weighs 0.30 (formula recomputed); Σ 1",
          abs(w2[1024] - 0.30) < 1e-12 and abs(sum(w2.values()) - 1) < 1e-12, f"{w2[1024]}")
    # --- reach fit on a multi-type H_x (in memory) + two-level median
    rng = np.random.Generator(np.random.PCG64(1))
    nb = 132
    t0 = 1700.0 + 25.0 * np.arange(nb)

    def synth_run(ell, S, ntype=4, noise=0.25, h=0.0, rng=rng):
        """H_x as a sum of per-type parts with one release shape: source S inside r_e, release a·g(r; ℓ); h: a
        uniform per-atom drift (present in D and E alike; removed by h_E when E exists)."""
        Hx_tot, Afull = Y.synth_H(ell, S, rng, area, L, nb, noise=noise, h=h)
        parts = rng.dirichlet(np.ones(ntype), size=1)[0]
        Hx = sum(p * Hx_tot for p in parts)
        A = Afull
        At = np.stack([A * f for f in np.full(ntype, 1.0 / ntype)], 1)
        return Run(H=Hx + 0.0, Hx=Hx, Hb=np.zeros_like(Hx), xc=np.zeros((nb, 4, nd)),
                   xp=np.zeros((nb, 2, ntype * ntype, nd)), exc=np.zeros((nb, ntype, nd)), At=At,
                   deg=np.zeros((nb, ntype, nd)), ebond=np.zeros((nb, ntype, nd)), A=A, tau=np.full(nb, 25.0), t0=t0,
                   info={"Estar": [5.0] * ntype})
    true = {"a": 3.0, "b": 8.0, "c": 12.0}
    cov = 0
    nrep = 3 if quick else 8
    for k in range(nrep):
        for nm, ell in true.items():
            r = chem_reach(synth_run(ell, 1.5), None, geo, rng, nboot=1000)
            cov += r["ell_x_ci95"][0] <= ell <= r["ell_x_ci95"][1]
    check(f"multi-type H_x reach (main: h_E = 0): 95% CI covers the injected ℓ (3, 8, 12 σ) in ≥ 80% of {3 * nrep}",
          cov >= 0.8 * 3 * nrep, f"{cov}/{3 * nrep}")
    cov = 0
    for k in range(nrep):
        for nm, ell in true.items():
            r = chem_reach(synth_run(ell, 1.5, h=3e-4), synth_run(ell, 0.0, h=3e-4), geo, rng, nboot=1000)
            cov += r["ell_x_ci95"][0] <= ell <= r["ell_x_ci95"][1]
    check(f"multi-type H_x reach (pilot: drift h removed by E's h_E): CI covers ℓ in ≥ 80% of {3 * nrep}",
          cov >= 0.8 * 3 * nrep, f"{cov}/{3 * nrep}")
    pts = np.array([3.0, 8.0, 12.0, 6.0])
    wts = np.array([0.05, 0.15, 0.15, 0.65])
    check("weighted median (lower, cumulative ≥ 1/2): [3, 8, 12, 6] with weights [.05, .15, .15, .65] → 6; "
          "excluding the undetected 6 → 8",
          wmedian_rows(pts[None], wts[None])[0] == 6.0
          and wmedian_rows(pts[None], (wts * np.array([1, 1, 1, 0]))[None])[0] == 8.0)
    boot = pts[:, None] + rng.normal(0, 0.3, (4, 2000))
    tl = two_level(pts, boot, wts, np.array([True, True, True, False]), rng, nboot=2000)
    check("two-level bootstrap: point 8, CI within [3, 12] and contains 8, unstratified chemistry resampling",
          tl["point"] == 8.0 and 3 - 1 <= tl["ci95"][0] <= 8 <= tl["ci95"][1] <= 12 + 1, str(tl))
    # --- loader round trip on disk: K = 4, H = plain + coupled B part + H_x; H_x = injected Σ E*·Δe
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        rd = pathlib.Path(td) / "run"
        inj = write_synth_dir(rd, np.random.Generator(np.random.PCG64(7)))
        R = load_run(rd)
        e1 = float(np.abs(R.Hx - inj["Hx"]).max())
        e2 = float(np.abs(R.H - (inj["plain"] + inj["bond_c"] + inj["Hx"])).max())
        e3 = float(np.abs(R.Hx + R.Hb - R.H).max())
        check("loader (K = 4, disk): H_x = injected Σ E*·Δe; H = plain + coupled B + H_x; H_x + H_b = H exactly",
              e1 < 1e-9 and e2 < 1e-9 and e3 == 0.0, f"{e1:.1e} {e2:.1e} {e3:.1e}")
        check("loader: xpair [b, 2, K², bin] and exc [b, K, bin] read exactly",
              np.array_equal(R.xp, inj["xp"]) and np.allclose(R.exc, inj["exc"]))
    # --- use flux: injected net all-pairs flux in the far zone, per atom per τ
    far = geo["d"] >= ELL_S - 1e-9

    def uf_run(net_rate, noise, rng, K=3):
        xp = np.zeros((nb, 2, K * K, nd))
        A = np.full((nb, nd), 100.0)
        at = A * 25.0
        base = rng.poisson(40.0, (nb, nd)) if noise else np.full((nb, nd), 40.0)
        extra = (rng.poisson(net_rate * at) if noise else net_rate * at) * far
        xp[:, 0, 1] = base + extra * 0.7
        xp[:, 0, 4] = extra * 0.3
        xp[:, 1, 1] = rng.poisson(40.0, (nb, nd)) if noise else 40.0
        r = synth_run(5.0, 1.5, ntype=K, rng=rng)
        r.xp, r.A = xp, A
        return r
    u0 = chem_reach(uf_run(1e-3, False, rng), uf_run(0.0, False, rng), geo, rng, nboot=500)
    check("use flux (deterministic): all-pairs U_far = 1e-3 exactly; E arm 0",
          abs(u0["U_far"]["U"] - 1e-3) < 1e-15 and u0["U_far"]["U_E"] == 0, f"{u0['U_far']['U']:.3e}")
    cv = 0
    nrep = 6 if quick else 20
    for _ in range(nrep):
        u = chem_reach(uf_run(1e-3, True, rng), None, geo, rng, nboot=1000)
        cv += u["U_far"]["ci95"][0] <= 1e-3 <= u["U_far"]["ci95"][1]
    check(f"use flux (Poisson): CI covers 1e-3 in ≥ 80% of {nrep}", cv >= 0.8 * nrep, f"{cv}/{nrep}")
    # --- G1 on a null E (H_x and use flux)
    npass = 0
    nrep = 6 if quick else 20
    for _ in range(nrep):
        D = synth_run(5.0, 10.0)
        E = synth_run(5.0, 0.0)
        D.xp = uf_run(0.0, True, rng).xp
        E.xp = uf_run(0.0, True, rng).xp
        g = chem_reach(D, E, geo, rng, nboot=1000, pilot_only=True)["G1"]
        npass += g["pass_all"]
    check(f"G1 null (E without source or flux): passes in ≥ {int(0.85 * nrep)}/{nrep}", npass >= 0.85 * nrep,
          f"{npass}/{nrep}")
    D = synth_run(5.0, 10.0)
    E = synth_run(5.0, 0.0)
    D.xp = uf_run(0.0, True, rng).xp
    E.xp = uf_run(3e-3, True, rng).xp
    g = chem_reach(D, E, geo, rng, nboot=1000, unit=REACH_UNIT_TAU)["G1"]
    check("README D2: G1 decides on H_x only — an E use flux fails its (descriptive) test, G1 still passes (400 τ)",
          g["pass"] and not g["use_flux"]["pass"], f"use-flux z {g['use_flux']['z']:.1f}")
    npass = 0
    for _ in range(nrep):
        D = synth_run(5.0, 10.0)
        E = synth_run(5.0, 0.0)
        D.xp = uf_run(0.0, True, rng).xp
        E.xp = uf_run(0.0, True, rng).xp
        npass += chem_reach(D, E, geo, rng, nboot=1000, pilot_only=True, unit=REACH_UNIT_TAU)["G1"]["pass"]
    check(f"H_x G1 null with 400 τ units (9): passes in ≥ {int(0.85 * nrep)}/{nrep}", npass >= 0.85 * nrep,
          f"{npass}/{nrep}")
    D = synth_run(5.0, 10.0)
    E = synth_run(5.0, 4.0)
    D.xp = uf_run(0.0, True, rng).xp
    E.xp = uf_run(0.0, True, rng).xp
    check("G1 fails when E carries a vent uptake of 40% of S_x", not chem_reach(D, E, geo, rng, nboot=1000,
                                                                              pilot_only=True)["G1"]["pass"])
    # --- organisation: paired t(9)
    rng2 = np.random.Generator(np.random.PCG64(3))

    def org_pair(effect, sd=0.01, n=10, drift=0.02):
        base = 0.8 * (1 + drift * rng2.standard_normal(n))       # shared (CRN) block-to-block variation
        d0 = base * (1 + sd * rng2.standard_normal(n))
        dD = base * (1 + effect) * (1 + sd * rng2.standard_normal(n))
        return paired_t(dD, d0)
    nrep = 500 if quick else 4000
    fp = sum(org_pair(0.0)["effect"] for _ in range(nrep))
    zfp = sum(abs(org_pair(0.0)["z"]) >= ORG_Z for _ in range(nrep))
    pw = sum(org_pair(0.06)["effect"] for _ in range(200))
    check(f"organisation, 0 effect: |z| ≥ 3.5 in {zfp}/{nrep} (t(9) calibrated: expect 4.65e-4); effect flag 0",
          fp == 0 and zfp <= max(3, 3 * 4.65e-4 * nrep), f"flags {fp}, |z| ≥ 3.5: {zfp}")
    check("organisation, injected +6% (paired block noise 1%): effect detected in ≥ 95% of 200", pw >= 190,
          f"{pw}/200")
    nfp_unpaired = sum(abs(org_pair(0.0, sd=0.03)["z"]) >= ORG_Z for _ in range(nrep))
    check("organisation, 0 effect with 3% block noise: |z| ≥ 3.5 rate ≤ 3 × nominal", nfp_unpaired <= max(3, 3 * 4.65e-4 * nrep),
          f"{nfp_unpaired}/{nrep}")
    # composition standardisation: a pure composition shift leaves O1_std unchanged
    nb_ = 80
    t0_ = 3000.0 + 25.0 * np.arange(nb_)
    K = 3

    def comp_run(fr, x_t, e_t):
        At = np.zeros((nb_, K, nd))
        At[:] = (100.0 * np.asarray(fr))[None, :, None]
        deg = At * 2 * np.asarray(x_t)[None, :, None]
        eb = At * 2 * np.asarray(e_t)[None, :, None]
        return Run(At=At, deg=deg, ebond=eb, A=At.sum(1), tau=np.full(nb_, 25.0), t0=t0_, H=np.zeros((nb_, nd)),
                   info={})
    o = org_profile(comp_run([0.2, 0.5, 0.3], [0.9, 0.3, 0.1], [2, 1, 0.5]),
                    comp_run([0.5, 0.3, 0.2], [0.9, 0.3, 0.1], [2, 1, 0.5]), geo, "far")
    check("composition shift only: O1, O3 standardised Δ = 0 while the raw Δ ≠ 0",
          abs(o["O1"]["delta"]) < 1e-12 and abs(o["O3"]["delta"]) < 1e-12 and abs(o["O1"]["raw"]["delta"]) > 0.1,
          f"std {o['O1']['delta']:.2e} raw {o['O1']['raw']['delta']:.3f}")
    o = org_profile(comp_run([0.5, 0.3, 0.2], [0.9 * 1.06, 0.3 * 1.06, 0.1 * 1.06], [2, 1, 0.5]),
                    comp_run([0.5, 0.3, 0.2], [0.9, 0.3, 0.1], [2, 1, 0.5]), geo, "far")
    check("per-type +6% bonds: O1 standardised Δ = +0.06 exactly; O3 Δ = 0",
          abs(o["O1"]["delta"] - 0.06) < 1e-12 and abs(o["O3"]["delta"]) < 1e-12, f"{o['O1']['delta']:.4f}")
    # --- O2: molecules across the periodic boundary
    Lm = 100.0
    pos = np.array([[99.5, 50.0], [0.5, 50.0], [1.2, 50.3],      # trimer across x = 0 → centroid ≈ 0.4
                     [50.0, 50.0], [50.8, 50.0],                  # dimer at the centre
                     [20.0, 20.0]])                              # monomer
    bonds = np.full((6, 4), -1)
    bonds[0, 0], bonds[1, 0], bonds[1, 1], bonds[2, 0] = 1, 0, 2, 1
    bonds[3, 0], bonds[4, 0] = 4, 3
    n, nbm, dm = molecules(pos, bonds, Lm, [[0.0, 50.0]])
    o2 = o2_snapshot(pos, bonds, Lm, [[0.0, 50.0]])
    check("O2: components across the boundary (sizes 3, 2, 1; bonds 2, 1, 0); trimer centroid at the vent (d < 0); "
          "dimer far; bond-weighted far size 2; vent 3",
          sorted(n.tolist()) == [1, 2, 3] and sorted(nbm.tolist()) == [0, 1, 2]
          and o2["far"]["bond_weighted"] == 2.0 and o2["vent"]["bond_weighted"] == 3.0, str(o2))
    rngc = np.random.Generator(np.random.PCG64(11))
    Nc = 3000
    posc = rngc.uniform(0, 158.0, (Nc, 2))
    bc = np.full((Nc, 4), -1)
    for a_ in range(0, Nc - 1, 3):          # chains of 3 (a, a+1, a+2) placed together
        posc[a_ + 1] = (posc[a_] + [0.9, 0]) % 158.0
        posc[a_ + 2] = (posc[a_] + [1.8, 0]) % 158.0
        bc[a_, 0], bc[a_ + 1, 0], bc[a_ + 1, 1], bc[a_ + 2, 0] = a_ + 1, a_, a_ + 2, a_ + 1
    lab, _, _ = components(bc)
    check("components: 1000 trimers recovered", len(np.unique(lab)) == 1000 and np.all(np.bincount(np.unique(lab, return_inverse=True)[1]) == 3))
    # --- row logic
    m = lambda lo, hi: {"point": (lo + hi) / 2, "ci95": [lo, hi]}
    rows = [decide(False, True, [5, 5], m(6, 9), [], False)["row"],
            decide(True, False, [5, 5], m(6, 9), [], False)["row"],
            decide(True, True, [1.5, 1.9], m(6, 9), [], False)["row"],
            decide(True, True, [1.5, 2.1], m(1, 3), [], False)["row"],
            decide(True, True, [5, 5], m(3, 6), [], False)["row"],
            decide(True, True, [5, 5], m(3, 6), [1015], True)["queue_row"],
            decide(True, True, [5, 5], m(5, 9), [], False)["row"],
            decide(True, True, [5, 5], m(5, 9), [1015], False)["row"],
            decide(True, True, [5, 5], None, [], False)["row"],
            decide(True, None, [5, 5], m(5, 9), [], False)["row"]]
    check("row logic in order: G1 → 1; smoke → 1; both z < 2 → 2; CI_hi < ℓ_S → 3; straddle → 4 (extended → queue 3); "
          "CI_lo ≥ ℓ_S → 5 / 6; no source → 3; smoke not run → not row 1",
          rows == [1, 1, 2, 3, 4, 3, 5, 6, 3, 5], str(rows))
    # --- end to end on synthetic full-length run directories: analyze --pilot, then analyze (plumbing, rows, files)
    with tempfile.TemporaryDirectory() as td:
        root = pathlib.Path(td)
        rngd = np.random.Generator(np.random.PCG64(21))
        nbf = RUN_STEPS // 25_000
        Bt = rngd.uniform(-3, 4, (4, 4))
        Bt = (Bt + Bt.T) / 2
        for c in PILOT + MAIN[:2]:
            arms = ("D", "E", "D0") if c in PILOT else ("D", "D0")
            for arm in arms:
                write_synth_dir(root / run_id(arm, c), rngd, nb=nbf, law=arm != "D0", Bt=Bt,
                                snapshots=arm in ("D", "D0") and c != PILOT[1])
        out = root / "out"
        so = sys.stdout
        try:
            sys.stdout = open(os.devnull, "w")
            pdoc = cmd_analyze_pilot(out, root)
            doc = cmd_analyze(False, out, root)
        finally:
            sys.stdout.close()
            sys.stdout = so
        pj = json.loads((out / "pilot-diagnostics.json").read_text())
        rj = json.loads((out / "result.json").read_text())
        forbidden = [k for k in ("ell_x", "P_far", "U_far", "lambda_x") if any(k in r for r in pj["per_chem"])]
        check("end to end (synthetic dirs): pilot-diagnostics.json has no ℓ_x / P_far / U_far / λ_x; result.json has "
              "a row, per-chemistry ℓ_x, O1–O3 for every chemistry with a D0; O2 n/a where snapshots are missing",
              not forbidden and rj["decision"]["row"] in (1, 2, 3, 4, 5, 6)
              and len(rj["per_chem"]) == 4 and rj["dropped_main"] == list(MAIN[2:])
              and all("O1" in rj["organisation"][str(c)]["far"] for c in PILOT + MAIN[:2])
              and rj["organisation"][str(PILOT[1])]["far"]["O2"]["available"] is False
              and rj["organisation"][str(PILOT[0])]["far"]["O2"]["available"] is True
              and (out / "media" / "organisation.png").exists() and (out / "media" / "release_hx.png").exists()
              and (out / "media" / "excited_timecourse.png").exists()
              and all(r["n_units"] == 9 for r in rj["per_chem"])
              and rj["organisation"][str(PILOT[0])]["far"]["n_blocks"] == 10
              and rj["U_far_shift_row_check"]["row_changes"] is False
              and len(rj["excited_fraction_timecourse"][str(PILOT[0])]["E"]["all"]) == RUN_STEPS // 200_000 + 1
              and "E" not in rj["excited_fraction_timecourse"][str(MAIN[0])]
              and rj["per_chem"][2]["U_far"]["shifted_sensitivity"]["U"] == rj["per_chem"][2]["U_far"]["U"] + U_SHIFT,
              f"row {rj['decision']['row']}; forbidden {forbidden}")
    ok = all(v for _, v in res)
    print(f"selftest {'PASSED' if ok else 'FAILED'} ({time.time() - t_start:.0f}s): "
          f"{sum(v for _, v in res)}/{len(res)}")
    return ok


def write_synth_dir(rd, rng, K=4, nb=6, nv=4, law=True, Bt=None, snapshots=False):
    """A run directory in the engine's format (K types; law on: xcnt/xes/xdu, xpair, profile exc): plain pair counts,
    profile atoms/deg/ebond, progress.json; optional late-window snapshots (200 atoms); returns the injected arrays."""
    nd = X.HIST_BINS
    (rd / "final_state").mkdir(parents=True)
    if Bt is None:
        Bt = rng.uniform(-3, 4, (K, K))
        Bt = (Bt + Bt.T) / 2
    wB = np.array([Bt[a][b] if a <= b else 0.0 for a in range(K) for b in range(K)])
    pair = rng.poisson(1.0, (nb, 4, K * K, nd))
    xp = rng.poisson(0.5, (nb, 2, K * K, nd))
    for a in range(K):
        for b in range(a):
            pair[:, :, a * K + b] = 0
            xp[:, :, a * K + b] = 0
    Es = rng.uniform(3, 7, K)
    xes_q = rng.integers(-2 ** 36, 2 ** 36, (nb, 4, nd))
    exc = rng.uniform(0, 3, (nb, K, nd))
    at = rng.uniform(5, 20, (nb, K, nd))
    dg = at * rng.uniform(0.5, 1.5, (nb, K, nd))
    eb = dg * 2.0
    cum = lambda x: np.concatenate([np.zeros((1,) + x.shape[1:], x.dtype), np.cumsum(x, 0)])
    C = {"pair": cum(pair), "xp": cum(xp), "xes": cum(xes_q)}
    z = lambda x: np.concatenate([x[:, None, :], np.zeros((x.shape[0], nv - 1, nd), np.int64)], 1).ravel().tolist()
    pad = lambda x: np.concatenate([x[None], np.zeros((nv - 1,) + x.shape)], 0).ravel().tolist()
    lines = []
    for i in range(nb + 1):
        line = {"step": START_STEP + i * 25_000, "cnt": np.zeros(3 * nv * nd, np.int64).tolist(),
                "du": np.zeros(3 * nv * nd, np.int64).tolist(), "pair": C["pair"][i].ravel().tolist()}
        if law:
            line.update({"xcnt": z(np.zeros((4, nd), np.int64)), "xes": z(C["xes"][i]), "xdu": z(C["xes"][i]),
                         "xpair": C["xp"][i].ravel().tolist()})
        if i > 0:
            ns = 25
            line["profile"] = {"samples": ns, "atoms": pad(at[i - 1] * ns), "deg": pad(dg[i - 1] * ns),
                               "ebond": pad(eb[i - 1] * ns)}
            if law:
                line["profile"]["exc"] = pad(exc[i - 1] * ns)
        lines.append(json.dumps(line))
    (rd / "rxn_hist.jsonl").write_text("\n".join(lines) + "\n")
    cfg = {"dt": 0.001, "L": X.box_L(), "rxn_hist": {"nvents": nv, "nbins": nd, "K": K},
           "excitation": {"on": True, "Estar": Es.tolist(), "G_x": G_X} if law else {"on": False},
           "vents": Y.vents_for(3.0, X.box_L())}
    (rd / "config.json").write_text(json.dumps(cfg))
    (rd / "final_state" / "meta.json").write_text(json.dumps({"b": Bt.tolist()}))
    (rd / "progress.json").write_text(json.dumps({"status": "done", "step": START_STEP + nb * 25_000,
                                                  "steps_per_sec": 1000.0}))
    if snapshots:
        (rd / "snapshots").mkdir()
        n = 200
        for st in late_snapshot_steps():
            pos = rng.uniform(0, X.box_L(), (n, 2)).astype(np.float32)
            bonds = np.full((n, 4), -1, np.int32)
            for a in range(0, n, 2):
                if rng.random() < 0.5:
                    pos[a + 1] = (pos[a] + 0.9) % np.float32(X.box_L())
                    bonds[a, 0], bonds[a + 1, 0] = a + 1, a
            pos.tofile(rd / "snapshots" / f"pos_{st}.f32")
            bonds.tofile(rd / "snapshots" / f"bonds_{st}.i32")
    net = pair[:, 0] - pair[:, 1] - pair[:, 2] + pair[:, 3]
    plain = (wB[None, :, None] * net).sum(1)
    bond_c = (wB[None, :, None] * xp[:, 0]).sum(1) - (wB[None, :, None] * xp[:, 1]).sum(1)
    return {"Hx": xes_q.sum(1) / Y.Q32, "plain": plain, "bond_c": bond_c, "xp": xp, "exc": exc}


# ============================================================================ CLI
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    p = sub.add_parser("selftest")
    p.add_argument("--quick", action="store_true")
    p = sub.add_parser("smoke")
    p.add_argument("--steps", type=int, default=20_000)
    p = sub.add_parser("throughput")
    p.add_argument("--steps", type=int, default=150_000)
    p.add_argument("--chems", default="1015,1088,1109,1111")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=("pilot", "main", "extension"))
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("status")
    p = sub.add_parser("debug-d1", help="README Deviation D1: G1 debug (build, code-check, run, analyze)")
    p.add_argument("step", choices=("build", "code-check", "run", "analyze"))
    p.add_argument("--jobs", type=int, default=3)
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--with-extension", action="store_true")
    p.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "build":
        cmd_build(a.force)
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest(a.quick) else 1)
    elif a.cmd == "smoke":
        sys.exit(0 if cmd_smoke(a.steps) else 1)
    elif a.cmd == "throughput":
        cmd_throughput(tuple(int(x) for x in a.chems.split(",")), a.steps)
    elif a.cmd == "run":
        sys.exit(0 if cmd_run(a.set, a.jobs) else 1)
    elif a.cmd == "debug-d1":
        sys.exit(0 if cmd_debug_d1(a.step, a.jobs) else 1)
    elif a.cmd == "status":
        cmd_status()
    elif a.cmd == "analyze":
        if a.pilot:
            cmd_analyze_pilot(a.out)
        else:
            cmd_analyze(a.with_extension, a.out)


if __name__ == "__main__":
    main()
