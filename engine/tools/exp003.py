"""exp-003 "Random-chemistry map, pilot" on the GPU engine, exactly as preregistered in
lab/experiments/exp-003-chemistry-map-pilot/README.md (spec v0.2.3).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp003.py init                 # 240 initial states (oracle code) -> engine/runs/exp003-init/
    $PY engine/tools/exp003.py throughput           # aggregate steps/s with 1..4 concurrent engines
    $PY engine/tools/exp003.py run --jobs K         # all runs, resumable (skips finished runs)
    $PY engine/tools/exp003.py status               # progress and ETA
    $PY engine/tools/exp003.py analyze              # result.json + media (when every run is done)
    $PY engine/tools/exp003.py all --quick          # smoke version of everything -> runs/exp-003-quick-*

GPU commands (throughput, run) need the Metal device: outside the Claude Code sandbox.

Setup (README "Setup"):
  chemistry seeds 1001..1120 (§3.5 prior), run seed 1, N = 10 000, density 0.4,
  L = sqrt(N/0.4) rounded to f32 (158.11388...), Δt = 0.001, k_att = 100 (p_att = 0.1).
  D (driven): 4 vents T_v = 3, R_v = 8 at (L/4, L/4), (3L/4, L/4), (L/4, 3L/4), (3L/4, 3L/4).
  E (equilibrium twin): the same vents with T_v = 1. D and E start from the same initial
  state (the oracle's initial-state code; positions rounded to f32, bit-identical in D and E).
  7x10⁵ steps: 5x10⁵ warm-up, then the 2x10⁵-step window. Observables every 1000 steps
  (metrics.csv + molecules.jsonl); D runs render a frame every 5000 steps (480 px;
  media/run.mp4, only the last frame kept as PNG). Run dirs runs/exp-003-c<seed>-{D,E},
  progress.json experiment "exp-003".

Analysis (README "Measurements"; window = steps (5x10⁵, 7x10⁵], 200 samples, 20 blocks):
  Per run and observable: window mean, SE = sd(20 block means)/sqrt(20), drift = OLS slope
  over the window x window length (2x10⁵ steps = 200 τ). Rates (Break per τ, Σ̇) from the
  cumulative counters over 20 consecutive increment blocks (window start sample included).
  Observables: mean molecule size N / (number of components, monomers included); distinct
  molecule hashes (size ≥ 2); largest molecule; n_bonds; bonds by unordered type pair;
  atom fraction by size class (as exp-002); Break events per τ.
  Outcome class (D, window means): gas if mean size < 1.5; gel if largest > 50% of atoms;
  otherwise clusters (E classes are reported too).
  Σ̇ sanity (hard check): Σ̇(D) − Σ̇(E) > 3 SE, SE from the 20 paired block differences
  (D and E blocks cover the same steps), in every chemistry.
  Invariants (hard check): every ledger.csv row of every run has ledger_ok (§8.3 identity
  within the §8.2/§10.6 tolerance; the engine's fixed-point ledger is exact), atoms_ok
  (§2.2: slot map a permutation, types unchanged) and bonds_ok (§2.3 table consistency).
  Difference rule: Δ = D − E, SE = sqrt(SE_D² + SE_E²); claimed iff |Δ| > 3 SE AND
  |Δ| > |E-twin drift|. Holm version: two-sided normal p = 2(1 − Φ(|Δ|/SE)), set to 1 when
  |Δ| ≤ |E drift|; Holm step-down across the 120 chemistries at α = 0.01.
  Organisation measures: mean molecule size, distinct hashes, largest molecule (as exp-002).
  P2: Break rate claimed different with Δ > 0. P3: at least one organisation measure
  differs; Holm version uses p_org = min(1, 3·min_m p_m) per chemistry (Bonferroni over
  the 3 measures inside a chemistry), then Holm across chemistries. P4: largest molecule
  differs. P1: class fractions of D runs. Fractions with 95% Wilson intervals.
  SPEC-AMBIGUITY: the README asks for counts "with Holm correction ... and without" but
  does not say which decides P2–P4. Verdicts are recorded for both; "held" uses the Holm
  counts (the preregistered correction), "held_uncorrected" the plain rule.
  Samples: the 4 "most driven-organised" D runs = most organisation claims (uncorrected
  rule), ties broken by the largest |z| among the organisation measures. Their mp4s are
  shrunk to ≤ 3 MB into media/ and copied to lab/samples/exp003-<seed>.mp4; the other D
  runs' mp4s are deleted afterwards (README: keep mp4s only for selected samples).
Outputs: lab/experiments/exp-003-chemistry-map-pilot/result.json and media/.
"""
from __future__ import annotations

import argparse
import csv
import datetime as _dt
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import threading
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE.parent
REPO = ENGINE.parent
sys.path.insert(0, str(HERE))

EXP_ID = "exp-003"
TITLE = "Random-chemistry map, pilot (Track B)"
EXP_DIR = REPO / "lab" / "experiments" / "exp-003-chemistry-map-pilot"
SAMPLES = REPO / "lab" / "samples"
RUNS = REPO / "runs"
BIN = ENGINE / "target" / "release" / ("ark-engine.exe" if sys.platform == "win32" else "ark-engine")
WORK = ENGINE / "runs"
SPEC_VERSION = "v0.2.3"

N_ATOMS = 10_000
DENSITY = 0.4
DT = 0.001
K_ATT = 100.0
RUN_SEED = 1
T_HOT = 3.0
R_VENT = 8.0
NBLOCKS = 20
ALPHA = 0.01
SIZE_EDGES = [1, 2, 3, 5, 9, 17, 33, 65]
SIZE_LABELS = ["1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", ">=65"]
ORG = ["mean_size", "n_distinct", "largest_molecule"]


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        if quick:
            self.chems = [1001, 1002, 1003]
            self.warm, self.window, self.obs, self.render = 6000, 4000, 100, 500
            self.prefix = "exp-003-quick"
            self.experiment = "exp-003-quick"
        else:
            self.chems = list(range(1001, 1121))
            self.warm, self.window, self.obs, self.render = 500_000, 200_000, 1000, 5000
            self.prefix = "exp-003"
            self.experiment = "exp-003"
        self.steps = self.warm + self.window
        self.init_root = WORK / ("exp003-quick-init" if quick else "exp003-init")
        self.log_root = WORK / ("exp003-quick-logs" if quick else "exp003-logs")
        self.status_path = WORK / ("exp003-quick-runner.json" if quick else "exp003-runner.json")
        self.out_dir = (RUNS / "exp-003-quick-result") if quick else EXP_DIR
        self.samples = (self.out_dir / "samples") if quick else SAMPLES

    def run_id(self, c, cond):
        return f"{self.prefix}-c{c}-{cond}"

    def runs(self):
        out = []
        for c in self.chems:
            for cond in ("D", "E"):
                out.append({"id": self.run_id(c, cond), "chem": c, "cond": cond,
                            "state": str(self.init_root / f"c{c}-{cond}")})
        return out


def box_L():
    return float(np.float32(math.sqrt(N_ATOMS / DENSITY)))


def vents_for(T, L):
    return [{"x": a * L, "y": b * L, "R": R_VENT, "T": T} for a, b in ((0.25, 0.25), (0.75, 0.25), (0.25, 0.75), (0.75, 0.75))]


def now_iso():
    return _dt.datetime.now(_dt.timezone.utc).astimezone().isoformat(timespec="seconds")


def atomic_json(path, obj):
    path = pathlib.Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    os.replace(tmp, path)


# ---------------------------------------------------------------------- init
def cmd_init(plan: Plan):
    os.environ.setdefault("NUMBA_NUM_THREADS", "2")
    import ark_export as ax
    from ark_oracle.config import SPEC_VERSION as ORACLE_SPEC
    from ark_oracle.simulation import Simulation
    L = box_L()
    assert L == ax.f32_box(N_ATOMS, DENSITY)
    print(f"oracle spec {ORACLE_SPEC}; L = {L!r}", flush=True)
    t0 = time.time()
    for c in plan.chems:
        dD = plan.init_root / f"c{c}-D"
        dE = plan.init_root / f"c{c}-E"
        if (dD / "meta.json").exists() and (dE / "meta.json").exists():
            continue
        ref = None
        for cond, d in (("D", dD), ("E", dE)):
            vents = vents_for(T_HOT if cond == "D" else 1.0, L)
            cfg = ax.make_config(N_ATOMS, L, c, RUN_SEED, vents, dt=DT)
            sim = Simulation(cfg)
            assert abs(sim.phys.p_att_eff - K_ATT * DT) < 1e-15 and sim.phys.k_att == K_ATT
            sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
            if ref is None:
                ref = (sim.pos.copy(), sim.types.copy(), sim.bonds.copy())
            else:
                assert np.array_equal(ref[0], sim.pos) and np.array_equal(ref[1], sim.types) \
                    and np.array_equal(ref[2], sim.bonds), "D and E initial states differ"
            d.mkdir(parents=True, exist_ok=True)
            ax.write_bin(d / "pos.f64", sim.pos, "<f8")
            ax.write_bin(d / "types.i32", sim.types, "<i4")
            ax.write_bin(d / "bonds.i32", sim.bonds, "<i4")
            meta = ax.export_meta(sim, c, vents, {"density": DENSITY, "pre_steps": 0, "has_forces": False,
                                                  "traj": [], "experiment": plan.experiment, "condition": cond})
            ax.write_meta(d / "meta.json", meta)
        print(f"c{c}: K={sim.chem.K} bonds={int((sim.bonds >= 0).sum() // 2)} ({time.time() - t0:.0f}s)", flush=True)
    print(f"initial states in {plan.init_root}")


# ---------------------------------------------------------------------- engine runs
def engine_cmd(plan: Plan, r, steps=None, run_id=None, out=None):
    cmd = [str(BIN), "run", "--state", r["state"], "--steps", str(steps or plan.steps),
           "--n-obs", str(plan.obs), "--run-id", run_id or r["id"], "--experiment", plan.experiment,
           "--out", str(out or RUNS), "--molecules-log"]
    if r["cond"] == "D":
        cmd += ["--render-every", str(plan.render), "--render-size", "480", "--prune-frames"]
    return cmd


def run_done(rdir: pathlib.Path, steps_total=None):
    p = rdir / "progress.json"
    if not p.exists():
        return False
    try:
        pr = json.loads(p.read_text())
    except Exception:
        return False
    ok = pr.get("status") == "done" and (rdir / "final_state" / "meta.json").exists() and (rdir / "ledger.csv").exists()
    if ok and steps_total is not None:
        ok = int(pr.get("step", -1)) == steps_total
    return ok


def cmd_throughput(plan: Plan, steps=40_000):
    """Aggregate steps/s of k concurrent engine processes (D condition: vents, molecules
    log, rendering) at N = 10⁴, k = 1..4. Not a scientific parameter."""
    r = plan.runs()[0]
    tmp = WORK / "exp003-throughput"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    res = []
    for k in (1, 2, 3, 4):
        t0 = time.time()
        procs = [subprocess.Popen(engine_cmd(plan, r, steps=steps, run_id=f"tp{k}-{j}", out=tmp),
                                  stdout=subprocess.DEVNULL, stderr=subprocess.PIPE) for j in range(k)]
        errs = [p.communicate()[1] for p in procs]
        wall = time.time() - t0
        if any(p.returncode for p in procs):
            raise SystemExit(f"engine failed: {errs}")
        agg = k * steps / wall
        res.append({"processes": k, "steps_each": steps, "wall_s": round(wall, 2), "aggregate_steps_per_s": round(agg, 1),
                    "per_process_steps_per_s": round(agg / k, 1)})
        print(res[-1], flush=True)
    best = max(res, key=lambda x: x["aggregate_steps_per_s"])
    dev = json.loads((tmp / "tp1-0" / "config.json").read_text())["device"]
    doc = {"measured": now_iso(), "N": N_ATOMS, "condition": "D (4 vents, molecules log, render every "
           f"{plan.render})", "device": dev, "results": res, "chosen_processes": best["processes"],
           "note": "throughput choice only; not a scientific parameter (README Setup)"}
    atomic_json(WORK / "exp003-throughput.json", doc)
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"best: {best['processes']} processes, {best['aggregate_steps_per_s']:.0f} steps/s aggregate")
    return doc


def cmd_run(plan: Plan, jobs: int):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    plan.log_root.mkdir(parents=True, exist_ok=True)
    runs = plan.runs()
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"initial state missing: {r['state']} (run `init` first)")
    todo = [r for r in runs if not run_done(RUNS / r["id"], plan.steps)]
    lock = threading.Lock()
    state = {"started": now_iso(), "jobs": jobs, "total_runs": len(runs), "done_at_start": len(runs) - len(todo),
             "done": len(runs) - len(todo), "failed": [], "running": {}, "t0": time.time(), "finished_this_session": 0}

    def write_status():
        el = time.time() - state["t0"]
        rem = state["total_runs"] - state["done"]
        rate = state["finished_this_session"] / el if el > 0 and state["finished_this_session"] else None
        eta = rem / rate if rate else None
        atomic_json(plan.status_path, {
            "experiment": plan.experiment, "pid": os.getpid(), "started": state["started"], "updated": now_iso(),
            "jobs": jobs, "total_runs": state["total_runs"], "done": state["done"], "failed": state["failed"],
            "running": list(state["running"].keys()), "runs_per_hour": rate * 3600 if rate else None,
            "eta_hours": eta / 3600 if eta else None,
            "eta": (_dt.datetime.now().astimezone() + _dt.timedelta(seconds=eta)).isoformat(timespec="minutes")
            if eta else None})

    queue = list(todo)

    def worker():
        while True:
            with lock:
                if not queue:
                    return
                r = queue.pop(0)
                state["running"][r["id"]] = time.time()
                write_status()
            rdir = RUNS / r["id"]
            shutil.rmtree(rdir, ignore_errors=True)        # incomplete run: restart from the initial state
            logf = open(plan.log_root / f"{r['id']}.log", "w")
            t0 = time.time()
            rc = subprocess.call(engine_cmd(plan, r), stdout=logf, stderr=subprocess.STDOUT)
            logf.close()
            ok = rc == 0 and run_done(rdir, plan.steps)
            with lock:
                state["running"].pop(r["id"], None)
                if ok:
                    state["done"] += 1
                    state["finished_this_session"] += 1
                else:
                    state["failed"].append(r["id"])
                write_status()
            print(f"[{now_iso()}] {r['id']}: {'done' if ok else f'FAILED rc={rc}'} ({time.time() - t0:.0f}s); "
                  f"{state['done']}/{state['total_runs']}", flush=True)

    write_status()
    ths = [threading.Thread(target=worker) for _ in range(jobs)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    write_status()
    print(f"finished: {state['done']}/{state['total_runs']} done, failed: {state['failed']}")
    return not state["failed"]


def cmd_status(plan: Plan):
    runs = plan.runs()
    done = [r["id"] for r in runs if run_done(RUNS / r["id"], plan.steps)]
    st = json.loads(plan.status_path.read_text()) if plan.status_path.exists() else {}
    print(f"{len(done)}/{len(runs)} runs done")
    for k in ("pid", "jobs", "running", "failed", "runs_per_hour", "eta_hours", "eta", "updated"):
        if k in st:
            print(f"  {k}: {st[k]}")


# ---------------------------------------------------------------------- statistics
def read_metrics(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def block_edges(n_points, nb=NBLOCKS):
    nb = min(nb, n_points - 1)
    return np.unique(np.round(np.linspace(0, n_points - 1, nb + 1)).astype(int))


def block_rates(t, y):
    e = block_edges(len(t))
    r = np.array([(y[e[i + 1]] - y[e[i]]) / (t[e[i + 1]] - t[e[i]]) for i in range(len(e) - 1)])
    tm = np.array([(t[e[i]] + t[e[i + 1]]) / 2 for i in range(len(e) - 1)])
    return (y[-1] - y[0]) / (t[-1] - t[0]), r, tm


def mean_se(t, y, nb=NBLOCKS):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    bm = np.array([b.mean() for b in np.array_split(y, min(nb, len(y))) if len(b)])
    se = float(bm.std(ddof=1) / math.sqrt(len(bm))) if len(bm) > 1 else float("nan")
    tc = t - t.mean()
    den = float((tc * tc).sum())
    slope = float((tc * (y - y.mean())).sum() / den) if den > 0 else 0.0
    return float(y.mean()), se, slope * float(t[-1] - t[0])


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def compare(D, E):
    d = D[0] - E[0]
    se = math.sqrt(D[1] ** 2 + E[1] ** 2)
    z = d / se if se > 0 else (0.0 if d == 0 else math.copysign(math.inf, d))
    beyond_drift = bool(abs(d) > abs(E[2]))
    p = 2.0 * norm_sf(abs(z)) if np.isfinite(z) else 0.0
    return {"D": D[0], "E": E[0], "diff": d, "rel_diff": d / E[0] if E[0] != 0 else None, "se": se, "z": z,
            "D_se": D[1], "E_se": E[1], "E_drift": E[2], "D_drift": D[2], "beyond_drift": beyond_drift,
            "claim": bool(abs(z) > 3 and beyond_drift), "p": p, "p_gated": p if beyond_drift else 1.0}


def holm(pvals: dict, alpha=ALPHA):
    """Holm step-down; returns the set of keys rejected at family-wise level alpha."""
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    rej = set()
    for i, (k, p) in enumerate(items):
        if p <= alpha / (m - i):
            rej.add(k)
        else:
            break
    return rej


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return [float("nan"), float("nan")]
    ph = k / n
    den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return [max(0.0, c - h), min(1.0, c + h)]


def frac(k, n):
    return {"count": k, "n": n, "fraction": k / n if n else float("nan"), "wilson95": wilson(k, n),
            "exact": f"{k}/{n}"}


def load_molecules(path, K):
    steps, mean_size, size_cls, pairs = [], [], [], []
    with open(path) as f:
        for line in f:
            d = json.loads(line)
            h = d["size_hist"]
            sizes = np.array([int(s) for s in h], dtype=np.int64)
            cnt = np.array([int(v) for v in h.values()], dtype=np.int64)
            ncomp = int(cnt.sum())
            assert ncomp == d["n_comp"]
            assert int((sizes * cnt).sum()) == N_ATOMS_RUN[0], "atom count in size histogram"
            cls = np.zeros(len(SIZE_EDGES))
            k = np.searchsorted(SIZE_EDGES, sizes, side="right") - 1
            np.add.at(cls, k, sizes * cnt)
            steps.append(d["step"])
            mean_size.append(N_ATOMS_RUN[0] / ncomp)
            size_cls.append(cls / N_ATOMS_RUN[0])
            pairs.append(np.array(d["bonds_by_pair"]).reshape(K, K))
    return {"steps": np.array(steps), "mean_size": np.array(mean_size), "size_cls": np.array(size_cls),
            "pairs": np.array(pairs)}


N_ATOMS_RUN = [N_ATOMS]


def analyze(plan: Plan):
    os.environ.setdefault("MPLCONFIGDIR", str(WORK / ".mplcache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    runs = plan.runs()
    out_dir = plan.out_dir
    media = out_dir / "media"
    media.mkdir(parents=True, exist_ok=True)
    missing = [r["id"] for r in runs if not run_done(RUNS / r["id"], plan.steps)]
    if missing:
        res = {"id": EXP_ID, "title": TITLE, "status": "inconclusive",
               "summary": f"{len(missing)} of {len(runs)} runs did not finish: {', '.join(missing[:20])}"
                          + (" ..." if len(missing) > 20 else ""),
               "metrics": {}, "checks": [], "media": []}
        return res
    byk = {(r["chem"], r["cond"]): r for r in runs}
    M, MOL, CFG = {}, {}, {}
    for r in runs:
        d = RUNS / r["id"]
        CFG[r["id"]] = json.loads((d / "config.json").read_text())
        N_ATOMS_RUN[0] = CFG[r["id"]]["N"]
        K = len(CFG[r["id"]]["type_counts"])
        M[r["id"]] = read_metrics(d / "metrics.csv")
        MOL[r["id"]] = load_molecules(d / "molecules.jsonl", K)
    N = N_ATOMS_RUN[0]
    cfg0 = CFG[runs[0]["id"]]
    checks, metrics, media_files = [], {}, []
    s0 = int(M[runs[0]["id"]]["step"][0])
    w0 = s0 + plan.warm
    w1 = s0 + plan.steps
    window_tau = (w1 - w0) * DT

    # ------------------------------------------------ invariants
    nchk = viol = 0
    bad_runs = []
    for r in runs:
        with open(RUNS / r["id"] / "ledger.csv") as f:
            rows = list(csv.DictReader(f))
        nchk += len(rows)
        v = sum(1 for x in rows if not (x["ledger_ok"] == "1" and x["atoms_ok"] == "1" and x["bonds_ok"] == "1"))
        viol += v
        if v or len(rows) < plan.steps // plan.obs:
            bad_runs.append(r["id"])
    checks.append({"name": "invariants (§2.2 atom conservation, §2.3 bond table, §8.3 ledger within §8.2/§10.6 tolerance)",
                   "pass": viol == 0 and not bad_runs,
                   "detail": f"{nchk} checks over {len(runs)} runs; violations: {viol}; runs with problems: {bad_runs or 'none'}"})
    max_err = max(float(np.max(M[r["id"]]["ledger_error"])) for r in runs)
    metrics["max_ledger_error"] = max_err

    # ------------------------------------------------ Σ̇ sanity (hard check)
    def win(m):
        return np.nonzero((m["step"] >= w0) & (m["step"] <= w1))[0]

    sig = {}
    for c in plan.chems:
        mD, mE = M[byk[(c, "D")]["id"]], M[byk[(c, "E")]["id"]]
        iD, iE = win(mD), win(mE)
        tD, tE = mD["time"][iD], mE["time"][iE]
        assert np.allclose(tD, tE)
        rD, bD, _ = block_rates(tD, mD["entropy_prod"][iD])
        rE, bE, _ = block_rates(tE, mE["entropy_prod"][iE])
        rR, bR, _ = block_rates(tE, mE["R_integrator"][iE])
        diff = bD - bE
        se = float(diff.std(ddof=1) / math.sqrt(len(diff)))
        bb = bE - bR
        se_b = float(bb.std(ddof=1) / math.sqrt(len(bb)))
        sig[c] = {"sigma_D": rD, "sigma_D_se": float(bD.std(ddof=1) / math.sqrt(len(bD))), "sigma_E": rE,
                  "sigma_E_se": float(bE.std(ddof=1) / math.sqrt(len(bE))), "delta": rD - rE, "delta_se": se,
                  "delta_z": (rD - rE) / se if se > 0 else float("inf"), "R_rate_E": rR,
                  "E_minus_R": rE - rR, "E_minus_R_z": (rE - rR) / se_b if se_b > 0 else float("inf")}
    fail = [c for c in plan.chems if not sig[c]["delta"] > 3 * sig[c]["delta_se"]]
    zs = [sig[c]["delta_z"] for c in plan.chems]
    checks.append({"name": "Σ̇(D) − Σ̇(E) > 0 beyond 3 SE (20 paired blocks), every chemistry", "pass": not fail,
                   "detail": f"failing chemistries: {fail or 'none'}; Δ/SE range {min(zs):.1f} .. {max(zs):.1f}; "
                             f"Δ range {min(sig[c]['delta'] for c in plan.chems):.1f} .. "
                             f"{max(sig[c]['delta'] for c in plan.chems):.1f} k_B per τ"})
    metrics["sigma_dot"] = {str(c): v for c, v in sig.items()}
    eb = [sig[c]["E_minus_R_z"] for c in plan.chems]
    metrics["sigma_E_vs_R_rate_note"] = (f"not preregistered (exp-002 A1(b) analogue): (Σ̇(E) − Ṙ/T0)/SE range "
                                         f"{min(eb):.1f} .. {max(eb):.1f}; outside ±3 in "
                                         f"{sum(1 for x in eb if abs(x) > 3)}/{len(eb)}")

    # ------------------------------------------------ D vs E
    def series(r):
        m, mol = M[r["id"]], MOL[r["id"]]
        im = np.nonzero((m["step"] > w0) & (m["step"] <= w1))[0]
        ic = np.nonzero((mol["steps"] > w0) & (mol["steps"] <= w1))[0]
        assert np.array_equal(m["step"][im].astype(np.int64), mol["steps"][ic])
        t = m["time"][im]
        out = {"mean_size": mol["mean_size"][ic], "n_distinct": m["n_distinct"][im],
               "largest_molecule": m["largest_molecule"][im], "n_bonds": m["n_bonds"][im]}
        for k, lab in enumerate(SIZE_LABELS):
            out[f"size_frac_{lab}"] = mol["size_cls"][ic, k]
        K = mol["pairs"].shape[1]
        for a in range(K):
            for b in range(a, K):
                out[f"bonds_{a}-{b}"] = mol["pairs"][ic, a, b]
        return t, out

    def break_rate(r):
        m = M[r["id"]]
        i = win(m)
        rate, br, tm = block_rates(m["time"][i], m["break_events"][i])
        _, _, drift = mean_se(tm, br)
        return rate, float(br.std(ddof=1) / math.sqrt(len(br))), drift

    dve, labels = {}, {}
    for c in plan.chems:
        rD, rE = byk[(c, "D")], byk[(c, "E")]
        tD, sD = series(rD)
        tE, sE = series(rE)
        assert np.allclose(tD, tE)
        res = {}
        for k in sD:
            if k.startswith("bonds_") and sD[k].max() == 0 and sE[k].max() == 0:
                continue
            res[k] = compare(mean_se(tD, sD[k]), mean_se(tE, sE[k]))
        res["break_rate"] = compare(break_rate(rD), break_rate(rE))
        dve[c] = res

        def cls(ms, lg):
            return "gas" if ms < 1.5 else ("gel" if lg > 0.5 else "clusters")
        labels[c] = {"D": cls(res["mean_size"]["D"], res["largest_molecule"]["D"] / N),
                     "E": cls(res["mean_size"]["E"], res["largest_molecule"]["E"] / N),
                     "D_mean_size": res["mean_size"]["D"], "D_largest_frac": res["largest_molecule"]["D"] / N,
                     "E_mean_size": res["mean_size"]["E"], "E_largest_frac": res["largest_molecule"]["E"] / N}
    metrics["D_vs_E"] = {str(c): v for c, v in dve.items()}
    metrics["outcome_labels"] = {str(c): v for c, v in labels.items()}
    nC = len(plan.chems)

    # difference counts, uncorrected and Holm
    def holm_set(key, sign=None):
        pv = {}
        for c in plan.chems:
            x = dve[c][key]
            p = x["p_gated"]
            if sign is not None and not (np.sign(x["diff"]) == sign):
                p = 1.0
            pv[c] = p
        return holm(pv)

    org_unc = {c: [k for k in ORG if dve[c][k]["claim"]] for c in plan.chems}
    p_org = {c: min(1.0, 3.0 * min(dve[c][k]["p_gated"] for k in ORG)) for c in plan.chems}
    org_holm = holm(p_org)
    per_measure = {}
    for key in ORG + ["break_rate", "n_bonds"]:
        unc = [c for c in plan.chems if dve[c][key]["claim"]]
        hs = sorted(holm_set(key))
        per_measure[key] = {"uncorrected": frac(len(unc), nC), "uncorrected_chems": unc,
                            "holm": frac(len(hs), nC), "holm_chems": hs,
                            "D_greater_uncorrected": sum(1 for c in unc if dve[c][key]["diff"] > 0)}
    turn_unc = [c for c in plan.chems if dve[c]["break_rate"]["claim"] and dve[c]["break_rate"]["diff"] > 0]
    turn_holm = sorted(holm_set("break_rate", sign=1))
    turn_z = [c for c in plan.chems if dve[c]["break_rate"]["z"] > 3]
    org_unc_n = [c for c in plan.chems if org_unc[c]]
    lg_unc = per_measure["largest_molecule"]["uncorrected_chems"]
    lg_holm = per_measure["largest_molecule"]["holm_chems"]
    pair_claims = {str(c): [k for k, v in dve[c].items() if k.startswith("bonds_") and v["claim"]] for c in plan.chems}
    pair_holm = {}
    for c in plan.chems:
        keys = [k for k in dve[c] if k.startswith("bonds_")]
        pair_holm[c] = min(1.0, len(keys) * min(dve[c][k]["p_gated"] for k in keys)) if keys else 1.0
    pair_holm_set = holm(pair_holm)
    metrics["differences"] = {
        "rule": "|Δ| > 3·sqrt(SE_D² + SE_E²) and |Δ| > |E drift| (uncorrected); Holm: gated two-sided p, "
                "step-down across chemistries at α = 0.01",
        "per_measure": per_measure,
        "organisation_any": {"uncorrected": frac(len(org_unc_n), nC), "uncorrected_chems": {str(c): org_unc[c] for c in org_unc_n},
                             "holm": frac(len(org_holm), nC), "holm_chems": sorted(org_holm),
                             "holm_note": "p_org = min(1, 3·min over the 3 measures of the gated p), Holm across chemistries"},
        "turnover_D_gt_E": {"uncorrected": frac(len(turn_unc), nC), "holm": frac(len(turn_holm), nC),
                            "z_gt_3_ignoring_drift": frac(len(turn_z), nC),
                            "not_claimed": [c for c in plan.chems if c not in turn_unc]},
        "bonds_by_pair_any": {"uncorrected": frac(sum(1 for v in pair_claims.values() if v), nC),
                              "holm": frac(len(pair_holm_set), nC), "uncorrected_pairs": pair_claims,
                              "holm_note": "Bonferroni over the type pairs inside a chemistry, then Holm"},
        "break_rate_ratio_D_over_E": {"min": min(dve[c]["break_rate"]["D"] / dve[c]["break_rate"]["E"] for c in plan.chems),
                                      "median": float(np.median([dve[c]["break_rate"]["D"] / dve[c]["break_rate"]["E"] for c in plan.chems])),
                                      "max": max(dve[c]["break_rate"]["D"] / dve[c]["break_rate"]["E"] for c in plan.chems)},
    }

    # ------------------------------------------------ predictions
    cnt = {k: sum(1 for c in plan.chems if labels[c]["D"] == k) for k in ("gas", "clusters", "gel")}
    cntE = {k: sum(1 for c in plan.chems if labels[c]["E"] == k) for k in ("gas", "clusters", "gel")}
    ranges = {"gas": (0.15, 0.40), "clusters": (0.50, 0.80), "gel": (0.0, 0.20)}
    p1 = {k: dict(frac(cnt[k], nC), predicted=list(ranges[k]),
                  within=bool(ranges[k][0] <= cnt[k] / nC <= ranges[k][1])) for k in ranges}
    metrics["class_fractions_D"] = p1
    metrics["class_fractions_E"] = {k: frac(cntE[k], nC) for k in ranges}
    metrics["class_changes_D_vs_E"] = {str(c): [labels[c]["E"], labels[c]["D"]] for c in plan.chems
                                       if labels[c]["D"] != labels[c]["E"]}
    f2h, f2u = len(turn_holm) / nC, len(turn_unc) / nC
    f3h, f3u = len(org_holm) / nC, len(org_unc_n) / nC
    f4h, f4u = len(lg_holm) / nC, len(lg_unc) / nC
    preds = [
        {"name": "P1 driven class fractions: gas 15–40%, clusters 50–80%, gel 0–20%",
         "held": all(v["within"] for v in p1.values()), "held_uncorrected": all(v["within"] for v in p1.values()),
         "detail": "; ".join(f"{k} {cnt[k]}/{nC} = {100 * cnt[k] / nC:.1f}% (95% CI {100 * p1[k]['wilson95'][0]:.1f}–"
                             f"{100 * p1[k]['wilson95'][1]:.1f}%, predicted {100 * ranges[k][0]:.0f}–{100 * ranges[k][1]:.0f}%)"
                             for k in ranges)},
        {"name": "P2 driven bond turnover exceeds the twin in ≥ 90% of chemistries",
         "held": f2h >= 0.9, "held_uncorrected": f2u >= 0.9,
         "detail": f"Holm {len(turn_holm)}/{nC} = {100 * f2h:.1f}% (95% CI {100 * wilson(len(turn_holm), nC)[0]:.1f}–"
                   f"{100 * wilson(len(turn_holm), nC)[1]:.1f}%); uncorrected rule {len(turn_unc)}/{nC} = {100 * f2u:.1f}% "
                   f"(95% CI {100 * wilson(len(turn_unc), nC)[0]:.1f}–{100 * wilson(len(turn_unc), nC)[1]:.1f}%); "
                   f"z > 3 ignoring drift {len(turn_z)}/{nC}"},
        {"name": "P3 at least one organisation measure differs in 20–60% of chemistries",
         "held": 0.2 <= f3h <= 0.6, "held_uncorrected": 0.2 <= f3u <= 0.6,
         "detail": f"Holm {len(org_holm)}/{nC} = {100 * f3h:.1f}% (95% CI {100 * wilson(len(org_holm), nC)[0]:.1f}–"
                   f"{100 * wilson(len(org_holm), nC)[1]:.1f}%); uncorrected rule {len(org_unc_n)}/{nC} = {100 * f3u:.1f}% "
                   f"(95% CI {100 * wilson(len(org_unc_n), nC)[0]:.1f}–{100 * wilson(len(org_unc_n), nC)[1]:.1f}%)"},
        {"name": "P4 largest-molecule size differs in ≤ 10% of chemistries",
         "held": f4h <= 0.1, "held_uncorrected": f4u <= 0.1,
         "detail": f"Holm {len(lg_holm)}/{nC} = {100 * f4h:.1f}% (95% CI {100 * wilson(len(lg_holm), nC)[0]:.1f}–"
                   f"{100 * wilson(len(lg_holm), nC)[1]:.1f}%); uncorrected rule {len(lg_unc)}/{nC} = {100 * f4u:.1f}% "
                   f"(95% CI {100 * wilson(len(lg_unc), nC)[0]:.1f}–{100 * wilson(len(lg_unc), nC)[1]:.1f}%)"},
    ]

    # ------------------------------------------------ plots
    fig, ax = plt.subplots(figsize=(6.4, 4))
    ks = ["gas", "clusters", "gel"]
    x = np.arange(3)
    fr = [cnt[k] / nC for k in ks]
    lo = [max(0.0, fr[i] - p1[k]["wilson95"][0]) for i, k in enumerate(ks)]
    hi = [max(0.0, p1[k]["wilson95"][1] - fr[i]) for i, k in enumerate(ks)]
    frE = [cntE[k] / nC for k in ks]
    for i, k in enumerate(ks):
        ax.add_patch(plt.Rectangle((i - 0.42, ranges[k][0]), 0.84, ranges[k][1] - ranges[k][0], color="#cccccc",
                                   alpha=0.5, lw=0, label="P1 predicted range" if i == 0 else None))
    ax.bar(x - 0.17, fr, 0.32, yerr=[lo, hi], capsize=4, color="#D55E00", label="driven (D)")
    ax.bar(x + 0.17, frE, 0.32, color="#0072B2", alpha=0.8, label="equilibrium twin (E)")
    for i, k in enumerate(ks):
        ax.text(i - 0.17, fr[i] + hi[i] + 0.02, f"{cnt[k]}/{nC}", ha="center", fontsize=8)
    ax.set_xticks(x, ks)
    ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of chemistries")
    ax.set_title(f"exp-003 outcome classes ({nC} chemistries; 95% Wilson intervals)", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(media / "exp003_classes.png", dpi=120); plt.close(fig)
    media_files.append("media/exp003_classes.png")

    colr = {"gas": "#56B4E9", "clusters": "#009E73", "gel": "#CC79A7"}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
    for ax, (kx, ky) in zip(axes, [("mean_size", "n_distinct"), ("break_rate", "mean_size"), ("break_rate", "largest_molecule")]):
        for c in plan.chems:
            xv = dve[c][kx]["rel_diff"] or 0.0
            yv = dve[c][ky]["rel_diff"] or 0.0
            claimed = dve[c][kx]["claim"] or dve[c][ky]["claim"]
            ax.scatter(100 * xv, 100 * yv, s=22 if claimed else 12, c=colr[labels[c]["D"]],
                       edgecolors="k" if (dve[c][ky]["claim"]) else "none", linewidths=0.7)
        ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
        ax.set_xlabel(f"(D − E)/E  {kx}  (%)"); ax.set_ylabel(f"(D − E)/E  {ky}  (%)")
    for k, cc in colr.items():
        axes[0].scatter([], [], c=cc, label=k)
    axes[0].scatter([], [], facecolors="none", edgecolors="k", label="y difference claimed")
    axes[0].legend(fontsize=7)
    fig.suptitle("exp-003 driven − equilibrium effect sizes, window 500–700 τ (colour: D class)")
    fig.tight_layout(); fig.savefig(media / "exp003_effects.png", dpi=110); plt.close(fig)
    media_files.append("media/exp003_effects.png")

    keys = ORG + ["n_bonds", "break_rate"] + [f"size_frac_{l}" for l in SIZE_LABELS]
    Z = np.array([[np.clip(dve[c][k]["z"], -10, 10) if k in dve[c] else 0 for k in keys] for c in plan.chems])
    fig, ax = plt.subplots(figsize=(16, 4.6))
    im = ax.imshow(Z.T, cmap="RdBu_r", vmin=-10, vmax=10, aspect="auto", interpolation="nearest")
    for i, c in enumerate(plan.chems):
        for j, k in enumerate(keys):
            if dve[c][k]["claim"]:
                ax.text(i, j, "·", ha="center", va="center", fontsize=8)
    ax.set_xticks(range(0, nC, 5), [str(c) for c in plan.chems[::5]], fontsize=6, rotation=90)
    ax.set_yticks(range(len(keys)), keys, fontsize=7)
    fig.colorbar(im, label="(D − E)/SE, clipped ±10")
    ax.set_title("exp-003 D vs E z-scores (· = claimed by the difference rule)", fontsize=10)
    fig.tight_layout(); fig.savefig(media / "exp003_d_vs_e.png", dpi=110); plt.close(fig)
    media_files.append("media/exp003_d_vs_e.png")

    from PIL import Image, ImageDraw
    tw, cols = 128, 12
    rows_ = math.ceil(nC / cols)
    sheet = Image.new("RGB", (cols * tw, rows_ * (tw + 14)), "white")
    dr = ImageDraw.Draw(sheet)
    for k, c in enumerate(plan.chems):
        fr_ = sorted((RUNS / byk[(c, "D")]["id"] / "frames").glob("frame_*.png"))
        im_ = Image.open(fr_[-1]).convert("RGB") if fr_ else Image.new("RGB", (tw, tw), "white")
        x0, y0 = (k % cols) * tw, (k // cols) * (tw + 14)
        sheet.paste(im_.resize((tw, tw), Image.LANCZOS), (x0, y0 + 14))
        dr.text((x0 + 3, y0 + 1), f"{c} {labels[c]['D'][:4]}" + ("*" if org_unc[c] else ""), fill=(30, 30, 30))
    sheet.save(media / "exp003_contact_sheet.png", optimize=True)
    media_files.append("media/exp003_contact_sheet.png")

    # ------------------------------------------------ samples
    def interest(c):
        zs_ = [abs(dve[c][k]["z"]) for k in ORG if np.isfinite(dve[c][k]["z"])]
        return (len(org_unc[c]), max(zs_) if zs_ else 0.0)
    top = sorted(plan.chems, key=interest, reverse=True)[:4]
    plan.samples.mkdir(parents=True, exist_ok=True)
    samples = []
    for c in top:
        src = RUNS / byk[(c, "D")]["id"] / "media" / "run.mp4"
        if not src.exists():
            continue
        dst = media / f"exp003_c{c}_D.mp4"
        shrink_mp4(src, dst)
        shutil.copyfile(dst, plan.samples / f"exp003-{c}.mp4")
        media_files.append(f"media/exp003_c{c}_D.mp4")
        samples.append({"chem": c, "media": f"media/exp003_c{c}_D.mp4",
                        "sample": os.path.relpath(plan.samples / f"exp003-{c}.mp4", REPO),
                        "bytes": dst.stat().st_size, "class": labels[c]["D"],
                        "why": {"organisation_claims": org_unc[c], "max_abs_z": interest(c)[1]}})
    metrics["samples"] = samples
    pruned = 0
    for c in plan.chems:
        if c in top:
            continue
        f = RUNS / byk[(c, "D")]["id"] / "media" / "run.mp4"
        if f.exists():
            f.unlink()
            pruned += 1
    metrics["mp4_pruned_non_samples"] = pruned

    tp = WORK / "exp003-throughput.json"
    metrics["throughput"] = json.loads(tp.read_text()) if tp.exists() else None
    secs = []
    for r in runs:
        pr = json.loads((RUNS / r["id"] / "progress.json").read_text())
        try:
            secs.append((_dt.datetime.fromisoformat(pr["updated"]) - _dt.datetime.fromisoformat(pr["started"])).total_seconds())
        except Exception:
            pass
    metrics["run_seconds"] = {"mean_per_run": float(np.mean(secs)) if secs else None,
                              "total_engine_hours": float(np.sum(secs)) / 3600 if secs else None}
    metrics["setup"] = {"N": N, "L": cfg0["L"], "density": N / cfg0["L"] ** 2, "dt": cfg0["dt"],
                        "k_att": cfg0["reactions"]["k_att"], "p_att": cfg0["reactions"]["p_att"],
                        "warm_steps": plan.warm, "window_steps": plan.window, "window_tau": window_tau,
                        "obs_every": plan.obs, "blocks": NBLOCKS, "run_seed": RUN_SEED,
                        "vents_D": CFG[byk[(plan.chems[0], "D")]["id"]]["vents"],
                        "vents_E": CFG[byk[(plan.chems[0], "E")]["id"]]["vents"],
                        "device": cfg0.get("device")}

    for ch in checks:
        ch["status"] = "pass" if ch["pass"] else "fail"
    hard_ok = all(ch["pass"] for ch in checks)
    status = "passed" if hard_ok else "failed"
    summary = ((("QUICK SMOKE (not the preregistered run) — ") if plan.quick else "")
               + f"Hard check {'passed' if hard_ok else 'FAILED'} ("
               + ", ".join(f"{ch['name'].split(' (')[0]} {ch['status']}" for ch in checks) + "). "
               + f"D classes: {cnt['gas']} gas, {cnt['clusters']} clusters, {cnt['gel']} gel of {nC}. "
               + "Predictions (Holm / uncorrected): "
               + "; ".join(f"{p['name'].split(' ')[0]} {'held' if p['held'] else 'not held'}/"
                           f"{'held' if p['held_uncorrected'] else 'not held'}" for p in preds)
               + f". Turnover D > E: {len(turn_holm)}/{nC} (Holm), {len(turn_unc)}/{nC} (uncorrected); organisation "
               + f"differs: {len(org_holm)}/{nC} (Holm), {len(org_unc_n)}/{nC} (uncorrected); largest molecule: "
               + f"{len(lg_holm)}/{nC} (Holm), {len(lg_unc)}/{nC} (uncorrected). Spec {cfg0['spec_version']}, "
               + f"GPU engine, {len(runs)} runs.")
    return {"id": EXP_ID, "title": TITLE, "status": status, "summary": summary, "metrics": metrics,
            "checks": checks, "predictions": preds, "media": media_files, "runs": [r["id"] for r in runs],
            "quick": plan.quick, "git_commit": cfg0.get("git_commit"), "spec_version": cfg0["spec_version"],
            "integrator": cfg0.get("integrator"), "engine": cfg0.get("engine"), "device": cfg0.get("device"),
            "spec_ambiguities": [
                "P2–P4 verdicts: README gives counts with and without Holm but not which decides; 'held' uses Holm, "
                "'held_uncorrected' the plain rule.",
                "Holm for 'at least one organisation measure' (P3): Bonferroni over the 3 measures within a chemistry, "
                "then Holm across chemistries; for P2 the Holm family uses only D > E.",
                "The drift condition enters Holm by setting p = 1 when |Δ| ≤ |E drift|.",
                "Organisation measures = mean molecule size, distinct hashes, largest molecule (exp-002 H3 set).",
            ]}


def shrink_mp4(src, dst, limit=3_000_000):
    shutil.copyfile(src, dst)
    ff = shutil.which("ffmpeg") or ("/opt/homebrew/bin/ffmpeg" if os.path.exists("/opt/homebrew/bin/ffmpeg") else None)
    for scale, crf in ((480, 28), (360, 30), (320, 34)):
        if dst.stat().st_size <= limit or ff is None:
            return
        subprocess.run([ff, "-y", "-loglevel", "error", "-i", str(src), "-vf", f"scale={scale}:-2",
                        "-c:v", "libx264", "-crf", str(crf), "-pix_fmt", "yuv420p", str(dst)], check=True, timeout=600)
    if ff and dst.stat().st_size > limit:          # last resort: fixed bitrate sized to the limit
        fp = shutil.which("ffprobe") or "/opt/homebrew/bin/ffprobe"
        dur = float(subprocess.run([fp, "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(src)],
                                   capture_output=True, text=True).stdout.strip() or 10)
        kbps = int(0.85 * limit * 8 / dur / 1000)
        subprocess.run([ff, "-y", "-loglevel", "error", "-i", str(src), "-vf", "scale=320:-2", "-c:v", "libx264",
                        "-b:v", f"{kbps}k", "-maxrate", f"{kbps}k", "-bufsize", f"{2 * kbps}k", "-pix_fmt", "yuv420p",
                        str(dst)], check=True, timeout=600)


def cmd_analyze(plan: Plan):
    res = analyze(plan)
    plan.out_dir.mkdir(parents=True, exist_ok=True)
    atomic_json(plan.out_dir / "result.json", res)
    print(json.dumps({k: res[k] for k in ("status", "summary")}, indent=1))
    for c in res.get("checks", []):
        print(f"  [{c['status']:>5}] {c['name']}: {c['detail']}")
    for p in res.get("predictions", []):
        print(f"  [{'held' if p['held'] else 'not held':>8} | uncorrected {'held' if p['held_uncorrected'] else 'not held'}] "
              f"{p['name']}: {p['detail']}")
    print(plan.out_dir / "result.json")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["init", "throughput", "run", "status", "analyze", "all"])
    ap.add_argument("--quick", action="store_true", help="smoke version (3 chemistries, short runs)")
    ap.add_argument("--jobs", type=int, default=0, help="concurrent engine processes (0 = from the throughput test)")
    a = ap.parse_args(argv)
    plan = Plan(a.quick)

    def jobs():
        if a.jobs:
            return a.jobs
        tp = WORK / "exp003-throughput.json"
        return json.loads(tp.read_text())["chosen_processes"] if tp.exists() else 1

    if a.cmd == "init":
        cmd_init(plan)
    elif a.cmd == "throughput":
        cmd_throughput(plan)
    elif a.cmd == "run":
        ok = cmd_run(plan, jobs())
        sys.exit(0 if ok else 1)
    elif a.cmd == "status":
        cmd_status(plan)
    elif a.cmd == "analyze":
        cmd_analyze(plan)
    elif a.cmd == "all":
        cmd_init(plan)
        cmd_run(plan, jobs())
        cmd_analyze(plan)


if __name__ == "__main__":
    main()
