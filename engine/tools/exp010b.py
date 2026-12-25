"""exp-010b "drive reach, direct measurement" on the GPU engine, as preregistered in
lab/experiments/exp-010b-drive-reach-direct/README.md (spec v0.2.3).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp010b.py select                 # the preregistered chemistry selection -> stdout
    $PY engine/tools/exp010b.py thresholds             # ℓ_S, ℓ_L from the equal-area layouts (K0 model; ~1 min)
    $PY engine/tools/exp010b.py selftest               # known-answer test of the analysis (synthetic data)
    $PY engine/tools/exp010b.py smoke --out DIR        # GPU: histogram on/off final-state hashes + steps/s
    $PY engine/tools/exp010b.py run --set pilot|main|long|extension [--jobs 4]   # GPU, resumable
    $PY engine/tools/exp010b.py status
    $PY engine/tools/exp010b.py analyze [--pilot] [--set main|main+extension]  # result.json + media/

GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox.
READ-ONLY on runs/exp-003-*: their final_state/ directories are only read, as start states.

Runs (README "Setup"): every run continues an exp-003 run from its 700 τ final state (same N, L,
density, vents, T_v, k_att, run seed 1; the Philox counters continue at step 700 000), with the
engine's reaction-event histogram on (observation only; test rxn_hist_observation_only):
  D  runs/exp-003-c<s>-D/final_state                       -> runs/exp-010b-c<s>-D
  E  runs/exp-003-c<s>-E/final_state (uniform T = 1)       -> runs/exp-010b-c<s>-E
  M  runs/exp-003-c<s>-D/final_state, --no-reactions       -> runs/exp-010b-c<s>-M (bonds frozen)
  long D/E (2 chemistries, 4300 τ)                         -> runs/exp-010b-long-c<s>-{D,E}

Analysis (README "Measurements"). Per run, from rxn_hist.jsonl (cumulative per 25 τ block):
  H[b, bin]  heat absorbed by chemistry (Σ ΔU of accepted Form/Break/Swap, kT) in block b, by the
             distance r of the reaction point to the nearest vent centre (0.4 σ bins);
  A[b, bin]  mean atom count in the bin (host samples every τ).
  Baseline:  h_E = E's Σ H / (Σ atoms · time), per atom per τ; H* = H − h_E · A · τ_block.
  Source S   = Σ_{r < r_e} H*_D / time (r_e = 1.2 R_v = 9.6 σ), kT/τ.
  Release    j(r) = −H*_D(r) / (time · area(r)) per σ² per τ, normalised p = j / S.
  Reach ℓ    the diffusion length of the 2D diffusion–relaxation model p(r) = a · g(r; ℓ), with
             g = Σ over vents and periodic images of K0(|x − v| / ℓ), averaged over each bin,
             fitted by area-weighted least squares over r ∈ [9.6, 39.2) σ (d = r − r_e ∈ [0, 29.6)).
  Per chemistry: ℓ_c fitted to its own profile (ℓ_c = 0 if its source is not detected, z < 3), CI by
  block bootstrap over the 12 time blocks. Decision statistic: the stratum-weighted MEDIAN of ℓ_c over
  the selected chemistries, CI by stratified chemistry bootstrap (10 000). The energy-weighted pooled-
  profile fit is reported as a descriptive check (it is mixture-sensitive, so it does not decide).
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ENGINE = HERE.parent
REPO = ENGINE.parent
RUNS = REPO / "runs"
BIN = ENGINE / "target" / "release" / ("ark-engine.exe" if sys.platform == "win32" else "ark-engine")
EXP_DIR = REPO / "lab" / "experiments" / "exp-010b-drive-reach-direct"
EXP003_RESULT = REPO / "lab" / "experiments" / "exp-003-chemistry-map-pilot" / "result.json"
LOG_ROOT = ENGINE / "runs" / "exp010b-logs"
STATUS = ENGINE / "runs" / "exp010b-runner.json"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ---- preregistered constants (README "Setup" / "Measurements" / "Pass / fail thresholds")
SELECT_SEED = 10102                 # numpy PCG64 seed of the stratified draw
STRATA = ("gas", "clusters-T1", "clusters-T2", "clusters-T3")   # T1 lowest exp-003 Break D/E ratio tertile
N_PER_STRATUM = {"gas": 2, "clusters-T1": 3, "clusters-T2": 3, "clusters-T3": 4}
LONG_SEEDS = (1109, 1015)           # exp-003 metrics.samples[0:2]: its own "most driven-organised" ranking
START_STEP = 700_000                # exp-003 final state
WINDOW_STEPS = 300_000              # 300 τ (D, E, M)
LONG_STEPS = 4_300_000              # long runs: to 5000 τ in total
M_DISCARD_STEPS = 100_000           # M: the first 100 τ relax from the D state; analysed: last 200 τ
HIST_EVERY = 25_000                 # one block = 25 τ (12 blocks per main run)
PROFILE_EVERY = 1_000               # host radial profile every τ
N_OBS = 1_000
HIST_W = 0.4                        # σ; r_e = 9.6 = 24 bins
HIST_BINS = 141                     # r < 56.4 σ (farthest point from every vent: 55.9 σ)
R_V = 8.0
R_E = 1.2 * R_V                     # T = T0 exactly beyond (spec §7.1)
FIT_R = (9.6, 39.2)                 # fit range in r (σ): d ∈ [0, 29.6); L/4 = 39.53 (Voronoi limit)
ELL_GRID = np.geomspace(0.5, 60.0, 241)
ELL_S = 4.7                         # ℓ at which 64 × R_v = 2 (equal vent area) covers 25 % of the T0 area (4.683)
ELL_L = 9.4                         # ℓ at which 16 × R_v = 4 covers 25 % (9.368)
ELL_PERVASIVE = 18.7                # ℓ at which the current 4 × R_v = 8 layout already covers 25 % (18.729)
COVERAGE = 0.25
SOURCE_Z = 3.0                      # a chemistry enters the pooled shape if S / SE(S) ≥ 3
NEAR_D = 10.0                       # G1 near-release band d ∈ [0, 10) σ
N_BOOT = 10_000
N_BOOT_CHEM = 4_000
BOOT_SEED = 10103
ALPHA = 0.05                        # pooled two-sided 95 %
ALPHA_G1 = 0.01                     # G1 two-sided 99 %
MIN_CHEM_COUNT = 2                  # "≥ 2 chemistries" for the prior row
LONG_EARLY = (700.0, 1700.0)        # τ windows for the "runs too short" check
LONG_LATE = (4000.0, 5000.0)
LONG_Z = 3.0
ORG = ("mean_size", "n_distinct", "largest_molecule")


# ============================================================================ K0 and geometry
def k0(x):
    """Modified Bessel K0 (Abramowitz & Stegun 9.8.5–9.8.6, |rel err| < 2e-7; checked in selftest)."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    a = x <= 2.0
    xa = x[a]
    t = (xa / 2) ** 2
    u = (xa / 3.75) ** 2
    i0 = 1 + u * (3.5156229 + u * (3.0899424 + u * (1.2067492 + u * (0.2659732 + u * (0.0360768 + u * 0.0045813)))))
    out[a] = -np.log(xa / 2) * i0 + (-0.57721566 + t * (0.42278420 + t * (0.23069756 + t * (
        0.03488590 + t * (0.00262698 + t * (0.00010750 + t * 0.00000740))))))
    xb = x[~a]
    s = 2 / xb
    out[~a] = np.exp(-xb) / np.sqrt(xb) * (1.25331414 + s * (-0.07832358 + s * (0.02189568 + s * (
        -0.01062446 + s * (0.00587872 + s * (-0.00251540 + s * 0.00053208))))))
    return out


def box_L():
    return float(np.float32(math.sqrt(10_000 / 0.4)))


def layout(m, L):
    c = (np.arange(m) + 0.5) * L / m
    return np.array([(x, y) for y in c for x in c])


def field(points, centres, L, ell, r_min):
    """Σ over centres and their 3×3 periodic images of K0(max(r, r_min)/ℓ) at the points."""
    out = np.zeros(len(points))
    for cx, cy in centres:
        dx = points[:, 0] - cx
        dx -= L * np.round(dx / L)
        dy = points[:, 1] - cy
        dy -= L * np.round(dy / L)
        for ix in (-1, 0, 1):
            for iy in (-1, 0, 1):
                out += k0(np.maximum(np.hypot(dx + ix * L, dy + iy * L), r_min) / ell)
    return out


def coverage(m, R, ell, L=None, h=0.25):
    """Fraction of the T = T0 area (outside every r_e = 1.2 R) where the K0 release intensity is ≥ 1/e of
    its value on the vent edge (ring r = r_e), for m × m vents of radius R on the torus."""
    L = L or box_L()
    re = 1.2 * R
    cen = layout(m, L)
    g = (np.arange(int(L / h)) + 0.5) * h
    X, Y = np.meshgrid(g, g, indexing="ij")
    P = np.column_stack([X.ravel(), Y.ravel()])
    dmin = np.full(len(P), np.inf)
    for cx, cy in cen:
        dx = P[:, 0] - cx
        dx -= L * np.round(dx / L)
        dy = P[:, 1] - cy
        dy -= L * np.round(dy / L)
        dmin = np.minimum(dmin, np.hypot(dx, dy))
    out = dmin >= re
    ang = np.linspace(0, 2 * np.pi, 360, endpoint=False)
    ring = np.column_stack([cen[0, 0] + re * np.cos(ang), cen[0, 1] + re * np.sin(ang)]) % L
    I_edge = field(ring, cen, L, ell, re).mean()
    I = field(P[out], cen, L, ell, re)
    return float((I >= I_edge / math.e).mean())


def threshold_ell(m, R, target=COVERAGE, lo=1.0, hi=20.0, tol=0.01):
    for _ in range(40):
        if hi - lo < tol:
            break
        mid = 0.5 * (lo + hi)
        if coverage(m, R, mid) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def bin_edges():
    return np.arange(HIST_BINS + 1) * HIST_W


def bin_areas(L=None):
    """Area of each distance bin {x: r_nearest(x) ∈ [r_k, r_k+1)} for the 4-vent exp-003 layout. Exact
    annuli (4π(r2² − r1²)) where r2 ≤ L/4; a 0.1 σ grid estimate beyond (Voronoi clipping)."""
    L = L or box_L()
    e = bin_edges()
    area = 4 * np.pi * (e[1:] ** 2 - e[:-1] ** 2)
    h = 0.1
    g = (np.arange(int(round(L / h))) + 0.5) * (L / int(round(L / h)))
    cell = (L / int(round(L / h))) ** 2
    cen = layout(2, L)
    counts = np.zeros(HIST_BINS)
    for row in np.array_split(g, 16):
        X, Y = np.meshgrid(g, row, indexing="ij")
        d = np.full(X.shape, np.inf)
        for cx, cy in cen:
            dx = X - cx
            dx -= L * np.round(dx / L)
            dy = Y - cy
            dy -= L * np.round(dy / L)
            d = np.minimum(d, np.hypot(dx, dy))
        counts += np.bincount(np.minimum((d / HIST_W).astype(int), HIST_BINS - 1).ravel(), minlength=HIST_BINS)
    grid_area = counts * cell
    beyond = e[1:] > L / 4
    area[beyond] = grid_area[beyond]
    return area


def fit_bins():
    e = bin_edges()
    return np.where((e[:-1] >= FIT_R[0] - 1e-9) & (e[1:] <= FIT_R[1] + 1e-9))[0]


_G_CACHE = {}


def model_matrix(L=None):
    """G[ℓ, k] = mean over fit bin k (annulus around vent 0; all four vents are equivalent) of
    Σ_{vents, images} K0(r/ℓ): the 2D diffusion–relaxation release profile with sources on the vent edges."""
    L = L or box_L()
    key = round(L, 6)
    if key in _G_CACHE:
        return _G_CACHE[key]
    cen = layout(2, L)
    e = bin_edges()
    ks = fit_bins()
    nr, na = 4, 96
    pts, owner = [], []
    for j, k in enumerate(ks):
        r1, r2 = e[k], e[k + 1]
        u = (np.arange(nr) + 0.5) / nr
        rr = np.sqrt(r1 ** 2 + u * (r2 ** 2 - r1 ** 2))      # equal-area sub-annuli
        aa = (np.arange(na) + 0.5) / na * 2 * np.pi
        R_, A_ = np.meshgrid(rr, aa, indexing="ij")
        pts.append(np.column_stack([cen[0, 0] + (R_ * np.cos(A_)).ravel(), cen[0, 1] + (R_ * np.sin(A_)).ravel()]))
        owner.append(np.full(R_.size, j))
    P = np.concatenate(pts) % L
    own = np.concatenate(owner)
    G = np.zeros((len(ELL_GRID), len(ks)))
    for i, ell in enumerate(ELL_GRID):
        f = field(P, cen, L, ell, R_E)
        G[i] = np.bincount(own, weights=f, minlength=len(ks)) / np.bincount(own, minlength=len(ks))
    _G_CACHE[key] = G
    return G


def fit_ell(Y, w, G):
    """Area-weighted LS fit of y_k ≈ a · G[ℓ, k] over the ℓ grid, a > 0. Y: (..., nbins).
    Returns (ℓ̂, â); ℓ̂ = 0 where no ℓ gives a > 0 (no release beyond the edge)."""
    Y = np.atleast_2d(Y)
    wg = G * w                                   # (nℓ, nk)
    num = Y @ wg.T                               # Σ w g y, (n, nℓ)
    den = (wg * G).sum(1)                        # Σ w g²
    a = num / den
    score = np.where(a > 0, num ** 2 / den, -np.inf)
    best = np.argmax(score, axis=1)
    ok = np.isfinite(score[np.arange(len(Y)), best])
    ell = np.where(ok, ELL_GRID[best], 0.0)
    amp = np.where(ok, a[np.arange(len(Y)), best], 0.0)
    return ell, amp


# ============================================================================ chemistry selection
def load_exp003():
    r = json.loads(EXP003_RESULT.read_text())
    m = r["metrics"]
    rows = []
    for s, lab in m["outcome_labels"].items():
        br = m["D_vs_E"][s]["break_rate"]
        rows.append({"seed": int(s), "class": lab["D"], "break_ratio": br["D"] / br["E"]})
    rows.sort(key=lambda x: x["seed"])
    samples = [x["chem"] for x in m["samples"]]
    return rows, samples


def strata_of(rows):
    """gas; clusters split into tertiles of exp-003's Break-rate ratio D/E (ties by seed). Gel: none exist."""
    out = {"gas": sorted(x["seed"] for x in rows if x["class"] == "gas")}
    cl = sorted([x for x in rows if x["class"] == "clusters"], key=lambda x: (x["break_ratio"], x["seed"]))
    n = len(cl)
    cuts = [0, n // 3, 2 * n // 3, n]
    for t in range(3):
        out[f"clusters-T{t + 1}"] = sorted(x["seed"] for x in cl[cuts[t]:cuts[t + 1]])
    other = [x["seed"] for x in rows if x["class"] not in ("gas", "clusters")]
    if other:
        raise SystemExit(f"unexpected outcome classes for {other}")
    return out


def selection(extension=False):
    """Stratified random draw (PCG64(SELECT_SEED)): a full permutation of each stratum, in STRATA order; the
    main set takes the first N_PER_STRATUM of each, the extension the next N_PER_STRATUM."""
    rows, samples = load_exp003()
    st = strata_of(rows)
    rng = np.random.Generator(np.random.PCG64(SELECT_SEED))
    perm = {s: [int(x) for x in rng.permutation(st[s])] for s in STRATA}
    main, ext = [], []
    for s in STRATA:
        n = N_PER_STRATUM[s]
        main += [(c, s) for c in perm[s][:n]]
        ext += [(c, s) for c in perm[s][n:2 * n]]
    sizes = {s: len(st[s]) for s in STRATA}
    return {"main": main, "extension": ext, "sizes": sizes, "pilot": [main[0], main[-1]],
            "long": list(LONG_SEEDS), "exp003_samples": samples, "strata": st}


# ============================================================================ runs
def plan(which):
    sel = selection()
    runs = []
    chems = {"pilot": sel["pilot"], "main": sel["main"], "extension": sel["extension"]}.get(which)
    if which == "long":
        for c in LONG_SEEDS:
            for cond in ("D", "E"):
                runs.append({"id": f"exp-010b-long-c{c}-{cond}", "chem": c, "cond": cond, "steps": LONG_STEPS,
                             "state": str(RUNS / f"exp-003-c{c}-{cond}" / "final_state"), "no_reactions": False})
        return runs
    if chems is None:
        raise SystemExit(f"unknown set {which}")
    for c, _ in chems:
        for cond in ("D", "E", "M"):
            src = "E" if cond == "E" else "D"
            runs.append({"id": f"exp-010b-c{c}-{cond}", "chem": c, "cond": cond, "steps": WINDOW_STEPS,
                         "state": str(RUNS / f"exp-003-c{c}-{src}" / "final_state"), "no_reactions": cond == "M"})
    return runs


def engine_cmd(r, out=None, hist=True):
    cmd = [str(BIN), "run", "--state", r["state"], "--steps", str(r["steps"]), "--n-obs", str(N_OBS),
           "--run-id", r["id"], "--experiment", "exp-010b", "--out", str(out or RUNS)]
    if hist:
        cmd += ["--rxn-hist-width", str(HIST_W), "--rxn-hist-bins", str(HIST_BINS),
                "--hist-every", str(HIST_EVERY), "--profile-every", str(PROFILE_EVERY)]
    if r["no_reactions"]:
        cmd += ["--no-reactions"]
    return cmd


def run_done(rdir, steps_total):
    p = rdir / "progress.json"
    if not p.exists():
        return False
    try:
        pr = json.loads(p.read_text())
    except Exception:
        return False
    return (pr.get("status") == "done" and int(pr.get("step", -1)) == steps_total
            and (rdir / "rxn_hist.jsonl").exists() and (rdir / "final_state" / "meta.json").exists())


def now_iso():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def cmd_run(which, jobs):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    runs = plan(which)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']}")
    return run_jobs(runs, jobs, engine_cmd, lambda r: run_done(RUNS / r["id"], START_STEP + r["steps"]),
                    LOG_ROOT, STATUS, "exp-010b", which)


def run_jobs(runs, jobs, make_cmd, is_done, log_root, status_path, experiment, which, prepare=None, finish=None,
             log=None):
    """Resumable job runner (shared with exp012a.py): runs whose is_done(r) is true are skipped; an incomplete run
    directory is deleted and restarted from its start state; `jobs` engine processes run concurrently. Optional
    hooks: prepare(r) before a run starts, finish(r) after it completed; log(msg) receives the progress lines."""
    log_root.mkdir(parents=True, exist_ok=True)
    todo = [r for r in runs if not is_done(r)]
    lock = threading.Lock()
    st = {"done": len(runs) - len(todo), "failed": [], "running": []}
    say = log or (lambda msg: print(msg, flush=True))

    def status():
        status_path.write_text(json.dumps({"experiment": experiment, "set": which, "updated": now_iso(),
                                           "jobs": jobs, "total": len(runs), **st}, indent=1))

    queue = list(todo)

    def worker():
        while True:
            with lock:
                if not queue:
                    return
                r = queue.pop(0)
                st["running"].append(r["id"])
                status()
            rdir = RUNS / r["id"]
            shutil.rmtree(rdir, ignore_errors=True)   # an incomplete run restarts from its start state
            t0 = time.time()
            if prepare is not None:
                prepare(r)
            with open(log_root / f"{r['id']}.log", "w") as logf:
                rc = subprocess.call(make_cmd(r), stdout=logf, stderr=subprocess.STDOUT)
            if rc == 0 and finish is not None:
                finish(r)
            ok = rc == 0 and is_done(r)
            with lock:
                st["running"].remove(r["id"])
                if ok:
                    st["done"] += 1
                else:
                    st["failed"].append(r["id"])
                status()
                say(f"[{now_iso()}] {r['id']}: {'done' if ok else f'FAILED rc={rc}'} ({time.time() - t0:.0f}s) "
                    f"{st['done']}/{len(runs)}")

    status()
    ths = [threading.Thread(target=worker) for _ in range(jobs)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    status()
    say(f"finished: {st['done']}/{len(runs)}, failed: {st['failed']}")
    return not st["failed"]


# ============================================================================ smoke (GPU)
def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def cmd_smoke(out, steps, seed):
    """Same start state and seed, histogram off vs on (and the pre-change binary if given by ARK_BASELINE_BIN):
    the final positions, bonds and event counters must hash identically. Reports steps/s and checks that the
    histogram totals equal the metrics.csv event counters."""
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    state = RUNS / f"exp-003-c{seed}-D" / "final_state"
    r = {"state": str(state), "steps": steps, "no_reactions": False}
    variants = [("off", BIN, False), ("on", BIN, True)]
    if os.environ.get("ARK_BASELINE_BIN"):
        variants.insert(0, ("baseline", pathlib.Path(os.environ["ARK_BASELINE_BIN"]), False))
    rep = {"state": str(state), "steps": steps, "variants": {}}
    for name, binary, hist in variants:
        rid = f"smoke-{name}"
        shutil.rmtree(out / rid, ignore_errors=True)
        cmd = engine_cmd({**r, "id": rid}, out=out, hist=hist)
        cmd[0] = str(binary)
        t0 = time.time()
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        wall = time.time() - t0
        fs = out / rid / "final_state"
        ev = json.loads((fs / "events.json").read_text())
        rep["variants"][name] = {"wall_s": round(wall, 2), "steps_per_s": round(steps / wall, 1),
                                 "sha256_pos": sha(fs / "pos.f64"), "sha256_bonds": sha(fs / "bonds.i32"),
                                 "events_totals": ev["totals"]}
    v = rep["variants"]
    ref = v["off"]
    rep["identical"] = all(x["sha256_pos"] == ref["sha256_pos"] and x["sha256_bonds"] == ref["sha256_bonds"]
                           and x["events_totals"] == ref["events_totals"] for x in v.values())
    lines = [json.loads(s) for s in (out / "smoke-on" / "rxn_hist.jsonl").read_text().splitlines()]
    cfg = json.loads((out / "smoke-on" / "config.json").read_text())["rxn_hist"]
    nv, nd = cfg["nvents"], cfg["nbins"]
    cnt = np.array(lines[-1]["cnt"]).reshape(3, nv, nd)
    tot = ref["events_totals"]
    rep["hist_totals_match"] = [int(cnt[0].sum()), int(cnt[1].sum()), int(cnt[2].sum())] == \
        [tot["form"], tot["break"], tot["swap"]]
    du = np.array(lines[-1]["du"], dtype=np.int64).reshape(3, nv, nd).sum((0, 1)) / 2 ** 32
    rep["absorbed_heat_inside_r_e_kT"] = float(du[:24].sum())
    rep["absorbed_heat_outside_kT"] = float(du[24:].sum())
    rep["n_hist_lines"] = len(lines)
    print(json.dumps(rep, indent=1))
    (out / "smoke.json").write_text(json.dumps(rep, indent=1))
    return rep["identical"] and rep["hist_totals_match"]


# ============================================================================ data
class RunData:
    """Block increments of one run. H[b, bin]: nominal heat absorbed by chemistry (kT); A[b, bin]: mean atom count;
    tau[b]: block length (τ); t0[b]: block start time; plus per-kind counts, pair counts and profile sums."""

    def __init__(self, H, A, tau, t0, cnt=None, pair=None, deg=None, ebond=None, atoms_t=None, k=None):
        self.H, self.A, self.tau, self.t0 = H, A, np.asarray(tau, float), np.asarray(t0, float)
        self.cnt, self.pair, self.deg, self.ebond, self.atoms_t, self.k = cnt, pair, deg, ebond, atoms_t, k

    def window(self, t_lo, t_hi):
        m = (self.t0 >= t_lo - 1e-9) & (self.t0 + self.tau <= t_hi + 1e-9)
        f = lambda x: None if x is None else x[m]
        return RunData(self.H[m], self.A[m], self.tau[m], self.t0[m], f(self.cnt), f(self.pair), f(self.deg),
                       f(self.ebond), f(self.atoms_t), self.k)


def load_run(rdir):
    rdir = pathlib.Path(rdir)
    cfg = json.loads((rdir / "config.json").read_text())
    h = cfg["rxn_hist"]
    nv, nd, K = h["nvents"], h["nbins"], h["K"]
    lines = [json.loads(s) for s in (rdir / "rxn_hist.jsonl").read_text().splitlines()]
    step = np.array([x["step"] for x in lines])
    dt = cfg["dt"]
    cnt = np.array([x["cnt"] for x in lines], dtype=np.int64).reshape(len(lines), 3, nv, nd)
    du = np.array([x["du"] for x in lines], dtype=np.int64).reshape(len(lines), 3, nv, nd)
    pair = np.array([x["pair"] for x in lines], dtype=np.int64).reshape(len(lines), 4, K * K, nd)
    dH_du = np.diff(du, axis=0).sum((1, 2)) / 2 ** 32
    dcnt = np.diff(cnt, axis=0).sum(2)
    dpair = np.diff(pair, axis=0)
    # primary: nominal absorbed heat Σ_pairs B_ab · (Form − Break − Swap lost + Swap gained) (README "Measurements")
    Bt = np.array(json.loads((rdir / "final_state" / "meta.json").read_text())["b"], float)
    wB = np.array([Bt[a][b] if a <= b else 0.0 for a in range(K) for b in range(K)])
    net = dpair[:, 0] - dpair[:, 1] - dpair[:, 2] + dpair[:, 3]
    dH = (wB[None, :, None] * net).sum(1)
    prof = [x.get("profile") for x in lines[1:]]
    ns = np.array([p["samples"] for p in prof], float)
    if np.any(ns == 0):
        raise ValueError(f"{rdir}: a block without profile samples")
    at = np.array([p["atoms"] for p in prof], float).reshape(len(prof), nv, K, nd) / ns[:, None, None, None]
    dg = np.array([p["deg"] for p in prof], float).reshape(len(prof), nv, K, nd) / ns[:, None, None, None]
    eb = np.array([p["ebond"] for p in prof], float).reshape(len(prof), nv, K, nd) / ns[:, None, None, None]
    tau = np.diff(step) * dt
    t0 = step[:-1] * dt
    R = RunData(dH, at.sum((1, 2)), tau, t0, dcnt, dpair, dg.sum(1), eb.sum(1), at.sum(1), K)
    R.H_du = dH_du
    return R


# ============================================================================ analysis core
def baseline_rate(E):
    """E's per-atom heat-absorption rate (kT per atom per τ), all space."""
    return E.H.sum() / (E.A * E.tau[:, None]).sum()


def chem_arrays(D, E, area):
    """Per block: baseline-corrected absorbed heat per bin for D and E (kT), and the block lengths."""
    h = baseline_rate(E)
    HD = D.H - h * D.A * D.tau[:, None]
    HE = E.H - h * E.A * E.tau[:, None]
    return HD, HE, h


def chem_stats(HD, HE, tau, area, ks, inner, near):
    """Source S (kT/τ), normalised release profile over the fit bins, G1 quantities, from block sums."""
    T = tau.sum()
    S = HD[:, inner].sum() / T
    p = -HD[:, ks].sum(0) / (T * area[ks]) / S if S != 0 else np.full(len(ks), np.nan)
    gU = HE[:, inner].sum() / T / S if S != 0 else np.nan
    gN = -HE[:, near].sum() / T / S if S != 0 else np.nan
    return S, p, gU, gN


class Analysis:
    def __init__(self, chems, area=None, L=None, quiet=False):
        """chems: list of dicts {seed, stratum, D: RunData, E: RunData, M: RunData|None}; sizes: stratum sizes."""
        self.L = L or box_L()
        self.area = bin_areas(self.L) if area is None else area
        self.G = model_matrix(self.L)
        self.ks = fit_bins()
        e = bin_edges()
        self.inner = np.where(e[1:] <= R_E + 1e-9)[0]
        self.near = np.where((e[:-1] >= R_E - 1e-9) & (e[1:] <= R_E + NEAR_D + 1e-9))[0]
        self.w = self.area[self.ks]
        self.chems = chems
        self.quiet = quiet

    def per_chem(self, rng):
        out = []
        for c in self.chems:
            HD, HE, h = chem_arrays(c["D"], c["E"], self.area)
            tau = c["D"].tau
            S, p, gU, gN = chem_stats(HD, HE, tau, self.area, self.ks, self.inner, self.near)
            nb = len(tau)
            # block bootstrap (time blocks resampled jointly for D and E)
            idx = rng.integers(0, nb, size=(N_BOOT_CHEM, nb))
            Tb = tau[idx].sum(1)
            Sb = HD[:, self.inner].sum(1)[idx].sum(1) / Tb
            relb = (-HD[:, self.ks])[idx].sum(1) / (Tb[:, None] * self.area[self.ks])
            se_S = Sb.std(ddof=1)
            pb = relb / Sb[:, None]
            ell, amp = fit_ell(p, self.w, self.G)
            ellb, _ = fit_ell(np.where(Sb[:, None] > 0, pb, -1.0), self.w, self.G)
            q = ALPHA / len(self.chems)
            T = tau.sum()
            gU_abs = HE[:, self.inner].sum() / T
            gN_abs = -HE[:, self.near].sum() / T
            gUb = HE[:, self.inner].sum(1)[idx].sum(1) / Tb          # same block resamples
            gNb = -HE[:, self.near].sum(1)[idx].sum(1) / Tb
            src = bool(S > 0 and se_S > 0 and S / se_S >= SOURCE_Z)
            out.append({"seed": c["seed"], "stratum": c["stratum"], "S": S, "S_se": se_S, "gU_abs": gU_abs,
                        "gN_abs": gN_abs, "gU_se": gUb.std(ddof=1), "gN_se": gNb.std(ddof=1),
                        "ell_boot": np.where(src, ellb, 0.0),
                        "S_z": S / se_S if se_S > 0 else np.inf, "p": p, "gU": gU, "gN": gN, "h_E": h,
                        "ell": float(ell[0]), "amp": float(amp[0]),
                        "ell_lo_bonf": float(np.quantile(ellb, q)), "ell_hi_bonf": float(np.quantile(ellb, 1 - q)),
                        "ell_ci95": [float(np.quantile(ellb, 0.025)), float(np.quantile(ellb, 0.975))]})
        return out

    def run(self, sizes, seed=BOOT_SEED):
        rng = np.random.Generator(np.random.PCG64(seed))
        pc = self.per_chem(rng)
        n_c = len(pc)
        strata = sorted({c["stratum"] for c in pc})
        # stratum weights: population share / number sampled (README "Measurements")
        n_in = {s: sum(1 for c in pc if c["stratum"] == s) for s in strata}
        tot = sum(sizes[s] for s in strata)
        wt = np.array([sizes[c["stratum"]] / tot / n_in[c["stratum"]] for c in pc])
        src = np.array([c["S_z"] >= SOURCE_Z and c["S"] > 0 for c in pc])
        P = np.array([c["p"] for c in pc])
        gU = np.array([c["gU"] for c in pc])
        gN = np.array([c["gN"] for c in pc])
        # chemistry bootstrap: resample the selected chemistries with replacement (unstratified, each keeps its
        # stratum weight; more conservative than resampling within strata of 2–4)
        pick = rng.integers(0, n_c, size=(N_BOOT, n_c))
        B = np.zeros((N_BOOT, n_c))
        for j in range(n_c):
            np.add.at(B, (np.arange(N_BOOT), pick[:, j]), 1.0)

        def wmean(X, mask):
            ww = wt * mask
            num = (B * ww) @ X
            den = (B * ww).sum(1)
            pt = (ww @ X) / ww.sum() if ww.sum() > 0 else np.full(X.shape[1:], np.nan)
            with np.errstate(invalid="ignore", divide="ignore"):
                return pt, num / den[:, None] if X.ndim == 2 else num / den

        # G1: E-twin null (absolute, kT/τ). Under the null every chemistry's E mean is exactly 0, so the
        # stratum-weighted mean is tested against its within-chemistry (block bootstrap) SE: |z| ≤ z_{0.995}.
        g1 = {}
        zc = 2.5758293035489004
        for name, key in (("E_vent_uptake", "gU"), ("E_near_release", "gN")):
            x = np.array([c[key + "_abs"] for c in pc])
            se = np.array([c[key + "_se"] for c in pc])
            m_ = (wt @ x) / wt.sum()
            s_ = math.sqrt((wt ** 2 @ se ** 2)) / wt.sum()
            z = m_ / s_ if s_ > 0 else 0.0
            g1[name] = {"point_kT_per_tau": float(m_), "se": float(s_), "z": float(z),
                        "ci99": [float(m_ - zc * s_), float(m_ + zc * s_)], "pass": bool(abs(z) <= zc)}
        g1_pass = all(v["pass"] for v in g1.values())
        # calibration (descriptive): fraction of chemistries whose own E vent-uptake |z| > 2 (≈ 5 % expected)
        zs = np.array([c["gU_abs"] / c["gU_se"] for c in pc if c["gU_se"] > 0])
        g1["calibration_frac_abs_z_gt_2"] = float(np.mean(np.abs(zs) > 2)) if len(zs) else None
        Sabs = np.array([c["S"] for c in pc])
        ptS, bsS = wmean(Sabs[:, None], np.ones(n_c))
        g1["scale_D_source_kT_per_tau"] = float(ptS[0])
        # decision statistic: stratum-weighted median of ℓ_c (0 where the source is not detected)
        ell_c = np.where(src, [c["ell"] for c in pc], 0.0)
        order = np.argsort(ell_c, kind="stable")
        es = ell_c[order]

        def wmedian(W):
            W = np.atleast_2d(W)[:, order]
            cw = np.cumsum(W, 1) / W.sum(1, keepdims=True)
            return es[np.argmax(cw >= 0.5 - 1e-12, axis=1)]

        med = float(wmedian(wt)[0])
        # chemistry bootstrap of the point estimates (valid whatever the within-chemistry noise structure: the
        # spread of the ℓ_c already contains it)
        vals = ell_c[pick]
        wts = wt[pick]
        o2 = np.argsort(vals, axis=1, kind="stable")
        vs = np.take_along_axis(vals, o2, 1)
        cw = np.cumsum(np.take_along_axis(wts, o2, 1), 1)
        cw /= cw[:, -1:]
        bmed = vs[np.arange(N_BOOT), np.argmax(cw >= 0.5 - 1e-12, axis=1)]
        lo, hi = np.quantile(bmed, [ALPHA / 2, 1 - ALPHA / 2])
        res = {"per_chem": [{k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in c.items() if k != "ell_boot"}
                            for c in pc],
               "weights": wt.tolist(), "n_sources": int(src.sum()),
               "gates": {"G1": {"pass": g1_pass, **g1}},
               "median": {"ell": med, "ell_lo": float(lo), "ell_hi": float(hi), "ell_c": ell_c.tolist()}}
        # descriptive: energy-weighted pooled profile fit (chemistries with a detected source)
        if src.sum() >= 2:
            pt, bs = wmean(P, src.astype(float))
            ell_pt, amp_pt = fit_ell(pt, self.w, self.G)
            good = np.all(np.isfinite(bs), axis=1)
            ell_b, _ = fit_ell(bs[good], self.w, self.G)
            plo, phi = np.quantile(ell_b, [ALPHA / 2, 1 - ALPHA / 2])
            res["pooled_profile_fit"] = {"ell": float(ell_pt[0]), "amp": float(amp_pt[0]), "ell_lo": float(plo),
                                         "ell_hi": float(phi), "profile": pt.tolist(),
                                         "profile_ci95": np.quantile(bs[good], [0.025, 0.975], 0).tolist()}
        # a "long-reach chemistry": source detected and point estimate ℓ̂_c ≥ ℓ_L (= 2 ℓ_S); an effect-size rule,
        # its false-positive rate is checked in the selftest
        res["long_chems"] = [c["seed"] for c in pc if c["S_z"] >= SOURCE_Z and c["S"] > 0 and c["ell"] >= ELL_L]
        res["undetected_sources"] = [c["seed"] for c in pc if not (c["S_z"] >= SOURCE_Z and c["S"] > 0)]
        res["n_long_chems"] = len(res["long_chems"])
        res["decision"] = decide(res)
        return res


ACTIONS = {
    1: "Gate G1 fails (E-twin null): do not interpret. Fix the pipeline once (Deviations), re-analyse. If it "
       "cannot be fixed, nothing from exp-010b is used: run exp-011a small-vent arm as the default next step.",
    2: "Pervasive: §3.5 prior review first; exp-012 only if that review finds nothing. Rewrite STRATEGY diagnosis.",
    3: "Useful reach: exp-011a (vent geometry, no law change).",
    4: "Prior-dominated: §3.5 prior review aimed at the traits of the long-reach chemistries; 011a and 012 wait.",
    5: "Short reach or no coupling: exp-012 (energy-carrier law; ADR-0005 path, Track A existence proof first).",
    6: "Ambiguous: one extension (12 more chemistries, same rule); then the same table. If still row 6: "
       "exp-011a small-vent arm, with ℓ_hi recorded as the upper bound.",
}


def decide(res):
    """README "Outcome → action": rows checked in order, the first that applies decides."""
    if not res["gates"]["G1"]["pass"]:
        return {"row": 1, "action": ACTIONS[1]}
    md = res["median"]
    if md["ell_lo"] >= ELL_PERVASIVE:
        return {"row": 2, "action": ACTIONS[2]}
    if md["ell_lo"] >= ELL_S:
        arm = "standard arm (16 × R_v = 4, plus the 4 × R_v = 8 reference)" if md["ell_lo"] >= ELL_L else \
            "small-vent arm (64 × R_v = 2 and 16 × R_v = 4, plus the 4 × R_v = 8 reference)"
        return {"row": 3, "action": ACTIONS[3] + " " + arm, "arm": arm}
    if md["ell_hi"] < ELL_S:
        if res["n_long_chems"] >= MIN_CHEM_COUNT:
            return {"row": 4, "action": ACTIONS[4]}
        return {"row": 5, "action": ACTIONS[5]}
    return {"row": 6, "action": ACTIONS[6]}


# ============================================================================ long runs ("too short")
def org_series(rdir):
    import csv
    rows = list(csv.DictReader(open(pathlib.Path(rdir) / "metrics.csv")))
    t = np.array([float(r["time"]) for r in rows])
    N = 10_000
    ms = N / np.array([float(r["n_molecules"]) for r in rows])
    nd = np.array([float(r["n_distinct"]) for r in rows])
    lg = np.array([float(r["largest_molecule"]) for r in rows])
    return t, {"mean_size": ms, "n_distinct": nd, "largest_molecule": lg}


def block_mean_se(x, nblocks=20):
    b = np.array([v.mean() for v in np.array_split(x, nblocks)])
    return b.mean(), b.std(ddof=1) / math.sqrt(nblocks)


def long_check(dD, dE, analysis, early=LONG_EARLY, late=LONG_LATE, nblocks=20):
    """dD/dE: run dirs of one long chemistry. Organisation D − E in the early and late windows; growth z;
    and ℓ̂ in each window (descriptive + threshold-crossing flag)."""
    tD, oD = org_series(dD)
    tE, oE = org_series(dE)
    out = {"org": {}, "flag": False}
    for m in ORG:
        dd = {}
        for nm, (a, b) in (("early", early), ("late", late)):
            mD, sD = block_mean_se(oD[m][(tD > a) & (tD <= b)], nblocks)
            mE, sE = block_mean_se(oE[m][(tE > a) & (tE <= b)], nblocks)
            dd[nm] = (mD - mE, math.hypot(sD, sE))
        g = dd["late"][0] - dd["early"][0]
        se = math.hypot(dd["late"][1], dd["early"][1])
        z = g / se if se > 0 else 0.0
        out["org"][m] = {"early": dd["early"], "late": dd["late"], "growth": g, "z": z}
        out["flag"] |= abs(z) > LONG_Z
    D, E = load_run(dD), load_run(dE)
    ell = {}
    for nm, (a, b) in (("early", early), ("late", late)):
        Dw, Ew = D.window(a, b), E.window(a, b)
        HD, HE, _ = chem_arrays(Dw, Ew, analysis.area)
        S, p, _, _ = chem_stats(HD, HE, Dw.tau, analysis.area, analysis.ks, analysis.inner, analysis.near)
        ell[nm] = {"S": S, "ell": float(fit_ell(p, analysis.w, analysis.G)[0][0]) if S > 0 else 0.0}
    out["ell"] = ell
    out["ell_crosses_S"] = bool(ell["early"]["ell"] < ELL_S <= ell["late"]["ell"])
    out["flag"] |= out["ell_crosses_S"]
    return out


# ============================================================================ descriptive (not decision inputs)
def descriptive(chems):
    """Pooled (unweighted) per-atom profiles by r-bin: turnover D/E, density D/E and M/E, saturation."""
    out = {}

    def per_atom(R, x):
        return x.sum(0) / np.maximum(R.A.sum(0), 1e-9)

    import warnings
    warnings.filterwarnings("ignore", message="Mean of empty slice")
    tD = np.array([per_atom(c["D"], c["D"].cnt.sum(1)) for c in chems])
    tE = np.array([per_atom(c["E"], c["E"].cnt.sum(1)) for c in chems])
    with np.errstate(invalid="ignore", divide="ignore"):
        out["turnover_ratio_D_E"] = np.nanmean(tD / tE, 0).tolist()
        out["density_ratio_D_E"] = np.nanmean([c["D"].A.mean(0) / c["E"].A.mean(0) for c in chems], 0).tolist()
        Ms = [c for c in chems if c.get("M") is not None]
        if Ms:
            out["density_ratio_M_E"] = np.nanmean([c["M"].A.mean(0) / c["E"].A.mean(0) for c in Ms], 0).tolist()
        out["deg_per_atom"] = {k: np.nanmean([c[k].deg.sum(0).sum(0) / np.maximum(c[k].A.sum(0), 1e-9)
                                              for c in chems if c.get(k) is not None], 0).tolist()
                               for k in ("D", "E", "M")}
    return out


# ============================================================================ analyze command
def load_set(which, need_m=False):  # M is descriptive only (README; review R3)
    sel = selection()
    chems = list(sel["main"]) if which in ("main", "main+extension") else list(sel["pilot"])
    if which == "main+extension":
        chems += sel["extension"]
    out = []
    for c, s in chems:
        d = {"seed": c, "stratum": s, "D": load_run(RUNS / f"exp-010b-c{c}-D"), "E": load_run(RUNS / f"exp-010b-c{c}-E")}
        mdir = RUNS / f"exp-010b-c{c}-M"
        if mdir.exists() and run_done(mdir, START_STEP + WINDOW_STEPS):
            M = load_run(mdir)
            d["M"] = M.window((START_STEP + M_DISCARD_STEPS) / 1000.0, 1e9)
        elif need_m:
            raise SystemExit(f"{mdir} missing or incomplete")
        out.append(d)
    return out, sel["sizes"]


def git_commit():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return None


def pilot_sources(chems, an, seed=BOOT_SEED):
    """README "Pilot": each chemistry's source S, its block-bootstrap z, the E baseline and the block count; no ℓ."""
    rng = np.random.Generator(np.random.PCG64(seed))
    diag = []
    for c in chems:
        HD, HE, h = chem_arrays(c["D"], c["E"], an.area)
        tau = c["D"].tau
        S = HD[:, an.inner].sum() / tau.sum()
        idx = rng.integers(0, len(tau), size=(N_BOOT_CHEM, len(tau)))
        Sb = HD[:, an.inner].sum(1)[idx].sum(1) / tau[idx].sum(1)
        diag.append({"seed": c["seed"], "stratum": c["stratum"], "S": S, "S_z": S / Sb.std(ddof=1),
                     "h_E_per_atom_tau": h, "blocks": len(tau)})
    return diag


def cmd_analyze(which, pilot, out_dir):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    chems, sizes = load_set("pilot" if pilot else which)
    an = Analysis(chems)
    if pilot:
        # pilot: diagnostics only (README "Pilot"): source z per chemistry, histogram sanity, steps/s; no ℓ
        diag = pilot_sources(chems, an)
        rep = {"pilot": diag, "stop_rule_double_window": any(d["S_z"] < 5 for d in diag)}
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "pilot-diagnostics.json").write_text(json.dumps(rep, indent=1))
        print(json.dumps(rep, indent=1))
        return
    res = an.run(sizes)
    res["descriptive"] = descriptive(chems)
    long = {}
    for c in LONG_SEEDS:
        dD, dE = RUNS / f"exp-010b-long-c{c}-D", RUNS / f"exp-010b-long-c{c}-E"
        if run_done(dD, START_STEP + LONG_STEPS) and run_done(dE, START_STEP + LONG_STEPS):
            long[str(c)] = long_check(dD, dE, an)
    res["long"] = long
    res["too_short_flag"] = any(v["flag"] for v in long.values()) if long else None
    doc = {"id": "exp-010b", "title": "Drive reach, direct measurement", "spec_version": "v0.2.3",
           "set": which, "analysis_git_commit": git_commit(),
           "constants": {"ELL_S": ELL_S, "ELL_L": ELL_L, "ELL_PERVASIVE": ELL_PERVASIVE, "R_E": R_E, "FIT_R": FIT_R,
                         "HIST_W": HIST_W, "SOURCE_Z": SOURCE_Z, "N_BOOT": N_BOOT,
                         "BOOT_SEED": BOOT_SEED, "ALPHA": ALPHA, "ALPHA_G1": ALPHA_G1},
           "bins": {"edges": bin_edges().tolist(), "area": an.area.tolist(), "fit_bins": an.ks.tolist()},
           **res, "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(doc, indent=1, default=float))
    try:
        plots(doc, out_dir / "media")
    except Exception as e:   # plots are not decision inputs
        print(f"plots failed: {e}")
    print(json.dumps({"decision": res["decision"], "gates": res["gates"], "median": res["median"],
                      "too_short_flag": res["too_short_flag"]}, indent=1, default=float))


def plots(doc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    e = np.array(doc["bins"]["edges"])
    ks = np.array(doc["bins"]["fit_bins"])
    d = 0.5 * (e[ks] + e[ks + 1]) - R_E
    if "pooled_profile_fit" in doc:
        pl = doc["pooled_profile_fit"]
        fig, ax = plt.subplots(figsize=(6, 4))
        lo, hi = np.array(pl["profile_ci95"])
        ax.fill_between(d, lo, hi, color="0.85", label="95% CI (chemistry bootstrap)")
        ax.plot(d, pl["profile"], "k.-", label="pooled release / source")
        G = model_matrix()
        i = int(np.argmin(abs(ELL_GRID - pl["ell"]))) if pl["ell"] > 0 else None
        if i is not None:
            ax.plot(d, pl["amp"] * G[i], "r-", label=f"K0 fit, ℓ = {pl['ell']:.2f} σ")
        ax.axhline(0, color="0.5", lw=0.5)
        ax.set_xlabel("d = r − r_e (σ)")
        ax.set_ylabel("heat released per σ² per τ / vent uptake")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(media / "release_profile.png", dpi=120)
        plt.close(fig)
    pc = doc["per_chem"]
    fig, ax = plt.subplots(figsize=(6, 4))
    for i, c in enumerate(pc):
        ax.errorbar([c["ell"]], [i], xerr=[[max(c["ell"] - c["ell_ci95"][0], 0)], [max(c["ell_ci95"][1] - c["ell"], 0)]],
                    fmt="o", color="k" if c["S_z"] >= SOURCE_Z else "0.6")
    ax.axvline(ELL_S, color="r", ls="--", lw=0.8)
    ax.axvline(ELL_L, color="r", ls=":", lw=0.8)
    ax.set_yticks(range(len(pc)), [f"{c['seed']} ({c['stratum']})" for c in pc], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("ℓ (σ), 95% block-bootstrap CI; grey = source not detected")
    fig.tight_layout()
    fig.savefig(media / "per_chem_ell.png", dpi=120)
    plt.close(fig)


# ============================================================================ selftest (known answers)
VAR_Y_PER_ATOM = 29.0     # kT² per atom: stored-bond fluctuation, measured on the c1001 E calibration run
VAR_W_PER_ATOM_TAU = 0.1  # kT² per atom per τ: white part (assumed small; the block sums telescope)


def synth_chem(seed, ell, S, rng, area, L, nb=12, tau=25.0, h=0.0003, e_artefact=0.0, noise=1.0, f_out=0.8):
    """Synthetic D/E pair: vent uptake S (kT/τ) inside r_e, a fraction f_out released beyond r_e with the K0
    profile of diffusion length ℓ, a small per-atom background h, and the measured noise structure: block
    increments x_b = Y_b − Y_{b−1} + white, with Y a bounded stored-bond fluctuation (variance ∝ atoms).
    e_artefact injects a fake vent uptake (fraction of S) into E."""
    e = bin_edges()
    rc = 0.5 * (e[:-1] + e[1:])
    nd = HIST_BINS
    A = 0.4 * area
    cen = layout(2, L)
    pts = np.column_stack([cen[0, 0] + rc, np.full(nd, cen[0, 1])]) % L
    rel = np.where(rc >= R_E, field(pts, cen, L, ell, R_E), 0.0) if ell > 0 else np.zeros(nd)
    rel_tot = (rel * area).sum()
    rel_frac = rel * area / rel_tot if rel_tot > 0 else rel
    up = np.where(e[1:] <= R_E + 1e-9, area, 0.0)
    up_frac = up / up.sum()
    mean = S * tau * (up_frac - f_out * rel_frac)

    def blocks(mu, extra=0.0):
        Y = rng.normal(0, 1, (nb + 1, nd)) * np.sqrt(noise * VAR_Y_PER_ATOM * A)
        W = rng.normal(0, 1, (nb, nd)) * np.sqrt(noise * VAR_W_PER_ATOM_TAU * A * tau)
        H = mu + h * A * tau + np.diff(Y, axis=0) + W
        if extra:
            H = H + extra * S * tau * up_frac
        return H

    HD = blocks(mean)
    HE = blocks(np.zeros(nd), e_artefact)
    Ab = np.tile(A, (nb, 1))
    t = np.arange(nb) * tau
    return RunData(HD, Ab, [tau] * nb, t), RunData(HE, Ab.copy(), [tau] * nb, t)


def cmd_selftest(quick=False):
    t0 = time.time()
    ok = True

    def check(name, cond, info=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}", flush=True)

    # K0 against quadrature
    tt = np.linspace(0, 14, 400001)
    errs = [abs(k0(np.array([x]))[0] / np.trapezoid(np.exp(-x * np.cosh(tt)), tt) - 1) for x in (0.05, 0.5, 1.9, 2.1, 6, 15)]
    check("K0 vs quadrature", max(errs) < 2e-7, f"max rel err {max(errs):.1e}")
    L = box_L()
    area = bin_areas(L)
    e = bin_edges()
    exact = 4 * np.pi * (e[1:] ** 2 - e[:-1] ** 2)
    inside = e[1:] <= L / 4
    check("bin areas: grid = exact annuli below L/4", np.allclose(area[inside], exact[inside]), "")
    check("bin areas sum to L²", abs(area.sum() / L ** 2 - 1) < 2e-3, f"{area.sum() / L ** 2:.5f}")
    # selection is deterministic, stratified, disjoint
    s1, s2 = selection(), selection()
    check("selection deterministic", s1["main"] == s2["main"] and s1["extension"] == s2["extension"])
    m = [c for c, _ in s1["main"]]
    x = [c for c, _ in s1["extension"]]
    check("selection sizes", len(m) == 12 and len(x) == 12 and not set(m) & set(x), f"main {m}")
    # thresholds (slow): the README's ℓ_S, ℓ_L reproduce
    if not quick:
        ls, ll, lp = threshold_ell(8, 2.0), threshold_ell(4, 4.0), threshold_ell(2, 8.0, hi=40.0)
        check("ℓ_S reproduces README", abs(ls - ELL_S) <= 0.06, f"{ls:.3f} vs {ELL_S}")
        check("ℓ_L reproduces README", abs(ll - ELL_L) <= 0.06, f"{ll:.3f} vs {ELL_L}")
        check("ℓ_P reproduces README", abs(lp - ELL_PERVASIVE) <= 0.06, f"{lp:.3f} vs {ELL_PERVASIVE}")
    # fit recovers injected ℓ on noise-free model profiles
    G = model_matrix(L)
    ks = fit_bins()
    for ell in (1.5, 3.0, 6.0, 12.0):
        i = int(np.argmin(abs(ELL_GRID - ell)))
        got, _ = fit_ell(3.0 * G[i], area[ks], G)
        check(f"noise-free fit ℓ = {ell}", abs(got[0] - ELL_GRID[i]) < 1e-9, f"got {got[0]:.3f}")
    sizes = {"gas": 12, "clusters-T1": 36, "clusters-T2": 36, "clusters-T3": 36}
    strata = ["gas"] * 2 + ["clusters-T1"] * 3 + ["clusters-T2"] * 3 + ["clusters-T3"] * 4

    def scenario(name, ells, Ss, expect_row, e_art=0.0, arm=None, noise=1.0):
        rng = np.random.Generator(np.random.PCG64(zlib.crc32(name.encode())))
        chems = []
        for i, (ell, S) in enumerate(zip(ells, Ss)):
            D, E = synth_chem(1000 + i, ell, S, rng, area, L, e_artefact=e_art, noise=noise)
            chems.append({"seed": 1000 + i, "stratum": strata[i], "D": D, "E": E})
        res = Analysis(chems, area=area, L=L, quiet=True).run(sizes)
        pl = res["median"]
        info = f"row {res['decision']['row']} ℓ̂ {pl.get('ell', float('nan')):.2f} [{pl.get('ell_lo', float('nan')):.2f}, " \
               f"{pl.get('ell_hi', float('nan')):.2f}] G1 {res['gates']['G1']['pass']} n_src {res['n_sources']} " \
               f"long {res['long_chems']}"
        good = res["decision"]["row"] == expect_row and (arm is None or arm in res["decision"].get("arm", ""))
        check(f"scenario {name}: expect row {expect_row}{' ' + arm if arm else ''}", good, info)
        return res

    n = 12
    Sr = list(np.linspace(6.0, 20.0, n))       # vent uptakes around the c1001 calibration value (13.7 kT/τ)
    scenario("short ℓ = 2", [2.0] * n, Sr, 5)
    r = scenario("intermediate ℓ = 6", [6.0] * n, Sr, 3, arm="small-vent")
    check("intermediate: CI covers 6", r["median"]["ell_lo"] <= 6.0 <= r["median"]["ell_hi"],
          f"[{r['median']['ell_lo']:.2f}, {r['median']['ell_hi']:.2f}]")
    scenario("long ℓ = 14", [14.0] * n, Sr, 3, arm="standard")
    scenario("pervasive ℓ = 60", [60.0] * n, [40.0] * n, 2)
    scenario("prior-dominated: 10 × ℓ 1.5, 2 × ℓ 14", [1.5] * 10 + [14.0] * 2, Sr, 4)
    scenario("E artefact (fake vent uptake in E, 30 % of S)", [2.0] * n, Sr, 1, e_art=0.3)
    scenario("no coupling (S = 0)", [2.0] * n, [0.0] * n, 5)
    scenario("mixed sources: 10 × S = 0, 2 × ℓ = 6", [6.0] * n, [0.0] * 10 + [14.0] * 2, 5)
    scenario("just below the threshold: ℓ = 4.5 (ℓ_S = 4.7), 3× noise", [4.5] * n, Sr, 6, noise=3.0)
    # G1 calibration: false-fail rate on pure-null E twins (expected ≈ 1 % at the 99 % level; conservative ≤)
    fails = 0
    for k in range(40):
        rng = np.random.Generator(np.random.PCG64(777 + k))
        chems = []
        for i in range(n):
            D, E = synth_chem(i, 3.0, Sr[i], rng, area, L)
            chems.append({"seed": i, "stratum": strata[i], "D": D, "E": E})
        fails += not Analysis(chems, area=area, L=L, quiet=True).run(sizes)["gates"]["G1"]["pass"]
    check("G1 false-fail rate on null twins ≤ 5 % (40 trials)", fails <= 2, f"{fails}/40")
    # long-chemistry rule: false positives with true ℓ = 2 (row 4 needs ≥ 2 of 12) and power at ℓ = 14
    fp, fp2, hit = 0, 0, 0
    for k in range(40):
        rng = np.random.Generator(np.random.PCG64(999 + k))
        chems = []
        for i in range(n):
            ell_i = 14.0 if i == 11 else ELL_S * 0.999   # 11 chemistries just below ℓ_S, one at 14
            D, E = synth_chem(i, ell_i, Sr[i], rng, area, L)
            chems.append({"seed": i, "stratum": strata[i], "D": D, "E": E})
        lc = Analysis(chems, area=area, L=L, quiet=True).run(sizes)["long_chems"]
        fp += sum(1 for x in lc if x != 11)
        fp2 += sum(1 for x in lc if x != 11) >= 2
        hit += 11 in lc
    check("long rule: P(≥ 2 false long chemistries at ℓ = 0.999 ℓ_S) ≤ 5 %", fp2 <= 2,
          f"{fp2}/40 trials; {fp} false of {40 * 11}")
    check("long rule: power at ℓ = 14, S = 20 ≥ 80 %", hit >= 32, f"{hit}/40")
    print(f"selftest {'PASSED' if ok else 'FAILED'} ({time.time() - t0:.0f}s)")
    return ok


# ============================================================================ CLI
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("select")
    sub.add_parser("thresholds")
    p = sub.add_parser("selftest")
    p.add_argument("--quick", action="store_true", help="skip the slow threshold recomputation")
    p = sub.add_parser("smoke")
    p.add_argument("--out", required=True)
    p.add_argument("--steps", type=int, default=20_000)
    p.add_argument("--seed", type=int, default=1001)
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=["pilot", "main", "long", "extension"])
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--set", default="main", choices=["main", "main+extension"])
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "select":
        s = selection()
        print(json.dumps({k: s[k] for k in ("main", "extension", "pilot", "long", "sizes", "exp003_samples")}, indent=1))
    elif a.cmd == "thresholds":
        for m, R in ((8, 2.0), (4, 4.0), (2, 8.0)):
            ell = threshold_ell(m, R, hi=40.0)
            print(f"{m * m} vents R_v = {R}: 25% coverage at ℓ = {ell:.3f} σ; coverage of 4 × R_v = 8 there: "
                  f"{coverage(2, 8.0, ell):.3f}")
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest(a.quick) else 1)
    elif a.cmd == "smoke":
        sys.exit(0 if cmd_smoke(a.out, a.steps, a.seed) else 1)
    elif a.cmd == "run":
        sys.exit(0 if cmd_run(a.set, a.jobs) else 1)
    elif a.cmd == "status":
        print(STATUS.read_text() if STATUS.exists() else "no runner status")
    elif a.cmd == "analyze":
        cmd_analyze(a.set, a.pilot, a.out)


if __name__ == "__main__":
    main()
