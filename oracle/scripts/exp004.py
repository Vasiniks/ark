"""exp-004 "Is chemistry 1004's compartment real, repeatable and persistent?" — runs and analysis
as preregistered in lab/experiments/exp-004-first-compartment/README.md (spec v0.2.3, detector
ADR-0016: bond walls, 0.25σ grid, 8-connected empty space, min area 20σ²).

    python scripts/exp004.py run --workers 8      # the 8 oracle runs (1 numba thread each), resumable
    python scripts/exp004.py status
    python scripts/exp004.py analyze              # result.json + media/ (when every run is done)
    python scripts/exp004.py all --quick          # smoke version -> runs/exp-004-quick-*

Setup (README "Setup"):
  chemistry seed 1004, N = 10⁴, density 0.4, L = sqrt(N/0.4) rounded to f32, Δt = 0.001,
  k_att = 100 (p_att = 0.1). Initial state = the exp-003 export engine/runs/exp003-init/c1004-D
  (oracle initial-state code with run seed 1, positions rounded to f32, no bonds); `run`
  regenerates it with the oracle code and asserts it is identical before using it. D and E use
  the same initial state; D = 4 vents T_v = 3, R_v = 8 at (L/4, L/4), (3L/4, L/4), (L/4, 3L/4),
  (3L/4, 3L/4); E = the same vents with T_v = 1 (vents taken from the c1004-D/E exports).
  Run seeds 1..4 set the dynamics (MOVE and reaction keys) only, as `ark-engine --run-seed`.
  7x10⁵ steps (700 τ); metrics every 1000 steps; bond + position snapshots every 5000 steps
  (oracle --snapshot-every, engine format: 141 snapshots incl. step 0); D runs render a frame
  every 5000 steps (480 px). Run ids exp-004-c1004-s<seed>-<D|E>, progress experiment "exp-004".

Analysis (README "Measurements"), see `analyze` below for the exact definitions.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import multiprocessing as mp
import os
import pathlib
import sys
import time
import traceback

HERE = pathlib.Path(__file__).resolve().parent
ORACLE = HERE.parent
REPO = ORACLE.parent
sys.path.insert(0, str(ORACLE))
sys.path.insert(0, str(HERE))

EXP_ID = "exp-004"
TITLE = "Is chemistry 1004's compartment real, repeatable and persistent?"
EXP_DIR = REPO / "lab" / "experiments" / "exp-004-first-compartment"
INIT = REPO / "engine" / "runs" / "exp003-init"
RUNS = REPO / "runs"
CHEM = 1004
N_ATOMS = 10_000
DENSITY = 0.4
DT = 0.001
SEEDS = (1, 2, 3, 4)


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        self.prefix = "exp-004-quick" if quick else "exp-004"
        self.experiment = "exp-004-quick" if quick else "exp-004"
        self.steps = 4000 if quick else 700_000
        self.snap = 1000 if quick else 5000
        self.render = 1000 if quick else 5000
        self.obs = 500 if quick else 1000
        self.seeds = (1, 2) if quick else SEEDS

    def run_id(self, seed, cond):
        return f"{self.prefix}-c{CHEM}-s{seed}-{cond}"

    def runs(self):
        return [{"id": self.run_id(s, c), "seed": s, "cond": c} for s in self.seeds for c in ("D", "E")]


def now_iso():
    return _dt.datetime.now(_dt.timezone.utc).astimezone().isoformat(timespec="seconds")


def run_done(rdir: pathlib.Path, steps=None):
    try:
        pr = json.loads((rdir / "progress.json").read_text())
    except Exception:
        return False
    ok = pr.get("status") == "done" and (rdir / "final_state.npz").exists()
    return ok and (steps is None or int(pr.get("step", -1)) == steps)


# ---------------------------------------------------------------------- runs
def verify_init():
    """The exp-003 export equals the oracle's initial-state code (run seed 1, f32 positions)."""
    import numpy as np
    sys.path.insert(0, str(REPO / "engine" / "tools"))
    import ark_export as ax
    from ark_oracle.simulation import Simulation
    out = {}
    ref = None
    for cond in ("D", "E"):
        ex = ax.read_export(INIT / f"c{CHEM}-{cond}")
        m = ex["meta"]
        L = ax.f32_box(N_ATOMS, DENSITY)
        assert m["l"] == L and m["n"] == N_ATOMS and m["chem_seed"] == CHEM and m["step"] == 0
        cfg = ax.make_config(N_ATOMS, L, CHEM, 1, m["vents_cfg"], dt=DT)
        sim = Simulation(cfg)
        sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
        same = (np.array_equal(sim.pos, ex["pos"]) and np.array_equal(sim.types, ex["types"])
                and np.array_equal(sim.bonds, ex["bonds"]))
        assert same, f"exp-003 initial state c{CHEM}-{cond} is not reproduced by the oracle code"
        if ref is None:
            ref = ex
        else:
            assert np.array_equal(ref["pos"], ex["pos"]) and np.array_equal(ref["bonds"], ex["bonds"])
        out[cond] = {"vents": m["vents_cfg"], "L": L}
    return out


def worker(spec):
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import numba
    numba.set_num_threads(1)
    import numpy as np
    sys.path.insert(0, str(REPO / "engine" / "tools"))
    import ark_export as ax
    from ark_oracle.config import RunConfig
    from ark_oracle.run import Runner
    rdir = RUNS / spec["id"]
    if run_done(rdir, spec["steps"]):
        return {"id": spec["id"], "status": "skipped (done)"}
    t0 = time.time()
    try:
        ex = ax.read_export(INIT / f"c{CHEM}-{spec['cond']}")
        m = ex["meta"]
        cfg = RunConfig(run_id=spec["id"], experiment=spec["experiment"], N=N_ATOMS, density=DENSITY, L=m["l"],
                        steps=spec["steps"], run_seed=spec["seed"], chemistry={"seed": CHEM},
                        vents=m["vents_cfg"], dt=DT, n_obs=spec["obs"], n_check=spec["obs"],
                        render_every=spec["render"], render_size=480, threads=1, snapshot_every=spec["snap"],
                        notes=(f"exp-004: initial state = engine/runs/exp003-init/c{CHEM}-{spec['cond']} (oracle "
                               "initial-state code, run seed 1, f32 positions; verified identical); run seed "
                               f"{spec['seed']} sets the dynamics only"))
        runner = Runner(cfg, RUNS, quiet=True)
        sim = runner.sim
        assert np.array_equal(sim.types, ex["types"]) and sim.L == m["l"]
        sim.pos[:] = ex["pos"]
        sim.bonds[:] = ex["bonds"]
        sim._refresh()
        sim.U0 = sim.recompute_U()
        runner.run()
    except Exception as e:
        return {"id": spec["id"], "status": f"failed: {type(e).__name__}: {e}", "trace": traceback.format_exc()}
    return {"id": spec["id"], "status": "done", "seconds": round(time.time() - t0, 1)}


def cmd_run(plan: Plan, workers: int):
    init = verify_init()
    print(f"initial state verified (L = {init['D']['L']!r}); {len(plan.runs())} runs", flush=True)
    specs = [dict(r, steps=plan.steps, snap=plan.snap, obs=plan.obs, experiment=plan.experiment,
                  render=plan.render if r["cond"] == "D" else 0) for r in plan.runs()]
    todo = [s for s in specs if not run_done(RUNS / s["id"], plan.steps)]
    t0 = time.time()
    if todo:
        ctx = mp.get_context("spawn")
        os.environ["NUMBA_NUM_THREADS"] = "1"
        with ctx.Pool(processes=min(workers, len(todo))) as pool:
            for res in pool.imap_unordered(worker, todo):
                print(f"[{time.time() - t0:7.0f}s] {res['id']}: {res['status']}", flush=True)
                if "trace" in res:
                    print(res["trace"], flush=True)
    print("all runs finished" if all(run_done(RUNS / s["id"], plan.steps) for s in specs) else "SOME RUNS NOT DONE",
          flush=True)


def cmd_status(plan: Plan):
    for r in plan.runs():
        p = RUNS / r["id"] / "progress.json"
        if not p.exists():
            print(f"{r['id']:28s} not started")
            continue
        pr = json.loads(p.read_text())
        sps = pr.get("steps_per_sec") or 0
        eta = (pr["total_steps"] - pr["step"]) / sps / 60 if sps else float("nan")
        print(f"{r['id']:28s} {pr['status']:8s} {pr['step']:>7d}/{pr['total_steps']}  {sps:6.0f} steps/s"
              f"  ETA {eta:5.1f} min  updated {pr['updated']}")


# ---------------------------------------------------------------------- analysis
#
# Detector (ADR-0016): bond walls, 0.25σ grid, 8-connected empty space, compartments ≥ 20σ².
# Leading indicator: atoms as walls (all atoms, radius 0.5σ) at 0.25σ; "near-closed" = such a
# compartment with < 50% of its area inside a bond-wall compartment.
# Per snapshot and compartment: area (empty-cell area), area_est, centroid, interior counts,
# boundary molecules (WL hash, size), and the crossing-bond check: bonds with ≥ 1 end on the
# boundary, pairs of them that share no atom and whose minimum-image segments cross;
# has_bonded_cycle = the subgraph of bonds with both ends on the boundary has a non-empty
# 2-core (a bonded cycle runs along the wall).
# Tracking: Jaccard ≥ 0.3 between consecutive snapshots (compartments.track).
#   SPEC-AMBIGUITY (lifetime): a track seen in n consecutive snapshots has lifetime n·Δ_snap
#   (Δ_snap = 5 τ), i.e. its observed span plus one interval; the true lifetime lies in
#   [(n−1)Δ, (n+1)Δ]. A track ends by death, split or merge (event) or is censored when it is
#   alive at the last snapshot (run end). Median lifetime = Kaplan–Meier median over all
#   tracks of all 8 runs (split/merge ends as events); also reported: KM with split/merge
#   ends censored, and the plain median.
# H1 held iff ≥ 2 of the 4 D runs have a compartment at some snapshot.
# H2 held iff the KM median lifetime (all runs) < 20 τ.
# H3: compartment-time = Σ over second-half snapshots (step > steps/2) of the total
#   compartment area × Δ_snap (σ²·τ). SPEC-AMBIGUITY: "driven runs have more ... than their
#   equilibrium twins" is decided per seed pair: held iff D > E in ≥ 3 of 4 pairs; the pooled
#   sums are reported too.
# Hard checks: every run done with every ledger.csv row ledger_ok, atoms_ok, bonds_ok; the
#   detector is read-only (sha256 of every array passed to it unchanged after each call, and
#   of every snapshot file before and after the analysis).

def _sha(*arrs):
    import hashlib
    import numpy as np
    h = hashlib.sha256()
    for a in arrs:
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def crossing_check(pos, bonds, L, boundary):
    """Crossing bond pairs among bonds touching the boundary atoms; bonded-cycle test."""
    import numpy as np
    from ark_oracle.compartments import bond_list
    if len(boundary) == 0:
        return {"n_boundary_bonds": 0, "crossing_pairs": 0, "has_bonded_cycle": False}
    bi, bj = bond_list(bonds)
    B = np.zeros(len(pos), dtype=bool)
    B[boundary] = True
    m = B[bi] | B[bj]
    bi, bj = bi[m], bj[m]
    ref = pos[boundary[0]]
    p0 = ref + (pos[bi] - ref + L / 2) % L - L / 2           # unwrap near the compartment
    d = pos[bj] - pos[bi]
    d -= L * np.rint(d / L)
    p1 = p0 + d
    n = len(bi)
    cr = 0
    if n >= 2:
        a0, a1 = p0[:, None, :], p1[:, None, :]
        b0, b1 = p0[None, :, :], p1[None, :, :]

        def orient(p, q, r):
            return np.sign((q[..., 0] - p[..., 0]) * (r[..., 1] - p[..., 1]) - (q[..., 1] - p[..., 1]) * (r[..., 0] - p[..., 0]))
        x = (orient(a0, a1, b0) * orient(a0, a1, b1) < 0) & (orient(b0, b1, a0) * orient(b0, b1, a1) < 0)
        share = (bi[:, None] == bi[None, :]) | (bi[:, None] == bj[None, :]) | (bj[:, None] == bi[None, :]) | (bj[:, None] == bj[None, :])
        x &= ~share
        cr = int(np.triu(x, 1).sum())
    # 2-core of the bonds with both ends on the boundary
    both = B[bi] & B[bj]
    deg = np.bincount(np.r_[bi[both], bj[both]], minlength=len(pos))
    alive = both.copy()
    while True:
        bad = alive & ((deg[bi] < 2) | (deg[bj] < 2))
        if not bad.any():
            break
        alive &= ~bad
        deg = np.bincount(np.r_[bi[alive], bj[alive]], minlength=len(pos))
    return {"n_boundary_bonds": int(n), "crossing_pairs": cr, "has_bonded_cycle": bool(alive.any())}


def analyze_run(rdir: pathlib.Path, plan: Plan, ro_failures: list):
    import hashlib
    import numpy as np
    from scan_compartments import load_run
    from ark_oracle.compartments import detect_both, to_json, track
    files = sorted(p for p in (rdir / "snapshots").glob("*") if p.is_file())
    fh0 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    info, frames = load_run(rdir)
    L, K, types = info["L"], info["K"], info["types"]
    snaps = []
    res_for_track = []
    for step, src, pos, bonds in frames:
        h0 = _sha(pos, types, bonds)
        both = detect_both(pos, types, bonds, L, spacing=0.25, K=K)
        if _sha(pos, types, bonds) != h0:
            ro_failures.append(f"{rdir.name}@{step}")
        rb, ra = both["bonds"], both["bonds+atoms"]
        for c in rb["compartments"]:
            c["crossing"] = crossing_check(pos, bonds, L, np.asarray(c["boundary_atom_ids"], dtype=np.int64))
        light = {"compartments": rb["compartments"],
                 "_comp_grid": rb["_comp_grid"] if rb["n_compartments"] else None}
        res_for_track.append((step, light))
        snaps.append({"step": step, "time": step * DT, "n": rb["n_compartments"],
                      "areas": [c["area"] for c in rb["compartments"]],
                      "largest_enclosed_area": rb["largest_enclosed_area"], "n_pockets": rb["n_pockets"],
                      "exterior_counts": rb["exterior_counts"],
                      "atoms_n": ra["n_compartments"], "atoms_near": both["near_closed"],
                      "atoms_percolates": ra["exterior_percolates"],
                      "compartments": [to_json(c) for c in rb["compartments"]],
                      "atoms_compartments": [{"area": c["area"], "centroid": c["centroid"],
                                              "n_interior_atoms": c["n_interior_atoms"]} for c in ra["compartments"]]})
        for c in rb["compartments"]:
            c.pop("_cells", None)
    fh1 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    if fh1 != fh0:
        ro_failures.append(f"{rdir.name}: snapshot files changed")
    lin = track(res_for_track)
    dsnap = plan.snap * DT
    for t in lin["tracks"]:
        t["lifetime_tau"] = t["n_snapshots"] * dsnap
    return {"info": {k: v for k, v in info.items() if k != "types"}, "snaps": snaps, "lineage": lin,
            "dsnap_tau": dsnap, "centroids": _track_centroids(lin, res_for_track)}


def _track_centroids(lin, res):
    """Per track: list of (step, centroid, area) for the zoom movie."""
    out = {}
    tid_by = {}
    # replay the track assignment: tracks record first/last step; match by area order is not
    # needed because track() appends areas in snapshot order. Recompute ids via track's matches.
    from ark_oracle.compartments import match
    prev = None
    for f, (step, r) in enumerate(res):
        cur = [None] * len(r["compartments"])
        if f > 0:
            pr = match(res[f - 1][1], r)
            succ, pred = {}, {}
            for i, j, _ in pr:
                succ.setdefault(i, []).append(j)
                pred.setdefault(j, []).append(i)
        for j, c in enumerate(r["compartments"]):
            if f > 0:
                ps = pred.get(j, [])
                if len(ps) == 1 and len(succ[ps[0]]) == 1:
                    cur[j] = prev[ps[0]]
            if cur[j] is None:
                cur[j] = tid_by.setdefault("next", 0)
                tid_by["next"] = cur[j] + 1
            out.setdefault(cur[j], []).append((step, c["centroid"], c["area"]))
        prev = cur
    assert tid_by.get("next", 0) == len(lin["tracks"])
    return out


def km_median(durations, events):
    """Kaplan–Meier median (None if survival never falls to 0.5)."""
    import numpy as np
    d = np.asarray(durations, float)
    e = np.asarray(events, bool)
    if len(d) == 0:
        return None
    S = 1.0
    for t in np.unique(d[e]):
        at_risk = (d >= t).sum()
        S *= 1.0 - ((d == t) & e).sum() / at_risk
        if S <= 0.5:
            return float(t)
    return None


def plots(plan, R, out_dir):
    import numpy as np
    os.environ.setdefault("MPLCONFIGDIR", str(ORACLE / ".numba_cache" / "mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media = []
    md = out_dir / "media"
    md.mkdir(parents=True, exist_ok=True)
    cols = {s: c for s, c in zip(plan.seeds, ["#0072B2", "#D55E00", "#009E73", "#CC79A7"])}
    fig, ax = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
    for r in plan.runs():
        sn = R[r["id"]]["snaps"]
        t = [s["time"] for s in sn]
        ls = "-" if r["cond"] == "D" else "--"
        ax[0].plot(t, [s["n"] for s in sn], ls, color=cols[r["seed"]], lw=1.2, label=f"s{r['seed']} {r['cond']}")
        ax[1].plot(t, [s["atoms_n"] for s in sn], ls, color=cols[r["seed"]], lw=1.0)
    ax[0].set_ylabel("compartments\n(bond walls, 0.25σ)")
    ax[1].set_ylabel("atoms-as-walls\ncompartments (0.25σ)")
    ax[1].set_xlabel("time (τ)")
    ax[0].legend(ncol=4, fontsize=8, frameon=False)
    ax[0].set_title(f"exp-004 chemistry {CHEM}: compartments per snapshot (D solid, E dashed)")
    fig.tight_layout()
    fig.savefig(md / "exp004_count.png", dpi=110)
    plt.close(fig)
    media.append("media/exp004_count.png")

    fig, ax = plt.subplots(figsize=(7, 4))
    dsnap = plan.snap * DT
    for cond, col in (("D", "#D55E00"), ("E", "#0072B2")):
        lt = [(t["lifetime_tau"], t["end"] == "censored") for r in plan.runs() if r["cond"] == cond
              for t in R[r["id"]]["lineage"]["tracks"]]
        if not lt:
            continue
        mx = max(x for x, _ in lt)
        bins = np.arange(0, mx + 2 * dsnap, dsnap) + dsnap / 2
        ended = [x for x, c in lt if not c]
        cens = [x for x, c in lt if c]
        ax.hist([ended, cens], bins=bins, stacked=True, color=[col, col], alpha=0.85,
                label=[f"{cond} ended", f"{cond} censored (alive at run end)"],
                hatch=None, histtype="barstacked", edgecolor="white")
    ax.set_xlabel("lifetime (τ; n snapshots × 5 τ)")
    ax.set_ylabel("tracks")
    ax.axvline(20, color="k", lw=0.8, ls=":")
    ax.set_title("exp-004: compartment lifetimes (H2 threshold 20 τ dotted)")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(md / "exp004_lifetimes.png", dpi=110)
    plt.close(fig)
    media.append("media/exp004_lifetimes.png")
    return media


def _render_outlined(pos, types, bonds, L, vents, comps, n, size=960, label=""):
    """Full-box frame (render.draw_frame) with compartment cells tinted and circled."""
    import numpy as np
    from PIL import Image, ImageDraw
    from ark_oracle.render import draw_frame
    img = draw_frame(pos, types, bonds, L, vents, size, label=label)
    over = Image.new("RGBA", img.size, (0, 0, 0, 0))
    d = ImageDraw.Draw(over)
    h = L / n
    s = size / L
    for c in comps:
        cells = np.asarray(c["_cells"])
        for cc in cells:
            x, y = (cc % n) * h * s, (cc // n) * h * s
            d.rectangle([x, y, x + h * s, y + h * s], fill=(220, 0, 0, 110))
        cx, cy = c["centroid"][0] * s, c["centroid"][1] * s
        rr = (math.sqrt(c["area"] / math.pi) + 6) * s
        for ox in (-size, 0, size):
            for oy in (-size, 0, size):
                d.ellipse([cx + ox - rr, cy + oy - rr, cx + ox + rr, cy + oy + rr], outline=(220, 0, 0, 255), width=3)
    return Image.alpha_composite(img.convert("RGBA"), over).convert("RGB")


def _render_zoom(pos, types, bonds, L, centre, W, comps, n, size=480, label=""):
    """Window of side W centred on `centre` (periodic), atoms, bonds, compartment cells."""
    import numpy as np
    from PIL import Image, ImageDraw
    from ark_oracle.render import BOND, PALETTE, TEXT
    s = size / W
    img = Image.new("RGB", (size, size), (255, 255, 255))
    d = ImageDraw.Draw(img, "RGBA")
    rel = (pos - np.asarray(centre) + L / 2) % L - L / 2 + W / 2
    inside = np.all((rel > -2) & (rel < W + 2), axis=1)
    h = L / n
    for c in comps:
        cells = np.asarray(c["_cells"])
        cx = ((cells % n) + 0.5) * h
        cy = ((cells // n) + 0.5) * h
        rx = (cx - centre[0] + L / 2) % L - L / 2 + W / 2 - h / 2
        ry = (cy - centre[1] + L / 2) % L - L / 2 + W / 2 - h / 2
        for x, y in zip(rx, ry):
            if -h < x < W and -h < y < W:
                d.rectangle([x * s, y * s, (x + h) * s, (y + h) * s], fill=(220, 0, 0, 90))
    idx = np.nonzero(inside)[0]
    for i in idx:
        for j in bonds[i]:
            if j < 0 or j < i and inside[j]:
                continue
            dv = pos[j] - pos[i]
            dv -= L * np.rint(dv / L)
            x0, y0 = rel[i] * s
            d.line([x0, y0, x0 + dv[0] * s, y0 + dv[1] * s], fill=BOND, width=max(1, int(0.15 * s)))
    rad = 0.42 * s
    for i in idx:
        x, y = rel[i] * s
        d.ellipse([x - rad, y - rad, x + rad, y + rad], fill=PALETTE[int(types[i]) % len(PALETTE)])
    if label:
        d.rectangle([0, 0, 8 + 7 * len(label), 16], fill=(255, 255, 255))
        d.text((4, 3), label, fill=TEXT)
    return img


def cmd_analyze(plan: Plan):
    import shutil
    import subprocess
    import numpy as np
    from scan_compartments import load_run
    from ark_oracle.compartments import detect, g_test
    from ark_oracle.config import SPEC_VERSION
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    runs = plan.runs()
    missing = [r["id"] for r in runs if not run_done(RUNS / r["id"], plan.steps)]
    if missing:
        raise SystemExit(f"runs not finished: {missing}")
    out_dir = EXP_DIR if not plan.quick else RUNS / "exp-004-quick-analysis"
    out_dir.mkdir(parents=True, exist_ok=True)
    CFG = {r["id"]: json.loads((RUNS / r["id"] / "config.json").read_text()) for r in runs}
    checks = []
    # invariants
    nrows = 0
    bad = []
    for r in runs:
        import csv
        for row in csv.DictReader(open(RUNS / r["id"] / "ledger.csv")):
            nrows += 1
            if not (row["ledger_ok"] == "1" and row["atoms_ok"] == "1" and row["bonds_ok"] == "1"):
                bad.append(f"{r['id']}@{row['step']}")
    checks.append({"name": "invariants (§2.2 atoms, §2.3 bonds, §8.3 ledger) in every run", "pass": not bad,
                   "detail": f"{nrows} ledger checks over {len(runs)} runs; violations: {len(bad)} {bad[:5]}"})
    # per run analysis
    ro_fail = []
    R = {}
    t0 = time.time()
    for r in runs:
        R[r["id"]] = analyze_run(RUNS / r["id"], plan, ro_fail)
        print(f"[{time.time() - t0:5.0f}s] analysed {r['id']}: "
              f"{sum(s['n'] for s in R[r['id']]['snaps'])} compartment-snapshots, "
              f"{len(R[r['id']]['lineage']['tracks'])} tracks", flush=True)
    checks.append({"name": "detector read-only (§11.4)", "pass": not ro_fail,
                   "detail": f"sha256 of inputs unchanged after {sum(len(v['snaps']) for v in R.values())} "
                             f"detector calls and of every snapshot file; failures: {ro_fail[:5]}"})
    for c in checks:
        c["status"] = "pass" if c["pass"] else "fail"
    dsnap = plan.snap * DT
    half = plan.steps // 2
    per_run = {}
    all_tracks = []
    for r in runs:
        A = R[r["id"]]
        sn = A["snaps"]
        tr = A["lineage"]["tracks"]
        ev = [e["type"] for e in A["lineage"]["events"]]
        comps = [c for s in sn for c in s["compartments"]]
        inc = np.zeros(A["info"]["K"], dtype=np.int64)
        exc = np.zeros(A["info"]["K"], dtype=np.int64)
        for s in sn:
            if s["compartments"]:
                exc += np.asarray(s["exterior_counts"])
                for c in s["compartments"]:
                    inc += np.asarray(c["interior_counts"])
        bm = {}
        for c in comps:
            for m in c["boundary_molecules"]:
                k = (m["hash"], m["size"])
                bm[k] = bm.get(k, 0) + 1
        ctime = sum(sum(s["areas"]) * dsnap for s in sn if s["step"] > half)
        per_run[r["id"]] = {
            "seed": r["seed"], "cond": r["cond"], "snapshots": len(sn),
            "snapshots_with_compartment": int(sum(s["n"] > 0 for s in sn)),
            "first_compartment_time": next((s["time"] for s in sn if s["n"]), None),
            "compartment_snapshots": len(comps), "max_simultaneous": int(max((s["n"] for s in sn), default=0)),
            "areas": {"median": float(np.median([c["area"] for c in comps])) if comps else None,
                      "max": float(max((c["area"] for c in comps), default=0.0)),
                      "median_area_est": float(np.median([c["area_est"] for c in comps])) if comps else None},
            "compartment_time_second_half": float(ctime),
            "tracks": len(tr), "splits": ev.count("split"), "merges": ev.count("merge"),
            "births": ev.count("birth"), "deaths": ev.count("death"),
            "censored_at_end": int(sum(t["end"] == "censored" for t in tr)),
            "lifetimes_tau": sorted(t["lifetime_tau"] for t in tr),
            "longest_track": (max(tr, key=lambda t: t["lifetime_tau"])["lifetime_tau"] if tr else None),
            "crossing": {"compartment_snapshots_with_crossing": int(sum(c["crossing"]["crossing_pairs"] > 0 for c in comps)),
                         "with_bonded_cycle": int(sum(c["crossing"]["has_bonded_cycle"] for c in comps)),
                         "total_crossing_pairs": int(sum(c["crossing"]["crossing_pairs"] for c in comps))},
            "interior_composition": {"interior_counts": inc.tolist(), "exterior_counts_same_snapshots": exc.tolist(),
                                     "g_test": g_test(inc, exc),
                                     "note": "pooled over compartment-snapshots (not independent)"},
            "boundary_molecules_top": [{"hash": h, "size": z, "compartment_snapshots": n}
                                       for (h, z), n in sorted(bm.items(), key=lambda kv: -kv[1])[:5]],
            "boundary_molecules_per_compartment_median": (float(np.median([len(c["boundary_molecules"]) for c in comps]))
                                                          if comps else None),
            "atoms_as_walls": {"mean_per_snapshot": float(np.mean([s["atoms_n"] for s in sn])),
                               "max": int(max(s["atoms_n"] for s in sn)),
                               "near_closed_mean": float(np.mean([s["atoms_near"] for s in sn])),
                               "snapshots_not_percolating": int(sum(not s["atoms_percolates"] for s in sn))},
            "largest_enclosed_area_max": float(max(s["largest_enclosed_area"] for s in sn)),
        }
        for t in tr:
            all_tracks.append({"run": r["id"], "cond": r["cond"], **{k: t[k] for k in
                               ("track", "first_step", "last_step", "n_snapshots", "lifetime_tau", "start", "end")}})
        # per-run compartments.json (scanner-like, compact)
        (RUNS / r["id"] / "compartments.json").write_text(json.dumps(
            {"run": r["id"], "detector": "bond walls, 0.25σ, 8-connected, min area 20σ² (ADR-0016)",
             "snapshots": [{k: v for k, v in s.items()} for s in sn], "lineage": A["lineage"]}, indent=1))
    # predictions
    Dids = [r["id"] for r in runs if r["cond"] == "D"]
    n_d_with = sum(per_run[i]["snapshots_with_compartment"] > 0 for i in Dids)
    durs = [t["lifetime_tau"] for t in all_tracks]
    ev_all = [t["end"] != "censored" for t in all_tracks]
    ev_death = [t["end"] == "death" for t in all_tracks]
    km = km_median(durs, ev_all)
    km_death = km_median(durs, ev_death)
    pairs = []
    for s in plan.seeds:
        d = per_run[plan.run_id(s, "D")]["compartment_time_second_half"]
        e = per_run[plan.run_id(s, "E")]["compartment_time_second_half"]
        pairs.append({"seed": s, "D": d, "E": e, "D_gt_E": d > e})
    n_gt = sum(p["D_gt_E"] for p in pairs)
    pooled_D = sum(p["D"] for p in pairs)
    pooled_E = sum(p["E"] for p in pairs)
    predictions = [
        {"name": "H1 compartments appear at some snapshot in ≥ 2 of 4 driven seeds", "held": n_d_with >= 2,
         "detail": f"{n_d_with} of {len(Dids)} D runs; per D run snapshots with a compartment: "
                   + ", ".join(f"s{per_run[i]['seed']} {per_run[i]['snapshots_with_compartment']}" for i in Dids)
                   + "; E runs: " + ", ".join(f"s{per_run[i]['seed']} {per_run[i]['snapshots_with_compartment']}"
                                             for i in per_run if per_run[i]["cond"] == "E")},
        {"name": "H2 median compartment lifetime < 20 τ", "held": (km is not None and km < 20.0) if durs else None,
         "detail": (f"{len(durs)} tracks ({sum(ev_all)} ended, {len(durs) - sum(ev_all)} censored at run end); "
                    f"Kaplan–Meier median {km} τ (split/merge as end; {km_death} τ with split/merge censored); "
                    f"plain median {float(np.median(durs)) if durs else None} τ; lifetime = n snapshots × {dsnap:g} τ")
         if durs else "no compartments: lifetime undefined"},
        {"name": "H3 driven runs have more compartment-time (second half) than their equilibrium twins",
         "held": n_gt >= 3,
         "detail": f"D > E in {n_gt} of {len(pairs)} seed pairs; pooled D {pooled_D:.0f} vs E {pooled_E:.0f} σ²·τ; "
                   + "; ".join(f"s{p['seed']}: D {p['D']:.0f}, E {p['E']:.0f}" for p in pairs)},
    ]
    if not durs:
        predictions[1]["held"] = None
    # media
    media = plots(plan, R, out_dir)
    md = out_dir / "media"
    for r in runs:
        if r["cond"] != "D":
            continue
        A = R[r["id"]]
        sn = A["snaps"]
        best = max(sn, key=lambda s: (sum(s["areas"]), s["step"]))
        info, frames = load_run(RUNS / r["id"])
        fr = next(f for f in frames if f[0] == best["step"])
        res = detect(fr[2], info["types"], fr[3], info["L"], spacing=0.25, K=info["K"])
        vents = np.array([[v["x"], v["y"], v["R"], v["T"]] for v in CFG[r["id"]]["vents"]])
        img = _render_outlined(fr[2], info["types"], fr[3], info["L"], vents, res["compartments"], res["params"]["n"],
                               label=f"{r['id']}  t={best['time']:.0f} tau  compartments {res['n_compartments']}")
        p = f"media/exp004_frame_s{r['seed']}.png"
        img.save(out_dir / p)
        media.append(p)
    # zoom movie of the longest-lived track, if it lives ≥ 20 τ
    longest = max(all_tracks, key=lambda t: t["lifetime_tau"], default=None)
    movie = None
    if longest and longest["lifetime_tau"] >= 20.0 and shutil.which("ffmpeg"):
        rid = longest["run"]
        cents = R[rid]["centroids"][longest["track"]]
        info, frames = load_run(RUNS / rid)
        steps = [f[0] for f in frames]
        i0 = max(0, steps.index(longest["first_step"]) - 3)
        i1 = min(len(frames) - 1, steps.index(longest["last_step"]) + 3)
        cmap = {s: c for s, c, _ in cents}
        fd = out_dir / "media" / "_zoom"
        fd.mkdir(exist_ok=True)
        last_c = cents[0][1]
        for k, f in enumerate(frames[i0:i1 + 1]):
            c = cmap.get(f[0], last_c)
            last_c = c
            res = detect(f[2], info["types"], f[3], info["L"], spacing=0.25, K=info["K"])
            img = _render_zoom(f[2], info["types"], f[3], info["L"], c, 40.0, res["compartments"], res["params"]["n"],
                               label=f"{rid} t={f[0] * DT:.0f} tau" + ("  [tracked]" if f[0] in cmap else ""))
            img.save(fd / f"frame_{k:06d}.png")
        mp4 = out_dir / "media" / "exp004_compartment.mp4"
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "4", "-i", str(fd / "frame_%06d.png"),
                        "-pix_fmt", "yuv420p", "-vcodec", "libx264", "-crf", "26", str(mp4)], check=True, timeout=600)
        shutil.rmtree(fd)
        assert mp4.stat().st_size <= 3 * 2 ** 20, "zoom mp4 larger than 3 MB"
        media.append("media/exp004_compartment.mp4")
        movie = {"run": rid, "track": longest["track"], "lifetime_tau": longest["lifetime_tau"],
                 "first_step": longest["first_step"], "last_step": longest["last_step"], "window_sigma": 40.0}
        if not plan.quick:
            (REPO / "lab" / "samples").mkdir(exist_ok=True)
            shutil.copy(mp4, REPO / "lab" / "samples" / "exp004-compartment.mp4")
    hard_ok = all(c["pass"] for c in checks)
    status = "passed" if hard_ok else "failed"
    hs = "; ".join(f"{p['name'].split(' ')[0]} {'held' if p['held'] else ('n/a' if p['held'] is None else 'did not hold')}"
                   for p in predictions)
    summary = (f"Hard checks {'pass' if hard_ok else 'FAIL'}. {hs}. Compartments (bond walls, 0.25σ) in "
               f"{n_d_with}/4 D runs and {sum(per_run[i]['snapshots_with_compartment'] > 0 for i in per_run if per_run[i]['cond'] == 'E')}/4 E runs; "
               f"{len(all_tracks)} tracks. Spec {SPEC_VERSION}, oracle, 8 runs.")
    metrics = {"per_run": per_run, "tracks": all_tracks,
               "lifetime": {"km_median_tau": km, "km_median_tau_split_merge_censored": km_death,
                            "plain_median_tau": float(np.median(durs)) if durs else None, "n_tracks": len(durs),
                            "n_censored": len(durs) - sum(ev_all), "definition": f"n snapshots × {dsnap:g} τ"},
               "compartment_time_pairs": pairs, "zoom_movie": movie,
               "detector": {"walls": "bonds", "spacing": 0.25, "connectivity": 8, "min_area": 20.0, "jaccard": 0.3,
                            "adr": "ADR-0016", "atoms_as_walls": {"radius": 0.5, "spacing": 0.25}},
               "setup": {"chem_seed": CHEM, "N": N_ATOMS, "L": next(iter(CFG.values()))["L"], "density": DENSITY,
                         "dt": DT, "steps": plan.steps, "snapshot_every": plan.snap, "seeds": list(plan.seeds),
                         "initial_state": f"engine/runs/exp003-init/c{CHEM}-{{D,E}} (verified identical to oracle code)",
                         "vents_D": CFG[plan.run_id(plan.seeds[0], "D")]["vents"],
                         "vents_E": CFG[plan.run_id(plan.seeds[0], "E")]["vents"]}}
    result = {"id": EXP_ID, "title": TITLE, "status": status, "summary": summary, "metrics": metrics,
              "checks": checks, "predictions": predictions, "media": media, "runs": [r["id"] for r in runs],
              "quick": plan.quick, "git_commit": next(iter(CFG.values())).get("git_commit"),
              "spec_version": SPEC_VERSION, "integrator": "lm", "amendments_applied": []}
    tmp = out_dir / "result.json.tmp"
    tmp.write_text(json.dumps(result, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    os.replace(tmp, out_dir / "result.json")
    print(json.dumps({"status": status, "summary": summary}, indent=1))
    for c in checks:
        print(f"  [{c['status']:>4}] {c['name']}: {c['detail']}")
    for p in predictions:
        print(f"  [{'held' if p['held'] else 'no'}] {p['name']}: {p['detail']}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "status", "analyze", "all"])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    plan = Plan(quick=a.quick)
    if a.cmd in ("run", "all"):
        cmd_run(plan, a.workers)
    if a.cmd == "status":
        cmd_status(plan)
    if a.cmd in ("analyze", "all"):
        cmd_analyze(plan)


if __name__ == "__main__":
    main()
