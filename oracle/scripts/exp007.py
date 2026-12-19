"""exp-007 "Can v0.2.3 physics hold a bilayer vesicle at all?" — runs and analysis as
preregistered in lab/experiments/exp-007-amphiphile-existence/README.md (choices in Deviations D1).

    python scripts/exp007.py run [--workers 8] [--quick]
    python scripts/exp007.py status [--quick]
    python scripts/exp007.py analyze [--workers 8] [--quick]     # result.json + media/

Track A, labelled: designed two-type chemistry H (θ = π/2), T (θ = 0) -> §3.2 ε_TT = +1.5,
ε_HH = −1.5, ε_HT = 1.5·cos(π/2) ≈ 9e-17 (0 to rounding). φ = ψ = 0 (B = −4 for every pair,
λ irrelevant: reactions off by the explicit p_att = 0 override). Valence H 1, T 2.
1,000 prebuilt straight H–T–T trimers (N = 3,000; world.initial_molecules), uniform T = 1,
Δt = 0.001, 5×10⁵ steps (500 τ), snapshots every 1 τ over 250–500 τ (251), run seeds 1–3.
Arms: density 0.2 / 0.4 × bending off (v0.2.3) / on (ADR-0017 code, κ_T = 10, ψ0 = π, κ_H = 0,
A_s = 0). Run ids exp-007-d<density>-bend<off|on>-s<seed>.
Analysis: ark_oracle.amphi (vesicles = ADR-0016 detector, atoms as walls at 0.25σ, enclosed
regions ≥ 30σ², head-lined lumen ≥ 60% H; Jaccard 0.3 tracking; bilayer order; clusters).
"""
from __future__ import annotations

import argparse
import json
import math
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

EXP_DIR = REPO / "lab" / "experiments" / "exp-007-amphiphile-existence"
RUNS = REPO / "runs"
DT = 0.001
N_MOL = 1000
DENS = (0.2, 0.4)
BENDS = ("off", "on")
SEEDS = (1, 2, 3)
EXIST_TAU = 50.0
HEAD_RGB = (213, 94, 0)
TAIL_RGB = (0, 114, 178)

CHEM = {"designed": {
    "valence": [1, 2], "counts": [N_MOL, 2 * N_MOL],
    "traits": {"theta": [math.pi / 2, 0.0], "phi": [0.0, 0.0], "psi": [0.0, 0.0]},
    "kappa": [0.0, 10.0], "psi0": [math.pi, math.pi],
    "label": "exp-007 Cooke-like amphiphile: H (theta = pi/2), T (theta = 0); H-T-T trimers"}}


def arm(d, b):
    return f"d{d:g}-bend{b}"


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        self.steps = 12_000 if quick else 500_000
        self.snap = 1000
        self.snap_start = self.steps // 2
        self.prefix = "exp-007-quick" if quick else "exp-007"
        self.seeds = SEEDS[:1] if quick else SEEDS

    def run_id(self, d, b, s):
        return f"{self.prefix}-{arm(d, b)}-s{s}"

    def runs(self):
        return [{"id": self.run_id(d, b, s), "d": d, "b": b, "s": s} for d in DENS for b in BENDS for s in self.seeds]


def cfg_for(plan: Plan, r):
    from ark_oracle.config import RunConfig
    over = {"p_att": 0.0}
    if r["b"] == "on":
        over["A_s"] = 0.0
    return RunConfig(run_id=r["id"], experiment="exp-007" + ("-quick" if plan.quick else ""), N=3 * N_MOL,
                     density=r["d"], steps=plan.steps, run_seed=r["s"], chemistry=CHEM, vents=[], dt=DT,
                     integrator="lm", n_obs=1000, n_check=1000, snapshot_every=plan.snap,
                     snapshot_start=plan.snap_start, checkpoint_every=50_000, threads=1,
                     law_bend_noncross=(r["b"] == "on"), physics_overrides=over,
                     init={"kind": "linear", "template": [0, 1, 1], "n_mol": N_MOL, "bond_length": 1.0,
                           "min_dist": 1.0},
                     notes="[Track A, designed, labelled existence proof] exp-007 Cooke-like amphiphiles; "
                           f"reactions off (p_att = 0); bending {r['b']}"
                           + (" (ADR-0017 code: kappa_T = 10, psi0 = pi, A_s = 0)" if r["b"] == "on" else ""))


def run_done(rdir, steps):
    p = rdir / "progress.json"
    if not p.exists() or not (rdir / "final_state.npz").exists():
        return False
    d = json.loads(p.read_text())
    return d.get("status") == "done" and int(d.get("step", 0)) >= steps


def worker(args):
    plan, r = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    from ark_oracle.run import execute
    t0 = time.time()
    try:
        execute(cfg_for(plan, r), RUNS, quiet=True)
        return r["id"], "done", time.time() - t0
    except Exception as e:  # noqa: BLE001
        return r["id"], f"failed: {type(e).__name__}: {e}", time.time() - t0


def cmd_run(plan: Plan, workers: int):
    import multiprocessing as mp
    todo = [r for r in plan.runs() if not run_done(RUNS / r["id"], plan.steps)]
    print(f"{len(todo)} runs to do, {workers} workers", flush=True)
    with mp.get_context("spawn").Pool(min(workers, max(1, len(todo)))) as pool:
        for rid, st, el in pool.imap_unordered(worker, [(plan, r) for r in todo]):
            print(time.strftime("%H:%M:%S"), rid, st, f"{el:.0f}s", flush=True)


def cmd_status(plan: Plan):
    n = {"done": 0, "running": 0, "failed": 0, "missing": 0}
    for r in plan.runs():
        p = RUNS / r["id"] / "progress.json"
        if not p.exists():
            n["missing"] += 1
            continue
        d = json.loads(p.read_text())
        st = d.get("status")
        n[st if st in n else "running"] += 1
        if st == "running":
            print(r["id"], d["step"], "/", d["total_steps"], d.get("steps_per_sec"))
        if st == "failed":
            print(r["id"], "FAILED", d.get("error"))
    print(n)


# ------------------------------------------------------------------ analysis

def _sha(*arrs):
    import hashlib
    import numpy as np
    h = hashlib.sha256()
    for a in arrs:
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def analyze_run(args):
    rid, steps = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import csv
    import hashlib
    import numpy as np
    from scan_compartments import load_run
    from ark_oracle.amphi import bilayer_order, clusters, vesicles
    from ark_oracle.compartments import track
    rdir = RUNS / rid
    try:
        files = sorted(p for p in (rdir / "snapshots").glob("*") if p.is_file())
        fh0 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        info, frames = load_run(rdir)
        frames = [f for f in frames if f[1].startswith("snapshots/")]
        L, types = info["L"], info["types"]
        M = len(types) // 3
        head, mid, end = 3 * np.arange(M), 3 * np.arange(M) + 1, 3 * np.arange(M) + 2
        tails = np.sort(np.concatenate([mid, end]))
        assert np.all(types[head] == 0) and np.all(types[mid] == 1) and np.all(types[end] == 1)
        ro_fail = []
        ves_frames, all_frames, per = [], [], []
        for step, src, pos, bonds in frames:
            h0 = _sha(pos, types, bonds)
            v = vesicles(pos, types, bonds, L)
            fv = v["facing"][:, v["vesicle_idx"]].any(1).astype(bool) if v["vesicle_idx"] else None
            order, *_ = bilayer_order(pos, head, mid, end, tails, L)
            cl, nfree = clusters(pos, head, mid, end, L, fv)
            if _sha(pos, types, bonds) != h0:
                ro_fail.append(step)
            ves_frames.append((step, v["frame"]))
            det = v["det"]
            all_frames.append((step, {"compartments": det["compartments"],
                                      "_comp_grid": det["_comp_grid"] if det["n_compartments"] else None}))
            cls = {k: 0 for k in ("micelle", "strip", "closed", "aggregate")}
            cls_tri = dict(cls)
            for c in cl:
                cls[c["cls"]] += 1
                cls_tri[c["cls"]] += c["n_trimers"]
            per.append({"step": step, "n_vesicles": len(v["vesicle_idx"]), "n_enclosed_ge30": det["n_compartments"],
                        "head_fractions": [round(l["head_fraction"], 3) for l in v["lining"]],
                        "vesicle_areas": [round(det["compartments"][q]["area"], 2) for q in v["vesicle_idx"]],
                        "exterior_percolates": det["exterior_percolates"], "wall_fraction": det["wall_fraction"],
                        "bilayer_order": order, "n_clusters": cls, "trimers_in": cls_tri, "free_trimers": nfree,
                        "largest_cluster": max((c["n_trimers"] for c in cl), default=0),
                        "n_wrapping_clusters": int(sum(c["wraps"] for c in cl)),
                        "clusters": [[c["n_trimers"], round(c["asphericity"], 3), c["cls"], c["wraps"]] for c in cl]})
        fh1 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        if fh1 != fh0:
            ro_fail.append("snapshot files changed")
        vt = track(ves_frames)["tracks"]
        at = track(all_frames)["tracks"]
        first, last = frames[0][0], frames[-1][0]

        def tracks_out(ts):
            return [{"first_step": t["first_step"], "last_step": t["last_step"], "n_snapshots": t["n_snapshots"],
                     "lifetime_tau": t["n_snapshots"] * 1.0, "start": t["start"], "end": t["end"],
                     "censored_start": t["first_step"] == first, "censored_end": t["last_step"] == last,
                     "area_median": float(np.median(t["areas"])), "area_max": float(max(t["areas"]))} for t in ts]
        vt, at = tracks_out(vt), tracks_out(at)
        rows = list(csv.DictReader(open(rdir / "ledger.csv")))
        bad = [r["step"] for r in rows if not (r["ledger_ok"] == "1" and r["atoms_ok"] == "1" and r["bonds_ok"] == "1")]
        m = list(csv.DictReader(open(rdir / "metrics.csv")))
        fin = np.load(rdir / "final_state.npz")
        b_init = None
        cfg = json.loads((rdir / "config.json").read_text())
        from ark_oracle.world import initial_molecules
        _, _, b_init = initial_molecules([0, 1, 1], M, L, int(cfg["run_seed"]))
        return {
            "id": rid, "ok": True, "snapshots": len(frames), "read_only_failures": ro_fail,
            "ledger_checks": len(rows), "ledger_violations": len(bad), "complete": run_done(rdir, steps),
            "bonds_unchanged": bool(np.array_equal(fin["bonds"], b_init)),
            "reaction_events": {k: int(m[-1][k]) for k in ("form_events", "break_events", "swap_events")},
            "R_final": float(m[-1]["R_integrator"]), "U_final": float(m[-1]["U"]), "U_250": float(m[len(m) // 2]["U"]),
            "vesicle_tracks": vt, "enclosed_tracks": at,
            "longest_vesicle_tau": max((t["lifetime_tau"] for t in vt), default=0.0),
            "longest_enclosed_tau": max((t["lifetime_tau"] for t in at), default=0.0),
            "vesicle_ge50": any(t["lifetime_tau"] >= EXIST_TAU for t in vt),
            "per_snapshot": per,
        }
    except Exception as e:  # noqa: BLE001
        return {"id": rid, "ok": False, "error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-2500:]}


# ------------------------------------------------------------------ media

def render_frame(pos, types, bonds, L, size, window=None, tint=None, label=""):
    """Heads vermillion, tails blue, bonds grey. window = (cx, cy, W) zooms (periodic).
    tint: list of (cell index array, n, h, rgba) to shade detector cells."""
    import numpy as np
    from PIL import Image, ImageDraw
    if window is None:
        cx, cy, W = L / 2, L / 2, L
    else:
        cx, cy, W = window
    s = size / W
    img = Image.new("RGB", (size, size), (255, 255, 255))
    over = Image.new("RGBA", (size, size), (0, 0, 0, 0))
    od = ImageDraw.Draw(over)

    def xy(p):
        d = p - np.array([cx, cy])
        d -= L * np.rint(d / L)
        return (d + W / 2) * s

    for cells, n, h, rgba in (tint or []):
        cc = np.stack([(cells % n + 0.5) * h, (cells // n + 0.5) * h], 1)
        for q in xy(cc):
            if -s <= q[0] <= size + s and -s <= q[1] <= size + s:
                od.rectangle([q[0] - h * s / 2, q[1] - h * s / 2, q[0] + h * s / 2, q[1] + h * s / 2], fill=rgba)
    img.paste(over, (0, 0), over)
    d = ImageDraw.Draw(img)
    P = xy(pos)
    vis = (P[:, 0] > -2 * s) & (P[:, 0] < size + 2 * s) & (P[:, 1] > -2 * s) & (P[:, 1] < size + 2 * s)
    lw = max(1, int(0.15 * s))
    for i in np.nonzero(vis)[0]:
        for j in bonds[i]:
            if j > i:
                dj = pos[j] - pos[i]
                dj -= L * np.rint(dj / L)
                d.line([tuple(P[i]), tuple(P[i] + dj * s)], fill=(120, 120, 120), width=lw)
    r = 0.5 * s
    for i in np.nonzero(vis)[0]:
        col = HEAD_RGB if types[i] == 0 else TAIL_RGB
        d.ellipse([P[i, 0] - r, P[i, 1] - r, P[i, 0] + r, P[i, 1] + r], fill=col)
    if label:
        d.rectangle([0, 0, 8 * len(label) + 8, 16], fill=(255, 255, 255))
        d.text((4, 2), label, fill=(40, 40, 40))
    return img


def frame_with_regions(rdir, step, size=1000, window=None, label=""):
    import numpy as np
    from scan_compartments import load_run
    from ark_oracle.amphi import vesicles
    info, frames = load_run(rdir)
    f = [x for x in frames if x[0] == step and x[1].startswith("snapshots/")][0]
    _, _, pos, bonds = f
    v = vesicles(pos, info["types"], bonds, info["L"])
    det = v["det"]
    n, h = det["params"]["n"], det["params"]["h"]
    tint = []
    for q, c in enumerate(det["compartments"]):
        rgba = (0, 158, 115, 110) if q in v["vesicle_idx"] else (240, 228, 66, 110)
        tint.append((c["_cells"], n, h, rgba))
    return render_frame(pos, info["types"], bonds, info["L"], size, window, tint, label), v, pos


def plots(plan, res, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    cols = {("0.2", "off"): "#0072B2", ("0.2", "on"): "#56B4E9", ("0.4", "off"): "#D55E00", ("0.4", "on"): "#E69F00"}
    for r in plan.runs():
        x = res[r["id"]]
        t = np.array([p["step"] for p in x["per_snapshot"]]) * DT
        c = cols[(f"{r['d']:g}", r["b"])]
        lab = arm(r["d"], r["b"]) if r["s"] == plan.seeds[0] else None
        ax[0].plot(t, [p["bilayer_order"] for p in x["per_snapshot"]], color=c, lw=0.8, label=lab)
        ax[1].plot(t, [p["n_vesicles"] for p in x["per_snapshot"]], color=c, lw=0.8, label=lab)
    ax[0].set_xlabel("t (τ)")
    ax[0].set_ylabel("bilayer-ordered fraction of trimers")
    ax[0].set_title("bilayer order")
    ax[0].legend(frameon=False, fontsize=7)
    ax[1].set_xlabel("t (τ)")
    ax[1].set_ylabel("head-lined enclosed regions ≥ 30σ²")
    ax[1].set_title("vesicle candidates per snapshot")
    names = ["micelle", "strip", "aggregate", "closed"]
    ccol = ["#009E73", "#0072B2", "#999999", "#D55E00"]
    labels = []
    bottom = np.zeros(len(plan.runs()))
    fr = {k: [] for k in names + ["free"]}
    for r in plan.runs():
        ps = res[r["id"]]["per_snapshot"]
        for k in names:
            fr[k].append(np.mean([p["trimers_in"][k] for p in ps]) / N_MOL)
        fr["free"].append(np.mean([p["free_trimers"] for p in ps]) / N_MOL)
        labels.append(f"{r['d']:g}/{r['b']}/s{r['s']}")
    xs = np.arange(len(labels))
    for k, c in zip(names + ["free"], ccol + ["#E0E0E0"]):
        ax[2].bar(xs, fr[k], bottom=bottom, color=c, label=k)
        bottom += np.array(fr[k])
    ax[2].set_xticks(xs, labels, rotation=60, fontsize=7)
    ax[2].set_ylabel("fraction of trimers (mean over 250–500 τ)")
    ax[2].set_title("cluster classes")
    ax[2].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "summary.png", dpi=110)
    plt.close(fig)


def cmd_analyze(plan: Plan, workers: int):
    import multiprocessing as mp
    import numpy as np
    from ark_oracle.config import SPEC_VERSION
    runs = plan.runs()
    missing = [r["id"] for r in runs if not run_done(RUNS / r["id"], plan.steps)]
    if missing:
        raise SystemExit(f"runs not finished: {missing}")
    out = EXP_DIR if not plan.quick else RUNS / "exp-007-quick-analysis"
    media = out / "media"
    media.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(min(workers, len(runs))) as pool:
        lst = pool.map(analyze_run, [(r["id"], plan.steps) for r in runs])
    print(f"analysed {len(lst)} runs in {time.time() - t0:.0f}s", flush=True)
    bad = [x for x in lst if not x["ok"]]
    if bad:
        for b in bad:
            print(b["id"], b["error"], b["trace"])
        raise SystemExit("analysis failed")
    res = {x["id"]: x for x in lst}
    arms = {}
    for d in DENS:
        for b in BENDS:
            rs = [res[plan.run_id(d, b, s)] for s in plan.seeds]
            ps = [p for x in rs for p in x["per_snapshot"]]
            fin = [x["per_snapshot"][-1] for x in rs]
            arms[arm(d, b)] = {
                "density": d, "bending": b,
                "existence_shown": any(x["vesicle_ge50"] for x in rs),
                "runs_with_vesicle_track_ge50tau": int(sum(x["vesicle_ge50"] for x in rs)), "of": len(rs),
                "longest_vesicle_tau_per_run": [x["longest_vesicle_tau"] for x in rs],
                "vesicle_tracks_per_run": [len(x["vesicle_tracks"]) for x in rs],
                "runs_with_any_vesicle_snapshot": int(sum(any(p["n_vesicles"] for p in x["per_snapshot"]) for x in rs)),
                "vesicle_snapshots_per_run": [int(sum(p["n_vesicles"] > 0 for p in x["per_snapshot"])) for x in rs],
                "longest_enclosed_tau_per_run": [x["longest_enclosed_tau"] for x in rs],
                "enclosed_snapshots_per_run": [int(sum(p["n_enclosed_ge30"] > 0 for p in x["per_snapshot"])) for x in rs],
                "bilayer_order_mean_per_run": [round(float(np.mean([p["bilayer_order"] for p in x["per_snapshot"]])), 4) for x in rs],
                "bilayer_order_final_per_run": [round(p["bilayer_order"], 4) for p in fin],
                "cluster_fraction_mean": {k: round(float(np.mean([p["trimers_in"][k] for p in ps])) / N_MOL, 4)
                                          for k in ("micelle", "strip", "aggregate", "closed")}
                                         | {"free": round(float(np.mean([p["free_trimers"] for p in ps])) / N_MOL, 4)},
                "final_clusters_per_run": [{k: v for k, v in p["n_clusters"].items()} | {"free_trimers": p["free_trimers"],
                                           "largest": p["largest_cluster"], "wrapping": p["n_wrapping_clusters"]} for p in fin],
                "exterior_percolates_fraction": float(np.mean([p["exterior_percolates"] for p in ps])),
                "R_per_tau_per_atom_per_run": [x["R_final"] / (plan.steps * DT) / (3 * N_MOL) for x in rs],
                "U_250_and_final_per_run": [[x["U_250"], x["U_final"]] for x in rs],
            }
    checks = {
        "invariants": {"pass": all(x["ledger_violations"] == 0 for x in lst),
                       "detail": f"{sum(x['ledger_checks'] for x in lst)} ledger checks, "
                                 f"{sum(x['ledger_violations'] for x in lst)} violations"},
        "no_reactions": {"pass": all(x["bonds_unchanged"] and not any(x["reaction_events"].values()) for x in lst)},
        "read_only": {"pass": all(not x["read_only_failures"] for x in lst),
                      "detail": f"sha256 around {sum(x['snapshots'] for x in lst)} detector/order/cluster calls and of every snapshot file"},
        "snapshots_per_run": sorted({x["snapshots"] for x in lst}),
    }
    pred = {
        "bending_off_vesicles_le_1_of_6": {
            "runs": sum(arms[arm(d, "off")]["runs_with_vesicle_track_ge50tau"] for d in DENS), "of": 2 * len(plan.seeds)},
        "bending_on_vesicles_ge_1": {
            "runs": sum(arms[arm(d, "on")]["runs_with_vesicle_track_ge50tau"] for d in DENS), "of": 2 * len(plan.seeds)},
    }
    # media: final frames of every run, longest vesicle zoom
    renders = {}
    for r in runs:
        x = res[r["id"]]
        st = x["per_snapshot"][-1]["step"]
        img, v, _ = frame_with_regions(RUNS / r["id"], st, 1000,
                                       label=f"{r['id']}  t = {st * DT:.0f} tau  (heads vermillion, tails blue; "
                                             "green = head-lined region, yellow = other enclosed >= 30)")
        fn = f"final_{arm(r['d'], r['b'])}-s{r['s']}.png"
        img.save(media / fn)
        renders[r["id"]] = fn
    best = None
    for r in runs:
        for t in res[r["id"]]["vesicle_tracks"]:
            if best is None or t["lifetime_tau"] > best[1]["lifetime_tau"]:
                best = (r, t)
    zoom = None
    if best:
        r, t = best
        step = t["first_step"] + ((t["last_step"] - t["first_step"]) // 2000) * 1000
        img, v, pos = frame_with_regions(RUNS / r["id"], step, 1000)
        det = v["det"]
        q = max(v["vesicle_idx"], key=lambda q: det["compartments"][q]["area"])
        c = det["compartments"][q]
        W = max(24.0, 2.0 * math.sqrt(c["area"]) + 20.0)
        img, _, _ = frame_with_regions(RUNS / r["id"], step, 800, (c["centroid"][0], c["centroid"][1], W),
                                       label=f"{r['id']} t = {step * DT:.0f} tau: vesicle track {t['lifetime_tau']:.0f} tau, "
                                             f"lumen {c['area']:.0f} sigma^2, head fraction {c['head_fraction']:.2f}")
        img.save(media / "longest_vesicle_zoom.png")
        zoom = {"run": r["id"], "step": step, "track": t, "area": c["area"], "head_fraction": c["head_fraction"]}
    plots(plan, res, media)
    cfg0 = json.loads((RUNS / runs[0]["id"] / "config.json").read_text())
    result = {
        "experiment": "exp-007", "title": "Can v0.2.3 physics hold a bilayer vesicle at all?",
        "track": "A (designed, labelled existence proof)", "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "spec_version": SPEC_VERSION, "git_commit": cfg0.get("git_commit"),
        "setup": {"chemistry": CHEM, "n_trimers": N_MOL, "N": 3 * N_MOL, "densities": list(DENS),
                  "bending_on": {"kappa_T": 10.0, "psi0": "pi", "A_s": 0.0}, "seeds": list(plan.seeds),
                  "steps": plan.steps, "dt": DT, "snapshot_window_tau": [plan.snap_start * DT, plan.steps * DT],
                  "p_att": 0.0, "eps_table": cfg0["chemistry_resolved"]["designed"]["eps"]},
        "checks": checks, "arms": arms, "predictions": pred, "longest_vesicle_zoom": zoom, "renders": renders,
        "per_run": {x["id"]: {k: v for k, v in x.items() if k not in ("per_snapshot", "trace")}
                    | {"final_snapshot": x["per_snapshot"][-1]} for x in lst},
        "media": sorted(p.name for p in media.glob("*.png")),
    }
    (out / "result.json").write_text(json.dumps(result, indent=1, default=float))
    print(json.dumps({"checks": checks, "predictions": pred,
                      "arms": {k: {kk: v[kk] for kk in ("existence_shown", "runs_with_vesicle_track_ge50tau",
                                                         "longest_vesicle_tau_per_run", "vesicle_snapshots_per_run",
                                                         "longest_enclosed_tau_per_run", "bilayer_order_mean_per_run",
                                                         "cluster_fraction_mean", "final_clusters_per_run",
                                                         "exterior_percolates_fraction")}
                               for k, v in arms.items()}}, indent=1, default=float))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "status", "analyze"])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    plan = Plan(a.quick)
    if a.cmd == "run":
        cmd_run(plan, a.workers)
    elif a.cmd == "status":
        cmd_status(plan)
    else:
        cmd_analyze(plan, a.workers)


if __name__ == "__main__":
    main()
