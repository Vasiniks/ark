"""exp-007b "Can v0.2.3 hold a pre-built vesicle, and do neutral-head amphiphiles self-assemble
one?" — runs and analysis as preregistered in lab/experiments/exp-007b-vesicle-stability/README.md
(choices in Deviations D1).

    python scripts/exp007b.py run [--workers 8] [--quick]
    python scripts/exp007b.py status [--quick]
    python scripts/exp007b.py analyze [--workers 8] [--quick]

Track A, labelled. Trimers H–T–T as in exp-007 (scripts/exp007.py), reactions off (p_att = 0),
N = 3,000, density 0.4, uniform T = 1, Δt = 0.001, 500 τ, snapshots every 1 τ from t = 0 (501).
P arms: pre-built bilayer ring (world.vesicle_ring, lumen radius 6σ, spacing 1σ) + random trimers
outside; θ_H ∈ {π/2, 3π/4} × bending off/on × seeds 1, 2. R arms: θ_H = 3π/4, random start
(exp-007 init), bending off/on × seeds 1, 2.
Run ids exp-007b-<P|R>-th<pi2|3pi4>-bend<off|on>-s<seed>.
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

from exp007 import CHEM as CHEM7, HEAD_RGB, TAIL_RGB, render_frame  # noqa: E402

EXP_DIR = REPO / "lab" / "experiments" / "exp-007b-vesicle-stability"
RUNS = REPO / "runs"
DT = 0.001
N_MOL = 1000
THETA = {"pi2": math.pi / 2, "3pi4": 3 * math.pi / 4}
HOLD_TAU = 200.0
EXIST_TAU = 50.0
STRIP_T = (0, 10, 50, 100, 250, 500)


def chem_for(th):
    d = dict(CHEM7["designed"])
    d["traits"] = {"theta": [THETA[th], 0.0], "phi": [0.0, 0.0], "psi": [0.0, 0.0]}
    d["label"] = f"exp-007b amphiphile: H (theta_H = {th}), T (theta = 0); H-T-T trimers"
    return {"designed": d}


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        self.steps = 12_000 if quick else 500_000
        self.snap = 1000
        self.prefix = "exp-007b-quick" if quick else "exp-007b"
        self.seeds = (1,) if quick else (1, 2)

    def run_id(self, kind, th, b, s):
        return f"{self.prefix}-{kind}-th{th}-bend{b}-s{s}"

    def runs(self):
        out = []
        for th in ("pi2", "3pi4"):
            for b in ("off", "on"):
                for s in self.seeds:
                    out.append({"id": self.run_id("P", th, b, s), "kind": "P", "th": th, "b": b, "s": s})
        for b in ("off", "on"):
            for s in self.seeds:
                out.append({"id": self.run_id("R", "3pi4", b, s), "kind": "R", "th": "3pi4", "b": b, "s": s})
        return out


def arm_of(r):
    return f"{r['kind']}-th{r['th']}-bend{r['b']}"


def cfg_for(plan: Plan, r):
    from ark_oracle.config import RunConfig
    over = {"p_att": 0.0}
    if r["b"] == "on":
        over["A_s"] = 0.0
    if r["kind"] == "P":
        init = {"kind": "vesicle", "template": [0, 1, 1], "n_mol": N_MOL, "lumen_radius": 6.0, "spacing": 1.0,
                "bond_length": 1.0, "min_dist": 1.0}
    else:
        init = {"kind": "linear", "template": [0, 1, 1], "n_mol": N_MOL, "bond_length": 1.0, "min_dist": 1.0}
    return RunConfig(run_id=r["id"], experiment="exp-007b" + ("-quick" if plan.quick else ""), N=3 * N_MOL,
                     density=0.4, steps=plan.steps, run_seed=r["s"], chemistry=chem_for(r["th"]), vents=[], dt=DT,
                     integrator="lm", n_obs=1000, n_check=1000, snapshot_every=plan.snap, snapshot_start=0,
                     checkpoint_every=50_000, threads=1, law_bend_noncross=(r["b"] == "on"), physics_overrides=over,
                     init=init,
                     notes=f"[Track A, designed, labelled existence proof] exp-007b {r['kind']} arm, theta_H = {r['th']}, "
                           f"bending {r['b']}; reactions off (p_att = 0)")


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
    rid, steps, kind = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import csv
    import hashlib
    import numpy as np
    from scan_compartments import load_run
    from ark_oracle.amphi import bilayer_order, clusters, vesicles
    from ark_oracle.compartments import match, track
    from ark_oracle.world import initial_molecules
    rdir = RUNS / rid
    try:
        cfg = json.loads((rdir / "config.json").read_text())
        files = sorted(p for p in (rdir / "snapshots").glob("*") if p.is_file())
        fh0 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        info, frames = load_run(rdir)
        frames = [f for f in frames if f[1].startswith("snapshots/")]
        L, types = info["L"], info["types"]
        M = len(types) // 3
        head, mid, end = 3 * np.arange(M), 3 * np.arange(M) + 1, 3 * np.arange(M) + 2
        tails = np.sort(np.concatenate([mid, end]))
        nm = int(cfg["init_info"]["n_membrane"]) if kind == "P" else 0
        orig = np.arange(nm)
        ro_fail = []
        ves_frames, per = [], []
        cur = None            # index of the initial vesicle in the current vesicle frame (None = ended)
        cur2 = None           # D1 secondary: the initial lumen as an enclosed region of any lining
        init_end = None
        init_series = []
        prev = prev2 = None

        def wall_frac(v, q, lab):
            face_tri = np.unique(np.nonzero(v["facing"][:, q])[0] // 3)
            cls_ids = np.unique(lab[face_tri])
            wall = set(face_tri.tolist())
            for k in cls_ids[cls_ids >= 0]:
                wall |= set(np.nonzero(lab == k)[0].tolist())
            wall = np.array(sorted(wall))
            return int(len(wall)), float(np.isin(orig, wall).mean())

        def follow(c, pf, cf):
            pr = match(pf, cf)
            succ = [j for i, j, _ in pr if i == c]
            if len(succ) == 1 and sum(1 for i, j, _ in pr if j == succ[0]) == 1:
                return succ[0]
            return None
        for fi, (step, src, pos, bonds) in enumerate(frames):
            h0 = _sha(pos, types, bonds)
            v = vesicles(pos, types, bonds, L)
            fv = v["facing"][:, v["vesicle_idx"]].any(1).astype(bool) if v["vesicle_idx"] else None
            order, *_ = bilayer_order(pos, head, mid, end, tails, L)
            cl, nfree, lab = clusters(pos, head, mid, end, L, fv, return_labels=True)
            if _sha(pos, types, bonds) != h0:
                ro_fail.append(step)
            fr = v["frame"]
            ves_frames.append((step, fr))
            det = v["det"]
            fr2 = {"compartments": det["compartments"], "_comp_grid": det["_comp_grid"]}
            # follow the initial vesicle with compartments.track's continuation rule
            if kind == "P":
                if fi == 0:
                    cur = 0 if len(fr["compartments"]) == 1 else None
                    cur2 = 0 if len(fr2["compartments"]) == 1 else None
                    if cur is None:
                        init_end = 0
                else:
                    if cur is not None:
                        cur = follow(cur, prev, fr)
                        if cur is None:
                            init_end = frames[fi - 1][0]
                    if cur2 is not None:
                        cur2 = follow(cur2, prev2, fr2)
                rec = {"step": step, "alive": cur is not None, "lumen_alive": cur2 is not None}
                if cur is not None:
                    c = fr["compartments"][cur]
                    nw, fw = wall_frac(v, v["vesicle_idx"][cur], lab)
                    rec.update({"area": c["area"], "head_fraction": c["head_fraction"], "centroid": c["centroid"],
                                "wall_trimers": nw, "orig_in_wall_fraction": fw})
                if cur2 is not None:
                    c = det["compartments"][cur2]
                    nw, fw = wall_frac(v, cur2, lab)
                    rec.update({"lumen_area": c["area"], "lumen_head_fraction": c["head_fraction"],
                                "lumen_centroid": c["centroid"], "lumen_orig_in_wall_fraction": fw})
                ol = lab[orig]
                ol = ol[ol >= 0]
                rec["orig_max_cluster_fraction"] = float(np.bincount(ol).max() / nm) if len(ol) else 0.0
                init_series.append(rec)
            prev, prev2 = fr, fr2
            cls = {k: 0 for k in ("micelle", "strip", "closed", "aggregate")}
            cls_tri = dict(cls)
            for c in cl:
                cls[c["cls"]] += 1
                cls_tri[c["cls"]] += c["n_trimers"]
            per.append({"step": step, "n_vesicles": len(v["vesicle_idx"]), "n_enclosed_ge30": det["n_compartments"],
                        "largest_vesicle_area": max([det["compartments"][q]["area"] for q in v["vesicle_idx"]], default=0.0),
                        "head_fractions": [round(l["head_fraction"], 3) for l in v["lining"]],
                        "exterior_percolates": det["exterior_percolates"], "bilayer_order": order,
                        "n_clusters": cls, "trimers_in": cls_tri, "free_trimers": nfree,
                        "largest_cluster": max((c["n_trimers"] for c in cl), default=0),
                        "n_wrapping_clusters": int(sum(c["wraps"] for c in cl))})
        fh1 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        if fh1 != fh0:
            ro_fail.append("snapshot files changed")
        first, last = frames[0][0], frames[-1][0]
        tr = track(ves_frames)["tracks"]
        vt = [{"first_step": t["first_step"], "last_step": t["last_step"], "n_snapshots": t["n_snapshots"],
               "lifetime_tau": t["n_snapshots"] * 1.0, "start": t["start"], "end": t["end"],
               "censored_start": t["first_step"] == first, "censored_end": t["last_step"] == last,
               "area_median": float(np.median(t["areas"])), "area_max": float(max(t["areas"]))} for t in tr]
        out_init = None
        if kind == "P":
            t0 = [t for t in vt if t["first_step"] == 0 and t["start"] == "initial"]
            last_alive = max((r["step"] for r in init_series if r["alive"]), default=None)
            consistent = (len(t0) == 1 and t0[0]["last_step"] == last_alive) or (not t0 and last_alive is None)
            surv = (last_alive * DT) if last_alive is not None else None
            alive = [r for r in init_series if r["alive"]]
            lum = [r for r in init_series if r["lumen_alive"]]
            out_init = {"detected_at_t0": bool(t0), "survival_tau": surv,
                        "censored": last_alive == last, "track_end": t0[0]["end"] if t0 else None,
                        "consistent_with_track": bool(consistent),
                        "area_t0": alive[0]["area"] if alive else None,
                        "area_at_end": alive[-1]["area"] if alive else None,
                        "area_min": min((r["area"] for r in alive), default=None),
                        "orig_in_wall_at_end": alive[-1]["orig_in_wall_fraction"] if alive else None,
                        "lumen_survival_tau": (lum[-1]["step"] * DT) if lum else None,
                        "lumen_censored": bool(lum) and lum[-1]["step"] == last,
                        "lumen_head_fraction_series_first10": [r.get("lumen_head_fraction") for r in init_series[:11]],
                        "series": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}
                                   for r in init_series]}
        rows = list(csv.DictReader(open(rdir / "ledger.csv")))
        bad = [r["step"] for r in rows if not (r["ledger_ok"] == "1" and r["atoms_ok"] == "1" and r["bonds_ok"] == "1")]
        m = list(csv.DictReader(open(rdir / "metrics.csv")))
        fin = np.load(rdir / "final_state.npz")
        b0 = frames[0][3]
        return {
            "id": rid, "ok": True, "kind": kind, "snapshots": len(frames), "read_only_failures": ro_fail,
            "ledger_checks": len(rows), "ledger_violations": len(bad), "complete": run_done(rdir, steps),
            "bonds_unchanged": bool(np.array_equal(fin["bonds"], b0)),
            "reaction_events": {k: int(m[-1][k]) for k in ("form_events", "break_events", "swap_events")},
            "R_final": float(m[-1]["R_integrator"]),
            "vesicle_tracks": vt, "longest_vesicle_tau": max((t["lifetime_tau"] for t in vt), default=0.0),
            "vesicle_ge50": any(t["lifetime_tau"] >= EXIST_TAU for t in vt),
            "initial_vesicle": out_init, "per_snapshot": per,
        }
    except Exception as e:  # noqa: BLE001
        return {"id": rid, "ok": False, "error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-2500:]}


# ------------------------------------------------------------------ media

def _frame(rdir, step):
    import numpy as np
    from scan_compartments import load_run
    info, frames = load_run(rdir)
    f = [x for x in frames if x[0] == step and x[1].startswith("snapshots/")][0]
    return info, f[2], f[3]


def frame_img(rdir, step, size, window=None, label=""):
    from ark_oracle.amphi import vesicles
    info, pos, bonds = _frame(rdir, step)
    v = vesicles(pos, info["types"], bonds, info["L"])
    det = v["det"]
    n, h = det["params"]["n"], det["params"]["h"]
    tint = [(c["_cells"], n, h, (0, 158, 115, 110) if q in v["vesicle_idx"] else (240, 228, 66, 110))
            for q, c in enumerate(det["compartments"])]
    return render_frame(pos, info["types"], bonds, info["L"], size, window, tint, label)


def strip(rdir, run, res, out_png, times=STRIP_T, W=40.0, panel=330):
    from PIL import Image
    ser = {r["step"]: r for r in res["initial_vesicle"]["series"]}
    L = json.loads((rdir / "config.json").read_text())["L"]
    centre = (L / 2, L / 2)
    imgs = []
    last_c = centre
    for t in times:
        st = int(round(t / DT))
        for s2 in sorted(ser):
            if s2 <= st and ser[s2]["lumen_alive"]:
                last_c = tuple(ser[s2]["lumen_centroid"])
        a = ser.get(st, {})
        lab = f"t={t}" + (f" vesicle {a['area']:.0f}" if a.get("alive") else
                          (f" lumen {a['lumen_area']:.0f}, H {a['lumen_head_fraction']:.2f}" if a.get("lumen_alive") else " no lumen"))
        imgs.append(frame_img(rdir, st, panel, (last_c[0], last_c[1], W), lab))
    out = Image.new("RGB", (panel * len(imgs) + 4 * (len(imgs) - 1), panel + 22), (255, 255, 255))
    from PIL import ImageDraw
    for k, im in enumerate(imgs):
        out.paste(im, (k * (panel + 4), 22))
    ImageDraw.Draw(out).text((4, 4), run, fill=(40, 40, 40))
    out.save(out_png)


def plots(plan, res, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, ax = plt.subplots(1, 4, figsize=(19, 4))
    col = {"pi2": "#D55E00", "3pi4": "#0072B2"}
    ls = {"off": "-", "on": "--"}
    for r in plan.runs():
        x = res[r["id"]]
        if r["kind"] == "P":
            se = x["initial_vesicle"]["series"]
            t = np.array([s["step"] for s in se]) * DT
            a = np.array([s.get("lumen_area", np.nan) if s["lumen_alive"] else np.nan for s in se])
            w = np.array([s.get("lumen_orig_in_wall_fraction", np.nan) if s["lumen_alive"] else np.nan for s in se])
            mc = np.array([s["orig_max_cluster_fraction"] for s in se])
            lab = f"θH {r['th']}, bend {r['b']}" if r["s"] == plan.seeds[0] else None
            ax[0].plot(t, a, color=col[r["th"]], ls=ls[r["b"]], lw=0.9, label=lab)
            ax[1].plot(t, w, color=col[r["th"]], ls=ls[r["b"]], lw=0.9, label=lab)
            ax[2].plot(t, mc, color=col[r["th"]], ls=ls[r["b"]], lw=0.9, label=lab)
        else:
            t = np.array([p["step"] for p in x["per_snapshot"]]) * DT
            ax[3].plot(t, [p["bilayer_order"] for p in x["per_snapshot"]], color="#009E73" if r["b"] == "off" else "#E69F00",
                       lw=0.8, label=f"R bend {r['b']}" if r["s"] == plan.seeds[0] else None)
    ax[0].set_title("P: area of the initial lumen (any lining, D1 secondary)")
    ax[0].set_ylabel("σ² (detector empty-cell area)")
    ax[1].set_title("P: original membrane trimers in the lumen wall")
    ax[2].set_title("P: original trimers in one cluster (track-free)")
    ax[3].set_title("R (θH = 3π/4): bilayer order")
    for a in ax:
        a.set_xlabel("t (τ)")
        a.legend(frameon=False, fontsize=7)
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
    out = EXP_DIR if not plan.quick else RUNS / "exp-007b-quick-analysis"
    media = out / "media"
    media.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(min(workers, len(runs))) as pool:
        lst = pool.map(analyze_run, [(r["id"], plan.steps, r["kind"]) for r in runs])
    print(f"analysed {len(lst)} runs in {time.time() - t0:.0f}s", flush=True)
    bad = [x for x in lst if not x["ok"]]
    if bad:
        for b in bad:
            print(b["id"], b["error"], b["trace"])
        raise SystemExit("analysis failed")
    res = {x["id"]: x for x in lst}
    arms = {}
    for r in runs:
        arms.setdefault(arm_of(r), []).append(res[r["id"]])
    arm_out = {}
    for a, rs in arms.items():
        ps = [p for x in rs for p in x["per_snapshot"]]
        d = {"runs": [x["id"] for x in rs],
             "bilayer_order_mean_per_run": [round(float(np.mean([p["bilayer_order"] for p in x["per_snapshot"]])), 4) for x in rs],
             "bilayer_order_final_per_run": [round(x["per_snapshot"][-1]["bilayer_order"], 4) for x in rs],
             "cluster_fraction_mean": {k: round(float(np.mean([p["trimers_in"][k] for p in ps])) / N_MOL, 4)
                                       for k in ("micelle", "strip", "aggregate", "closed")}
                                      | {"free": round(float(np.mean([p["free_trimers"] for p in ps])) / N_MOL, 4)},
             "final_clusters_per_run": [x["per_snapshot"][-1]["n_clusters"] | {"free_trimers": x["per_snapshot"][-1]["free_trimers"],
                                        "largest": x["per_snapshot"][-1]["largest_cluster"]} for x in rs],
             "vesicle_snapshots_per_run": [int(sum(p["n_vesicles"] > 0 for p in x["per_snapshot"])) for x in rs],
             "longest_vesicle_track_tau_per_run": [x["longest_vesicle_tau"] for x in rs],
             "R_per_tau_per_atom_per_run": [x["R_final"] / (plan.steps * DT) / (3 * N_MOL) for x in rs]}
        if rs[0]["kind"] == "P":
            iv = [x["initial_vesicle"] for x in rs]
            d.update({"initial_vesicle_survival_tau_per_run": [v["survival_tau"] for v in iv],
                      "censored_per_run": [v["censored"] for v in iv],
                      "track_end_per_run": [v["track_end"] for v in iv],
                      "area_t0_end_min_per_run": [[v["area_t0"], v["area_at_end"], v["area_min"]] for v in iv],
                      "orig_in_wall_at_end_per_run": [v["orig_in_wall_at_end"] for v in iv],
                      "secondary_lumen_survival_tau_per_run": [v["lumen_survival_tau"] for v in iv],
                      "secondary_lumen_censored_per_run": [v["lumen_censored"] for v in iv],
                      "orig_max_cluster_fraction_final_per_run": [v["series"][-1]["orig_max_cluster_fraction"] for v in iv],
                      "holds": all(v["survival_tau"] is not None and v["survival_tau"] >= HOLD_TAU for v in iv)})
        else:
            d.update({"runs_with_vesicle_track_ge50tau": int(sum(x["vesicle_ge50"] for x in rs)),
                      "self_assembles": any(x["vesicle_ge50"] for x in rs)})
        arm_out[a] = d
    checks = {
        "invariants": {"pass": all(x["ledger_violations"] == 0 for x in lst),
                       "detail": f"{sum(x['ledger_checks'] for x in lst)} ledger checks, {sum(x['ledger_violations'] for x in lst)} violations"},
        "no_reactions": {"pass": all(x["bonds_unchanged"] and not any(x["reaction_events"].values()) for x in lst)},
        "read_only": {"pass": all(not x["read_only_failures"] for x in lst),
                      "detail": f"sha256 around {sum(x['snapshots'] for x in lst)} snapshot analyses and of every snapshot file"},
        "initial_vesicle_detected_at_t0": all(x["initial_vesicle"]["detected_at_t0"] for x in lst if x["kind"] == "P"),
        "initial_follow_consistent_with_track": all(x["initial_vesicle"]["consistent_with_track"] for x in lst if x["kind"] == "P"),
        "snapshots_per_run": sorted({x["snapshots"] for x in lst}),
    }
    crit = {"holdable_arms": [a for a, d in arm_out.items() if d.get("holds")],
            "self_assembling_arms": [a for a, d in arm_out.items() if d.get("self_assembles")]}
    renders = {}
    for r in runs:
        st = res[r["id"]]["per_snapshot"][-1]["step"]
        fn = f"final_{r['id'].replace(plan.prefix + '-', '')}.png"
        frame_img(RUNS / r["id"], st, 1000, label=f"{r['id']}  t = {st * DT:.0f} tau (heads vermillion, tails blue; "
                                                  "green = head-lined region, yellow = other enclosed >= 30)").save(media / fn)
        renders[r["id"]] = {"final": fn}
        if r["kind"] == "P":
            fs = f"strip_{r['id'].replace(plan.prefix + '-', '')}.png"
            strip(RUNS / r["id"], r["id"], res[r["id"]], media / fs, STRIP_T if not plan.quick else (0, 2, 4, 6, 8, 12))
            renders[r["id"]]["strip"] = fs
    plots(plan, res, media)
    cfg0 = json.loads((RUNS / runs[0]["id"] / "config.json").read_text())
    result = {
        "experiment": "exp-007b", "title": "Can v0.2.3 hold a pre-built vesicle, and do neutral-head amphiphiles self-assemble one?",
        "track": "A (designed, labelled existence proof)", "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "spec_version": SPEC_VERSION, "git_commit": cfg0.get("git_commit"),
        "setup": {"N": 3 * N_MOL, "density": 0.4, "steps": plan.steps, "dt": DT, "snapshots_every_tau": 1,
                  "theta_H": {k: v for k, v in THETA.items()}, "seeds": list(plan.seeds), "p_att": 0.0,
                  "vesicle_init": cfg0.get("init_info"), "bending_on": {"kappa_T": 10.0, "psi0": "pi", "A_s": 0.0}},
        "checks": checks, "criteria": crit, "arms": arm_out, "renders": renders,
        "per_run": {x["id"]: {k: v for k, v in x.items() if k not in ("per_snapshot", "trace")} for x in lst},
        "media": sorted(p.name for p in media.glob("*.png")),
    }
    (out / "result.json").write_text(json.dumps(result, indent=1, default=float))
    print(json.dumps({"checks": checks, "criteria": crit,
                      "arms": {a: {k: v for k, v in d.items() if k != "runs"} for a, d in arm_out.items()}}, indent=1, default=float))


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
