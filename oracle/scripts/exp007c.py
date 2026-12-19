"""exp-007c "Is attraction strength (ε₀) what stops v0.2.3 from holding a vesicle?" — runs and
analysis as preregistered in lab/experiments/exp-007c-attraction-strength/README.md (choices in
Deviations D1).

    python scripts/exp007c.py run [--workers 8] [--quick] [--explore]
    python scripts/exp007c.py status [--quick] [--explore]
    python scripts/exp007c.py analyze [--workers 8] [--quick] [--explore]

Exactly the exp-007b P arm at θ_H = 3π/4 (scripts/exp007b.py: pre-built ring + 901 outside trimers,
reactions off, N = 3,000, density 0.4, T = 1, 500 τ, snapshots every 1 τ from t = 0) with
RunConfig.scale_eps = s_ε ∈ {2, 3} (Track A, labelled), bending off/on, seeds 1, 2.
Run ids exp-007c-e<s_ε>-bend<off|on>-s<seed>. --explore: the exploratory random-start runs
(only for arms that hold; recorded in Deviations before running).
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

import exp007b as B  # noqa: E402

EXP_DIR = REPO / "lab" / "experiments" / "exp-007c-attraction-strength"
RUNS = REPO / "runs"
DT = 0.001
N_MOL = 1000
HOLD_TAU = 200.0
COLLAPSE_MAX = 7
STRIP_T = (0, 1, 2, 5, 10, 50, 100, 250, 500)
EXPLORE = []      # filled from Deviations if an arm holds: [(s_eps, bend)]


class Plan:
    def __init__(self, quick=False, explore=False):
        self.quick = quick
        self.explore = explore
        self.steps = 12_000 if quick else 500_000
        self.prefix = "exp-007c-quick" if quick else "exp-007c"
        self.seeds = (1,) if quick else (1, 2)

    def run_id(self, kind, e, b, s):
        return f"{self.prefix}-{'' if kind == 'P' else 'R-'}e{e:g}-bend{b}-s{s}"

    def runs(self):
        if self.explore:
            return [{"id": self.run_id("R", e, b, 1), "kind": "R", "e": e, "b": b, "s": 1} for e, b in EXPLORE]
        return [{"id": self.run_id("P", e, b, s), "kind": "P", "e": e, "b": b, "s": s}
                for e in (2.0, 3.0) for b in ("off", "on") for s in self.seeds]


def cfg_for(plan: Plan, r):
    cfg = B.cfg_for(B.Plan(plan.quick), {"id": r["id"], "kind": r["kind"], "th": "3pi4", "b": r["b"], "s": r["s"]})
    cfg.experiment = "exp-007c" + ("-quick" if plan.quick else "")
    cfg.steps = plan.steps
    cfg.scale_eps = float(r["e"])
    cfg.notes = (f"[Track A, designed, labelled existence proof] exp-007c {r['kind']} arm, theta_H = 3pi/4, "
                 f"scale_eps = {r['e']:g}, bending {r['b']}; reactions off (p_att = 0)"
                 + ("; EXPLORATORY random start (no criterion)" if r["kind"] == "R" else ""))
    return cfg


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


def cmd_run(plan, workers):
    import multiprocessing as mp
    todo = [r for r in plan.runs() if not B.run_done(RUNS / r["id"], plan.steps)]
    print(f"{len(todo)} runs to do, {workers} workers", flush=True)
    with mp.get_context("spawn").Pool(min(workers, max(1, len(todo)))) as pool:
        for rid, st, el in pool.imap_unordered(worker, [(plan, r) for r in todo]):
            print(time.strftime("%H:%M:%S"), rid, st, f"{el:.0f}s", flush=True)


def cmd_status(plan):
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


# ------------------------------------------------------------------ extra per-snapshot measures

def max_close(pos, L, r=1.0):
    """Max over atoms of the number of other atoms at distance < r (minimum image). Read-only."""
    import numpy as np
    p = np.array(pos, dtype=np.float64, copy=True)
    best = 0
    for a in range(0, len(p), 500):
        d = p[a:a + 500, None, :] - p[None, :, :]
        d -= L * np.rint(d / L)
        c = ((d ** 2).sum(-1) < r * r).sum(1) - 1
        best = max(best, int(c.max()))
    return best


def ring_metrics(pos, L, n_in, n_mem):
    """Thickness and order of the original ring (D1). Read-only."""
    import numpy as np
    p = np.array(pos, dtype=np.float64, copy=True)
    m = np.arange(n_mem)
    c0 = np.array([L / 2, L / 2])
    rel = p[:3 * n_mem] - c0
    rel -= L * np.rint(rel / L)
    cen = rel.mean(0)
    rel = rel - cen
    r = np.linalg.norm(rel, axis=1)
    h, mid, end = 3 * m, 3 * m + 1, 3 * m + 2
    inner = m < n_in
    thick = float(r[h[~inner]].mean() - r[h[inner]].mean())
    nv = rel[mid] - rel[end]
    nv /= np.linalg.norm(nv, axis=1)[:, None]
    rhat = rel[mid] / np.maximum(np.linalg.norm(rel[mid], axis=1), 1e-12)[:, None]
    s = (nv * rhat).sum(1)
    sgn = np.where(inner, -1.0, 1.0)
    return {"thickness": thick, "r_inner_heads": float(r[h[inner]].mean()), "r_outer_heads": float(r[h[~inner]].mean()),
            "radial_order": float((sgn * s).mean()), "correct_orientation_fraction": float(((sgn * s) > 0.5).mean())}


def analyze_run(args):
    rid, steps, kind = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import hashlib
    import numpy as np
    from scan_compartments import load_run
    try:
        res = B.analyze_run((rid, steps, kind))
        if not res["ok"]:
            return res
        rdir = RUNS / rid
        cfg = json.loads((rdir / "config.json").read_text())
        info, frames = load_run(rdir)
        frames = [f for f in frames if f[1].startswith("snapshots/")]
        L = info["L"]
        mc, ring = [], []
        for step, src, pos, bonds in frames:
            h0 = hashlib.sha256(pos.tobytes()).hexdigest()
            mc.append(max_close(pos, L))
            if kind == "P":
                ring.append({"step": step} | ring_metrics(pos, L, cfg["init_info"]["n_inner"], cfg["init_info"]["n_membrane"]))
            if hashlib.sha256(pos.tobytes()).hexdigest() != h0:
                res["read_only_failures"].append(f"extra {step}")
        res["max_close"] = mc
        res["max_close_max"] = int(max(mc))
        res["collapsed"] = bool(max(mc) > COLLAPSE_MAX)
        res["ring"] = ring
        res["eps_used"] = cfg.get("energy_scaling", {}).get("eps_used")
        return res
    except Exception as e:  # noqa: BLE001
        return {"id": rid, "ok": False, "error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-2500:]}


def plots(plan, res, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, ax = plt.subplots(1, 5, figsize=(23, 4))
    col = {2.0: "#0072B2", 3.0: "#D55E00"}
    ls = {"off": "-", "on": "--"}
    for r in plan.runs():
        x = res[r["id"]]
        lab = f"sε {r['e']:g}, bend {r['b']}" if r["s"] == plan.seeds[0] else None
        t = np.arange(len(x["max_close"]))
        ax[4].plot(t, x["max_close"], color=col.get(r["e"], "k"), ls=ls[r["b"]], lw=0.8, label=lab)
        if r["kind"] != "P":
            continue
        se = x["initial_vesicle"]["series"]
        tt = np.array([s["step"] for s in se]) * DT
        ax[0].plot(tt, [s.get("lumen_area", np.nan) if s["lumen_alive"] else np.nan for s in se],
                   color=col[r["e"]], ls=ls[r["b"]], lw=0.9, label=lab)
        ax[0].plot(tt, [s.get("area", np.nan) if s["alive"] else np.nan for s in se], color=col[r["e"]], ls=ls[r["b"]], lw=2.5, alpha=0.4)
        ax[1].plot(tt, [s["orig_max_cluster_fraction"] for s in se], color=col[r["e"]], ls=ls[r["b"]], lw=0.9, label=lab)
        rg = x["ring"]
        ax[2].plot(tt, [q["thickness"] for q in rg], color=col[r["e"]], ls=ls[r["b"]], lw=0.9, label=lab)
        ax[3].plot(tt, [q["radial_order"] for q in rg], color=col[r["e"]], ls=ls[r["b"]], lw=0.9, label=lab)
    ax[0].set_title("lumen area (thin: any lining; thick: head-lined)")
    ax[1].set_title("original 99 trimers in one cluster")
    ax[2].set_title("ring thickness (outer − inner head radius, σ)")
    ax[3].set_title("ring radial order (1 = as built)")
    ax[4].set_title(f"max atoms within 1σ of an atom (void if > {COLLAPSE_MAX})")
    ax[4].axhline(COLLAPSE_MAX, color="k", lw=0.6, ls=":")
    for a in ax:
        a.set_xlabel("t (τ)")
        a.legend(frameon=False, fontsize=7)
    for a in ax[:4]:
        a.set_xscale("symlog", linthresh=1.0)
    fig.tight_layout()
    fig.savefig(out / ("summary.png" if not plan.explore else "explore_summary.png"), dpi=110)
    plt.close(fig)


def cmd_analyze(plan, workers):
    import multiprocessing as mp
    import numpy as np
    from ark_oracle.config import SPEC_VERSION
    runs = plan.runs()
    missing = [r["id"] for r in runs if not B.run_done(RUNS / r["id"], plan.steps)]
    if missing:
        raise SystemExit(f"runs not finished: {missing}")
    out = EXP_DIR if not plan.quick else RUNS / "exp-007c-quick-analysis"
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
        arms.setdefault(f"{'' if r['kind'] == 'P' else 'R-'}e{r['e']:g}-bend{r['b']}", []).append((r, res[r["id"]]))
    arm_out = {}
    for a, rr in arms.items():
        xs = [x for _, x in rr]
        d = {"runs": [x["id"] for x in xs], "max_close_max_per_run": [x["max_close_max"] for x in xs],
             "void_collapsed": any(x["collapsed"] for x in xs),
             "bilayer_order_mean_per_run": [round(float(np.mean([p["bilayer_order"] for p in x["per_snapshot"]])), 4) for x in xs],
             "final_clusters_per_run": [x["per_snapshot"][-1]["n_clusters"] | {"free_trimers": x["per_snapshot"][-1]["free_trimers"],
                                        "largest": x["per_snapshot"][-1]["largest_cluster"]} for x in xs],
             "vesicle_snapshots_per_run": [int(sum(p["n_vesicles"] > 0 for p in x["per_snapshot"])) for x in xs],
             "longest_vesicle_track_tau_per_run": [x["longest_vesicle_tau"] for x in xs],
             "R_per_tau_per_atom_per_run": [x["R_final"] / (plan.steps * DT) / (3 * N_MOL) for x in xs]}
        if xs[0]["kind"] == "P":
            iv = [x["initial_vesicle"] for x in xs]

            def ring_at(x, t):
                q = [g for g in x["ring"] if g["step"] == int(round(t / DT))]
                return {k: round(v, 3) for k, v in q[0].items() if k != "step"} if q else None
            d.update({"initial_vesicle_survival_tau_per_run": [v["survival_tau"] for v in iv],
                      "censored_per_run": [v["censored"] for v in iv],
                      "track_end_per_run": [v["track_end"] for v in iv],
                      "secondary_lumen_survival_tau_per_run": [v["lumen_survival_tau"] for v in iv],
                      "secondary_lumen_censored_per_run": [v["lumen_censored"] for v in iv],
                      "lumen_head_fraction_t0_10": [v["lumen_head_fraction_series_first10"] for v in iv],
                      "area_t0_end_min_per_run": [[v["area_t0"], v["area_at_end"], v["area_min"]] for v in iv],
                      "orig_max_cluster_fraction_at": {str(t): [x["initial_vesicle"]["series"][min(t, len(x["initial_vesicle"]["series"]) - 1)]
                                                                ["orig_max_cluster_fraction"] for x in xs] for t in (1, 5, 10, 50, 100, 250, 500)},
                      "ring_at": {str(t): [ring_at(x, t) for x in xs] for t in (0, 1, 2, 5, 10, 50, 100, 250, 500)},
                      "holds": (not any(x["collapsed"] for x in xs)) and all(
                          v["survival_tau"] is not None and v["survival_tau"] >= HOLD_TAU for v in iv)})
        arm_out[a] = d
    checks = {
        "invariants": {"pass": all(x["ledger_violations"] == 0 for x in lst),
                       "detail": f"{sum(x['ledger_checks'] for x in lst)} ledger checks, {sum(x['ledger_violations'] for x in lst)} violations"},
        "no_reactions": {"pass": all(x["bonds_unchanged"] and not any(x["reaction_events"].values()) for x in lst)},
        "read_only": {"pass": all(not x["read_only_failures"] for x in lst)},
        "no_core_collapse": {"pass": not any(x["collapsed"] for x in lst),
                             "max_close_per_run": {x["id"]: x["max_close_max"] for x in lst}},
        "initial_vesicle_detected_at_t0": all(x["initial_vesicle"]["detected_at_t0"] for x in lst if x["kind"] == "P"),
        "initial_follow_consistent_with_track": all(x["initial_vesicle"]["consistent_with_track"] for x in lst if x["kind"] == "P"),
        "snapshots_per_run": sorted({x["snapshots"] for x in lst}),
    }
    renders = {}
    for r in runs:
        short = r["id"].replace(plan.prefix + "-", "")
        st = res[r["id"]]["per_snapshot"][-1]["step"]
        fn = f"final_{short}.png"
        B.frame_img(RUNS / r["id"], st, 1000, label=f"{r['id']}  t = {st * DT:.0f} tau (heads vermillion, tails blue; "
                                                    "green = head-lined region, yellow = other enclosed >= 30)").save(media / fn)
        renders[r["id"]] = {"final": fn}
        if r["kind"] == "P":
            fs = f"strip_{short}.png"
            times = STRIP_T if not plan.quick else (0, 1, 2, 5, 10, 12)
            B.strip(RUNS / r["id"], r["id"], res[r["id"]], media / fs, times)
            renders[r["id"]]["strip"] = fs
    plots(plan, res, media)
    cfg0 = json.loads((RUNS / runs[0]["id"] / "config.json").read_text())
    result = {
        "experiment": "exp-007c" + ("-explore" if plan.explore else ""),
        "title": "Is attraction strength (eps0) what stops v0.2.3 from holding a vesicle?",
        "track": "A (designed, labelled existence proof; eps scaled)", "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "spec_version": SPEC_VERSION, "git_commit": cfg0.get("git_commit"),
        "setup": {"base": "exp-007b P arm, theta_H = 3pi/4", "scale_eps": sorted({r["e"] for r in runs}),
                  "seeds": list(plan.seeds), "steps": plan.steps, "dt": DT, "vesicle_init": cfg0.get("init_info"),
                  "eps_used": {r["id"]: res[r["id"]]["eps_used"] for r in runs}},
        "checks": checks, "criteria": {"holding_arms": [a for a, d in arm_out.items() if d.get("holds")]},
        "arms": arm_out, "renders": renders,
        "per_run": {x["id"]: {k: v for k, v in x.items() if k not in ("per_snapshot", "trace", "ring", "max_close")}
                    | {"ring_series": [{k: (round(v, 3) if isinstance(v, float) else v) for k, v in q.items()} for q in x["ring"]],
                       "max_close_series": x["max_close"]} for x in lst},
        "media": sorted(p.name for p in media.glob("*.png")),
    }
    name = "result.json" if not plan.explore else "result-explore.json"
    (out / name).write_text(json.dumps(result, indent=1, default=float))
    print(json.dumps({"checks": checks, "criteria": result["criteria"],
                      "arms": {a: {k: v for k, v in d.items() if k not in ("runs", "ring_at", "lumen_head_fraction_t0_10")}
                               for a, d in arm_out.items()}}, indent=1, default=float))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "status", "analyze"])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--explore", action="store_true")
    a = ap.parse_args(argv)
    plan = Plan(a.quick, a.explore)
    if a.cmd == "run":
        cmd_run(plan, a.workers)
    elif a.cmd == "status":
        cmd_status(plan)
    else:
        cmd_analyze(plan, a.workers)


if __name__ == "__main__":
    main()
