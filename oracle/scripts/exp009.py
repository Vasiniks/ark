"""exp-009 "Which prior constants let random chemistries hold covalent rings?" (decides ADR-0019) —
runs and analysis as preregistered in lab/experiments/exp-009-prior-bond-scale/README.md (choices in
Deviations D1).

    python scripts/exp009.py run [--workers 8] [--quick]   # 192 oracle runs, 1 numba thread each, resumable
    python scripts/exp009.py status [--quick]
    python scripts/exp009.py analyze [--workers 8] [--quick]

Track B: §3.5 random chemistries, seeds 1001–1048, × arms
  base: s_B = 1, G0 = 4, G0s = 3 (spec v0.2.3, no overrides)
  G:    s_B = 1, G0 = 7, G0s = 6 (physics_overrides)
  B:    s_B = 2 (RunConfig.scale_B; B₁ 4 → 8), G0 = 4, G0s = 3
  BG:   s_B = 2, G0 = 7, G0s = 6
N = 2000, density 0.4, no vents (uniform T = 1), Δt = 0.001, 600 τ, run seed 1, snapshots every 1 τ
over 300–600 τ (301), metrics + ledger every 1 τ, checkpoints every 50 τ.
Run ids exp-009-c<seed>-<arm>.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
ORACLE = HERE.parent
REPO = ORACLE.parent
sys.path.insert(0, str(ORACLE))
sys.path.insert(0, str(HERE))

EXP_DIR = REPO / "lab" / "experiments" / "exp-009-prior-bond-scale"
RUNS = REPO / "runs"
DT = 0.001
SEEDS = tuple(range(1001, 1049))
ARMS = {"base": (1.0, None), "G": (1.0, (7.0, 6.0)), "B": (2.0, None), "BG": (2.0, (7.0, 6.0))}
ORDER = ("G", "B", "BG")          # decision order: smallest change first
PERSIST_TAU = 100.0
FRAC_MIN = 0.20
TURNOVER_MIN = 0.01


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        self.N = 2000
        self.steps = 20_000 if quick else 600_000
        self.snap = 1000
        self.snap_start = self.steps // 2
        self.prefix = "exp-009-quick" if quick else "exp-009"
        self.seeds = SEEDS[:2] if quick else SEEDS

    def run_id(self, seed, arm):
        return f"{self.prefix}-c{seed}-{arm}"

    def runs(self):
        return [{"id": self.run_id(s, a), "seed": s, "arm": a} for s in self.seeds for a in ARMS]


def cfg_for(plan, r):
    from ark_oracle.config import RunConfig
    sB, g = ARMS[r["arm"]]
    ov = {"G0": g[0], "G0s": g[1]} if g else {}
    return RunConfig(run_id=r["id"], experiment="exp-009" + ("-quick" if plan.quick else ""), N=plan.N, density=0.4,
                     steps=plan.steps, run_seed=1, chemistry={"seed": r["seed"]}, vents=[], dt=DT, integrator="lm",
                     n_obs=1000, n_check=1000, snapshot_every=plan.snap, snapshot_start=plan.snap_start,
                     checkpoint_every=50_000, threads=1, scale_B=sB, physics_overrides=ov,
                     notes=f"[Track B, ADR-0019 candidate constants] exp-009 arm {r['arm']}: B1 = {4 * sB:g} "
                           f"(s_B = {sB:g}), G0 = {g[0] if g else 4:g}, G0s = {g[1] if g else 3:g}")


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


def cmd_run(plan, workers):
    import multiprocessing as mp
    todo = [r for r in plan.runs() if not run_done(RUNS / r["id"], plan.steps)]
    # longest-first is unknown; interleave arms so that slow arms do not pile up at the end
    print(f"{len(todo)} runs to do, {workers} workers", flush=True)
    with mp.get_context("spawn").Pool(workers) as pool:
        for rid, st, el in pool.imap_unordered(worker, [(plan, r) for r in todo]):
            print(time.strftime("%H:%M:%S"), rid, st, f"{el:.0f}s", flush=True)


def cmd_status(plan):
    n = {"done": 0, "running": 0, "failed": 0, "missing": 0}
    sps = []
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
        if d.get("steps_per_sec"):
            sps.append(d["steps_per_sec"])
    print(n, "mean steps/s", sum(sps) / max(1, len(sps)))


# ------------------------------------------------------------------ analysis

def analyze_one(args):
    """exp-006's read-only per-run analysis (rings, ADR-0016 compartments, molecules; sha256 checks)
    plus the window turnover and gel measures from metrics.csv."""
    rid, steps, snap_start = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import numpy as np
    import exp006 as E
    res = E.analyze_run((rid, steps))
    if not res["ok"]:
        return res
    m = list(csv.DictReader(open(RUNS / rid / "metrics.csv")))
    w = [row for row in m if snap_start <= int(row["step"]) <= steps]
    nb = np.array([float(row["n_bonds"]) for row in w])
    lm = np.array([float(row["largest_molecule"]) for row in w])
    span = (int(w[-1]["step"]) - int(w[0]["step"])) * DT
    brk = int(w[-1]["break_events"]) - int(w[0]["break_events"])
    swp = int(w[-1]["swap_events"]) - int(w[0]["swap_events"])
    frm = int(w[-1]["form_events"]) - int(w[0]["form_events"])
    nbm = float(nb.mean())
    res["window"] = {"tau": span, "break_events": brk, "swap_events": swp, "form_events": frm,
                     "n_bonds_mean": nbm,
                     "turnover_break_per_bond_per_tau": brk / nbm / span if nbm > 0 else 0.0,
                     "turnover_break_plus_swap_per_bond_per_tau": (brk + swp) / nbm / span if nbm > 0 else 0.0,
                     "largest_molecule_median": float(np.median(lm)), "largest_molecule_max": float(lm.max())}
    res["gel"] = bool(np.median(lm) > 0.5 * 2000)
    res["ring_persistent"] = any(t["lifetime_tau"] >= PERSIST_TAU for t in res["ring_tracks"])
    res["comp_persistent"] = any(t["lifetime_tau"] >= PERSIST_TAU for t in res["comp_tracks"])
    res["steps_per_sec"] = json.loads((RUNS / rid / "progress.json").read_text()).get("steps_per_sec")
    return res


def plots(plan, by, conds, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import exp006 as E
    n = len(plan.seeds)
    arms = list(ARMS)
    cols = {"base": "#999999", "G": "#0072B2", "B": "#009E73", "BG": "#D55E00"}
    fig, ax = plt.subplots(1, 4, figsize=(18, 4))
    x = np.arange(len(arms))
    k = [conds[a]["ring_persistent_chemistries"] for a in arms]
    ci = [E.wilson(v, n) for v in k]
    ax[0].bar(x, [v / n for v in k], 0.6, color=[cols[a] for a in arms])
    ax[0].errorbar(x, [v / n for v in k], yerr=[[max(0, k[i] / n - ci[i][0]) for i in range(len(arms))],
                                                [max(0, ci[i][1] - k[i] / n) for i in range(len(arms))]],
                   fmt="none", ecolor="k", capsize=3, lw=1)
    ax[0].axhline(FRAC_MIN, color="k", ls="--", lw=0.8, label="decision: ≥ 20%")
    ax[0].set_xticks(x, arms)
    ax[0].set_ylabel(f"ring-persistent fraction (of {n}; Wilson 95%)")
    ax[0].set_title("some ring (≥ 18) track ≥ 100 τ")
    ax[0].legend(frameon=False, fontsize=7)
    for i, a in enumerate(arms):
        tv = [max(r["window"]["turnover_break_per_bond_per_tau"], 1e-5) for r in by[a]]
        ax[1].scatter(np.full(len(tv), i) + np.linspace(-0.2, 0.2, len(tv)), tv, s=8, color=cols[a])
        ax[1].plot([i - 0.3, i + 0.3], [conds[a]["turnover_median"]] * 2, color="k", lw=2)
        lt = sorted((t["lifetime_tau"] for r in by[a] for t in r["ring_tracks"]), reverse=True)
        if lt:
            ax[2].step(lt, np.arange(1, len(lt) + 1), where="post", color=cols[a], label=a)
        bf = [r["bonded_fraction_mean"] for r in by[a]]
        lmx = [r["window"]["largest_molecule_median"] / plan.N for r in by[a]]
        ax[3].scatter(bf, lmx, s=12, color=cols[a], label=a)
    ax[1].set_yscale("log")
    ax[1].axhline(TURNOVER_MIN, color="k", ls="--", lw=0.8)
    ax[1].set_xticks(x, arms)
    ax[1].set_ylabel("Breaks per bond per τ (300–600 τ)")
    ax[1].set_title("turnover per chemistry (bar = median)")
    ax[2].set_xscale("log")
    ax[2].set_yscale("log")
    ax[2].axvline(PERSIST_TAU, color="k", lw=0.6, ls="--")
    ax[2].set_xlabel("ring track lifetime (τ, window 301 τ)")
    ax[2].set_ylabel("tracks with lifetime ≥ x")
    ax[2].set_title("ring lifetimes (all chemistries)")
    ax[2].legend(frameon=False, fontsize=7)
    ax[3].axhline(0.5, color="k", ls="--", lw=0.8)
    ax[3].set_xlabel("bonded-atom fraction")
    ax[3].set_ylabel("largest molecule / N (window median)")
    ax[3].set_title("bonding and gelation per chemistry")
    ax[3].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "summary.png", dpi=110)
    plt.close(fig)


def cmd_analyze(plan, workers):
    import multiprocessing as mp
    import numpy as np
    import exp006 as E
    from ark_oracle.config import SPEC_VERSION
    runs = plan.runs()
    missing = [r["id"] for r in runs if not run_done(RUNS / r["id"], plan.steps)]
    if missing:
        raise SystemExit(f"runs not finished: {missing[:5]} ... ({len(missing)})")
    out = EXP_DIR if not plan.quick else RUNS / "exp-009-quick-analysis"
    media = out / "media"
    media.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(workers) as pool:
        res = pool.map(analyze_one, [(r["id"], plan.steps, plan.snap_start) for r in runs], chunksize=1)
    print(f"analysed {len(res)} runs in {time.time() - t0:.0f}s", flush=True)
    bad = [x for x in res if not x["ok"]]
    if bad:
        for b in bad:
            print(b["id"], b["error"], b.get("trace"))
        raise SystemExit("analysis failed")
    R = {x["id"]: x for x in res}
    by = {a: [R[plan.run_id(s, a)] for s in plan.seeds] for a in ARMS}
    n = len(plan.seeds)
    conds = {}
    for a, (sB, g) in ARMS.items():
        rs = by[a]
        k = sum(r["ring_persistent"] for r in rs)
        tracks = [t for r in rs for t in r["ring_tracks"]]
        pers = [t for t in tracks if t["lifetime_tau"] >= PERSIST_TAU]
        tv = [r["window"]["turnover_break_per_bond_per_tau"] for r in rs]
        tv2 = [r["window"]["turnover_break_plus_swap_per_bond_per_tau"] for r in rs]
        gels = sum(r["gel"] for r in rs)
        kc = sum(r["comp_persistent"] for r in rs)
        conds[a] = {
            "B1": 4 * sB, "s_B": sB, "G0": g[0] if g else 4.0, "G0s": g[1] if g else 3.0,
            "ring_persistent_chemistries": k, "of": n, "fraction": k / n, "wilson95": E.wilson(k, n),
            "ring_persistent_seeds": [s for s, r in zip(plan.seeds, rs) if r["ring_persistent"]],
            "turnover_median": float(np.median(tv)), "turnover_quartiles": np.percentile(tv, [25, 75]).tolist(),
            "turnover_break_plus_swap_median": float(np.median(tv2)),
            "turnover_median_ring_persistent_chemistries": float(np.median([r["window"]["turnover_break_per_bond_per_tau"]
                                                                            for r in rs if r["ring_persistent"]])) if k else None,
            "gel_chemistries": gels, "gel_fraction": gels / n,
            "gel_fraction_among_ring_persistent": (sum(r["gel"] for r in rs if r["ring_persistent"]) / k) if k else None,
            "bonded_fraction_median": float(np.median([r["bonded_fraction_mean"] for r in rs])),
            "bonded_fraction_mean": float(np.mean([r["bonded_fraction_mean"] for r in rs])),
            "n_bonds_mean": float(np.mean([r["window"]["n_bonds_mean"] for r in rs])),
            "largest_molecule_median_of_medians": float(np.median([r["window"]["largest_molecule_median"] for r in rs])),
            "ring_tracks": len(tracks), "ring_tracks_ge100tau": len(pers),
            "chemistries_with_any_ring_ge18": int(sum(r["ring_snapshots"] > 0 for r in rs)),
            "ring_tracks_ge20tau": int(sum(t["lifetime_tau"] >= 20 for t in tracks)),
            "chemistries_with_ring_ge20tau": int(sum(any(t["lifetime_tau"] >= 20 for t in r["ring_tracks"]) for r in rs)),
            "ring_lifetime_quantiles_tau": (np.percentile([t["lifetime_tau"] for t in tracks], [50, 90, 99, 100]).tolist()
                                            if tracks else None),
            "persistent_rings": [{"length": t["length"], "lifetime_tau": t["lifetime_tau"], "censored_end": t["censored_end"],
                                  "censored_start": t["censored_start"], "interior_atoms_mean": round(t["n_inside_mean"], 2),
                                  "area_mean": round(t["area_mean"], 1),
                                  "interior_density": round(t["n_inside_mean"] / t["area_mean"], 3) if t["area_mean"] else None}
                                 for t in sorted(pers, key=lambda t: -t["lifetime_tau"])],
            "persistent_ring_interior_atoms_median": float(np.median([t["n_inside_mean"] for t in pers])) if pers else None,
            "persistent_ring_interior_density_median": float(np.median([t["n_inside_mean"] / t["area_mean"] for t in pers
                                                                        if t["area_mean"]])) if pers else None,
            "longest_ring_tau_per_seed": [r["longest_ring_tau"] for r in rs],
            "ring_track_ends": {e: int(sum(t["end"] == e for t in tracks))
                                for e in ("bond_broken", "bonds_intact_basis_changed", "censored")},
            "compartments": {"chemistries_with_track_ge100tau": kc, "wilson95": E.wilson(kc, n),
                             "chemistries_with_any": int(sum(r["compartment_snapshots"] > 0 for r in rs)),
                             "tracks": int(sum(len(r["comp_tracks"]) for r in rs)),
                             "longest_track_tau": max((r["longest_comp_tau"] for r in rs), default=0.0)},
            "steps_per_sec_mean": float(np.mean([r["steps_per_sec"] or 0 for r in rs])),
        }
    # decision rule (README, fixed)
    qual = {a: conds[a]["fraction"] >= FRAC_MIN and conds[a]["turnover_median"] >= TURNOVER_MIN for a in ORDER}
    sel = next((a for a in ORDER if qual[a]), None)
    decision = {
        "rule": "first of (G, B, BG) with ring-persistent fraction >= 20% and median turnover >= 0.01 Breaks/bond/tau; "
                "none -> ADR-0019 rejected; selected arm with > 50% gels -> flagged for review",
        "qualifies": qual, "selected_arm": sel,
        "selected_gel_fraction": conds[sel]["gel_fraction"] if sel else None,
        "flag_for_review": bool(sel and conds[sel]["gel_fraction"] > 0.5),
        "outcome": ("ADR-0019 rejected" if sel is None else
                    ("flagged for review (gels > 50%)" if conds[sel]["gel_fraction"] > 0.5 else
                     f"ADR-0019 accepted with arm {sel} constants -> spec v0.3")),
    }
    preds = {"base_0pct": conds["base"]["ring_persistent_chemistries"] == 0,
             "G_le_10pct": conds["G"]["fraction"] <= 0.10, "B_le_15pct": conds["B"]["fraction"] <= 0.15,
             "BG_ge_25pct": conds["BG"]["fraction"] >= 0.25,
             "turnover_ratio_base_over_G": conds["base"]["turnover_median"] / conds["G"]["turnover_median"]
             if conds["G"]["turnover_median"] else None,
             "turnover_ratio_B_over_BG": conds["B"]["turnover_median"] / conds["BG"]["turnover_median"]
             if conds["BG"]["turnover_median"] else None}
    checks = {
        "invariants": {"pass": all(r["ledger_violations"] == 0 for r in res),
                       "detail": f"{sum(r['ledger_checks'] for r in res)} ledger checks over {len(res)} runs, "
                                 f"{sum(r['ledger_violations'] for r in res)} violations"},
        "read_only": {"pass": all(not r["read_only_failures"] for r in res),
                      "detail": f"sha256 around {sum(r['snapshots'] for r in res)} ring-tracker + detector calls and of every snapshot file"},
        "snapshots_per_run": sorted({r["snapshots"] for r in res}),
    }
    renders = {}
    for a in ARMS:
        best = None
        for s, r in zip(plan.seeds, by[a]):
            for t in r["ring_tracks"]:
                if best is None or (t["lifetime_tau"], t["length"]) > (best[1]["lifetime_tau"], best[1]["length"]):
                    best = (plan.run_id(s, a), t, s)
        if best:
            renders[a] = E.render_ring(plan, best[0], best[1], media / f"ring_{a}.png",
                                       f"c{best[2]} arm {a}: ring {best[1]['length']} atoms, {best[1]['lifetime_tau']:.0f} tau")
    plots(plan, by, conds, media)
    cfg0 = json.loads((RUNS / runs[0]["id"] / "config.json").read_text())
    result = {
        "experiment": "exp-009", "title": "Which prior constants let random chemistries hold covalent rings? (ADR-0019)",
        "track": "B (random chemistries; candidate constants)", "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "spec_version": SPEC_VERSION, "git_commit": cfg0.get("git_commit"),
        "setup": {"seeds": list(plan.seeds), "arms": {a: {"s_B": v[0], "G0": v[1][0] if v[1] else 4.0,
                                                          "G0s": v[1][1] if v[1] else 3.0} for a, v in ARMS.items()},
                  "N": plan.N, "density": 0.4, "L": cfg0["L"], "steps": plan.steps, "dt": DT, "run_seed": 1,
                  "condition": "E (uniform T = 1)", "snapshot_window_tau": [plan.snap_start * DT, plan.steps * DT],
                  "snapshot_every_tau": plan.snap * DT},
        "method": {"rings": "exp-006 tracker: chordless MCB cycles >= 18, wrapping excluded; identity = exact bond set; "
                            "lifetime = consecutive snapshots x 1 tau, censored at window ends",
                   "ring_persistent": f"some ring track >= {PERSIST_TAU:g} tau",
                   "turnover": "(break_events(600 tau) - break_events(300 tau)) / mean n_bonds(300..600 tau) / 300 tau, "
                               "per chemistry; median over the 48",
                   "gel": "window-median largest molecule > N/2",
                   "compartments": "ADR-0016 (bond walls, 0.25 sigma, 8-connected, >= 20 sigma^2), Jaccard 0.3; "
                                   "persistent = track >= 100 tau",
                   "intervals": "Wilson score 95%"},
        "checks": checks, "decision": decision, "predictions": preds, "arms": conds, "renders": renders,
        "per_run": {x["id"]: {k: v for k, v in x.items() if k not in ("ring_tracks", "ring_lengths_all", "comp_tracks", "trace")}
                    | {"ring_tracks_ge20tau": [{k: v for k, v in t.items() if k != "atoms"} for t in x["ring_tracks"]
                                               if t["lifetime_tau"] >= 20]}
                    for x in res},
        "media": sorted(p.name for p in media.glob("*.png")),
    }
    (out / "result.json").write_text(json.dumps(result, indent=1, default=float))
    short = {a: {k: c[k] for k in ("ring_persistent_chemistries", "wilson95", "turnover_median", "turnover_quartiles",
                                   "gel_chemistries", "bonded_fraction_median", "ring_tracks_ge100tau",
                                   "chemistries_with_ring_ge20tau", "persistent_ring_interior_atoms_median",
                                   "compartments", "steps_per_sec_mean")} for a, c in conds.items()}
    print(json.dumps({"checks": checks, "decision": decision, "predictions": preds, "arms": short}, indent=1, default=float))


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
