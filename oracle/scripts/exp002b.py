"""exp-002b "Δt invariance of driven entropy production (v0.2.3)" — runs and analysis exactly
as preregistered in lab/experiments/exp-002b-dt-invariance/README.md (ADR-0015).

    python scripts/exp002b.py --workers 4
    python scripts/exp002b.py --analyze-only

Runs: chemistry seeds 101 and 102 x {D, E} (as in exp-002: N = 4000, density 0.4, run seed 1,
two vents R_v = 8 at (L/4, L/4) and (3L/4, 3L/4), T_v = 3 for D and 1 for E), Δt = 0.0005,
6x10⁵ steps (300 τ), p_att = k_att·Δt = 0.05 (spec v0.2.3), observables every 2000 steps.
Run directories runs/exp-002b-c<chem>-<D|E>. The run machinery (worker, observer) is the
exp-002 one (scripts/exp002.py).

Comparison: the exp-002 Δt = 0.001 runs runs/exp-002-c<chem>-<D|E> (p_att = 0.1, identical
to v0.2.3 at that Δt).

Analysis (second half = last 150 τ, 20 consecutive blocks, paired D/E blocks as in exp-002):
  Δ = Σ̇_env(D) − Σ̇_env(E) (k_B per τ), SE = sd(paired block differences)/sqrt(20).
  Break rate of the D run = Break events per τ over the second half (block SE reported).
Pass, per chemistry: |Δ(0.0005) − Δ(0.001)| / Δ(0.001) ≤ 20% AND
  |BR_D(0.0005) − BR_D(0.001)| / BR_D(0.001) ≤ 15%. The experiment passes if both chemistries pass.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import exp002 as X  # noqa: E402

REPO = X.REPO
EXP_DIR = REPO / "lab" / "experiments" / "exp-002b-dt-invariance"
RUNS = X.RUNS
TITLE = "Δt invariance of driven entropy production (v0.2.3)"
CHEMS = [101, 102]
DT_NEW, DT_REF = 0.0005, 0.001
LIM_DELTA, LIM_BREAK = 0.20, 0.15


def plan():
    runs = []
    for c in CHEMS:
        for cond in ("D", "E"):
            runs.append({"id": f"exp-002b-c{c}-{cond}", "chem": c, "cond": cond, "dt": DT_NEW, "steps": 600_000,
                         "obs": 2000, "render": 0, "spot": False, "experiment": "exp-002b"})
    return runs


def ref_specs():
    return {(c, cond): {"id": f"exp-002-c{c}-{cond}", "steps": 300_000} for c in CHEMS for cond in ("D", "E")}


def h1(rD, rE, runs_root=RUNS):
    def load(r):
        m = X.read_metrics(runs_root / r["id"] / "metrics.csv")
        idx = X.second_half(m["step"], r["steps"])
        return m["time"][idx], m["entropy_prod"][idx], m["break_events"][idx]
    tD, SD, BD = load(rD)
    tE, SE_, _ = load(rE)
    assert np.allclose(tD, tE)
    mD, bD = X.block_rates(tD, SD)
    mE, bE = X.block_rates(tE, SE_)
    diff = bD - bE
    mB, bB = X.block_rates(tD, BD)
    n = len(diff)
    return {"sigma_D": mD, "sigma_E": mE, "delta": mD - mE, "delta_se": float(diff.std(ddof=1) / math.sqrt(n)),
            "break_rate_D": mB, "break_rate_D_se": float(bB.std(ddof=1) / math.sqrt(n))}


def analyze(runs, runs_root=RUNS):
    os.environ.setdefault("MPLCONFIGDIR", str(REPO / "oracle" / ".numba_cache" / "mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media = EXP_DIR / "media"
    media.mkdir(parents=True, exist_ok=True)
    ref = ref_specs()
    need = [r["id"] for r in runs] + [v["id"] for v in ref.values()]
    missing = [i for i in need if not (runs_root / i / "metrics.csv").exists()
               or json.loads((runs_root / i / "progress.json").read_text()).get("status") != "done"]
    if missing:
        return {"id": "exp-002b", "title": TITLE, "status": "inconclusive",
                "summary": f"runs not finished: {', '.join(missing)}", "metrics": {}, "checks": [], "media": []}
    byk = {(r["chem"], r["cond"]): r for r in runs}
    cfg = {i: json.loads((runs_root / i / "config.json").read_text()) for i in need}
    per, checks = {}, []
    for c in CHEMS:
        new = h1(byk[(c, "D")], byk[(c, "E")], runs_root)
        old = h1(ref[(c, "D")], ref[(c, "E")], runs_root)
        rd = abs(new["delta"] - old["delta"]) / abs(old["delta"])
        rb = abs(new["break_rate_D"] - old["break_rate_D"]) / old["break_rate_D"]
        ok = bool(rd <= LIM_DELTA and rb <= LIM_BREAK)
        p_new = cfg[byk[(c, "D")]["id"]]["physics"].get("p_att_effective")
        p_old = cfg[ref[(c, "D")]["id"]]["physics"].get("p_att_effective", cfg[ref[(c, "D")]["id"]]["physics"].get("p_att"))
        per[str(c)] = {"dt0.0005": new, "dt0.001": old, "rel_change_delta": rd, "rel_change_break_rate_D": rb,
                       "p_att": {"dt0.0005": p_new, "dt0.001": p_old}, "pass": ok}
        checks.append({"name": f"chem {c}: Δt invariance of Σ̇(D) − Σ̇(E) (≤ 20%) and D Break rate (≤ 15%)",
                       "pass": ok, "status": "pass" if ok else "fail",
                       "detail": f"Δ = {old['delta']:.1f} ± {old['delta_se']:.1f} (Δt 0.001) vs {new['delta']:.1f} ± "
                                 f"{new['delta_se']:.1f} (Δt 0.0005) per τ, change {100 * rd:.1f}% (limit 20%); "
                                 f"D Break rate {old['break_rate_D']:.0f} ± {old['break_rate_D_se']:.0f} vs "
                                 f"{new['break_rate_D']:.0f} ± {new['break_rate_D_se']:.0f} per τ, change {100 * rb:.1f}% "
                                 f"(limit 15%); p_att {p_old} vs {p_new}"})
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    x = np.arange(len(CHEMS))
    for k, (key, lab) in enumerate((("dt0.001", "Δt 0.001 (exp-002)"), ("dt0.0005", "Δt 0.0005 (exp-002b)"))):
        ax[0].bar(x + (k - 0.5) * 0.35, [per[str(c)][key]["delta"] for c in CHEMS], 0.35,
                  yerr=[per[str(c)][key]["delta_se"] for c in CHEMS], label=lab)
        ax[1].bar(x + (k - 0.5) * 0.35, [per[str(c)][key]["break_rate_D"] for c in CHEMS], 0.35,
                  yerr=[per[str(c)][key]["break_rate_D_se"] for c in CHEMS], label=lab)
    for a, t in zip(ax, ["Σ̇(D) − Σ̇(E)  (k_B per τ)", "Break events per τ, D run"]):
        a.set_xticks(x, [f"chem {c}" for c in CHEMS]); a.set_title(t, fontsize=10)
    ax[0].legend(fontsize=8)
    fig.suptitle("exp-002b: Δt invariance under spec v0.2.3 (second half, 20-block SE)")
    fig.tight_layout(); fig.savefig(media / "exp002b_dt_invariance.png", dpi=110); plt.close(fig)
    allok = all(c["pass"] for c in checks)
    summary = (f"{'PASSED' if allok else 'FAILED'}: " + "; ".join(
        f"chem {c}: Δ change {100 * per[str(c)]['rel_change_delta']:.1f}%, D Break-rate change "
        f"{100 * per[str(c)]['rel_change_break_rate_D']:.1f}%" for c in CHEMS)
        + f". New runs spec {cfg[runs[0]['id']]['spec_version']}, reference runs spec {cfg[ref[(101, 'D')]['id']]['spec_version']}.")
    return {"id": "exp-002b", "title": TITLE, "status": "passed" if allok else "failed", "summary": summary,
            "metrics": {"per_chemistry": per, "limits": {"delta": LIM_DELTA, "break_rate_D": LIM_BREAK}},
            "checks": checks, "media": ["media/exp002b_dt_invariance.png"],
            "runs": [r["id"] for r in runs], "reference_runs": [v["id"] for v in ref.values()],
            "spec_version": cfg[runs[0]["id"]]["spec_version"], "git_commit": cfg[runs[0]["id"]].get("git_commit")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--analyze-only", action="store_true")
    a = ap.parse_args(argv)
    runs = plan()
    if not a.analyze_only:
        X.warm_cache()
        os.environ["NUMBA_NUM_THREADS"] = "1"
        t0 = time.time()
        with mp.get_context("spawn").Pool(processes=min(a.workers, len(runs))) as pool:
            for res in pool.imap_unordered(X.run_one, runs):
                print(f"[{time.time() - t0:7.0f}s] {res['id']}: {res['status']}", flush=True)
                if "trace" in res:
                    print(res["trace"], file=sys.stderr)
    result = analyze(runs)
    EXP_DIR.mkdir(parents=True, exist_ok=True)
    path = EXP_DIR / "result.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    os.replace(tmp, path)
    print(json.dumps({k: result[k] for k in ("status", "summary")}, indent=1))
    for c in result["checks"]:
        print(f"  [{c['status']:>4}] {c['name']}: {c['detail']}")
    print(path)


if __name__ == "__main__":
    main()
