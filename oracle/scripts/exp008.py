"""exp-008 "Does covalent ring lifetime follow τ_ring ≈ e^{|B|+G0}/(k·n)?" — runs and analysis as
preregistered in lab/experiments/exp-008-ring-lifetime-scaling/README.md (choices in Deviations D1).

    python scripts/exp008.py run [--workers 8] [--quick]
    python scripts/exp008.py status [--quick]
    python scripts/exp008.py analyze [--quick]

Track A, labelled: one atom type, valence 2, ε = 0, λ = 0 (no catalysis), B = B_cond (designed
table), uniform T = 1, Δt = 0.001. 40 pre-built regular rings (world.initial_rings) of n atoms,
N = 40n, density 0.1. Grid n ∈ {12, 24} × B ∈ {−4, −6, −8} × G0 ∈ {4, 6}, G0s = G0 + 4 (physics
overrides). Run seed 1. 400 τ. A read-only observer reads the bond table every 100 steps and
records each ring's first missing original bond, and the neighbour counts |N_i| (r < r_react) of
the intact original bonds of still-intact rings (for k).
Run ids exp-008-n<n>-B<|B|>-G<G0>.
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

EXP_DIR = REPO / "lab" / "experiments" / "exp-008-ring-lifetime-scaling"
RUNS = REPO / "runs"
DT = 0.001
N_RING = 40
CHECK = 100
MIN_EVENTS = 10


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        self.steps = 20_000 if quick else 400_000
        self.prefix = "exp-008-quick" if quick else "exp-008"

    def runs(self):
        grid = [(n, B, G) for n in (12, 24) for B in (-4, -6, -8) for G in (4, 6)]
        return [{"id": f"{self.prefix}-n{n}-B{abs(B)}-G{G}", "n": n, "B": B, "G0": G, "seed": q + 1}
                for q, (n, B, G) in enumerate(grid)]


def cfg_for(plan, r):
    from ark_oracle.config import RunConfig
    N = N_RING * r["n"]
    chem = {"designed": {"valence": [2], "counts": [N], "eps": [[0.0]], "B": [[float(r["B"])]],
                         "lam": [[[0.0]]], "label": f"exp-008 single-type rings, B = {r['B']}"}}
    return RunConfig(run_id=r["id"], experiment="exp-008" + ("-quick" if plan.quick else ""), N=N, density=0.1,
                     steps=plan.steps, run_seed=r["seed"], chemistry=chem, vents=[], dt=DT, integrator="lm",
                     n_obs=1000, n_check=1000, snapshot_every=50_000, checkpoint_every=0, threads=1,
                     physics_overrides={"G0": float(r["G0"]), "G0s": float(r["G0"]) + 4.0},
                     init={"kind": "rings", "n_ring": N_RING, "ring_size": r["n"], "bond_length": 1.0},
                     notes=f"[Track A, designed, labelled] exp-008 ring lifetime: n = {r['n']}, B = {r['B']}, "
                           f"G0 = {r['G0']}, G0s = {r['G0'] + 4}")


class FirstBreak:
    """Read-only observer (law 6): first missing original bond per ring, every CHECK steps."""

    def __init__(self, n, n_ring, L, rreact):
        import numpy as np
        self.every = CHECK
        self.n, self.n_ring, self.L, self.rr = n, n_ring, L, rreact
        i = np.arange(n_ring * n)
        self.bi = i
        self.bj = (i // n) * n + (i % n + 1) % n
        self.ring_of_bond = i // n
        self.first = np.full(n_ring, -1, dtype=np.int64)
        self.first_bond = np.full(n_ring, -1, dtype=np.int64)
        self.s_sum = 0.0            # Σ over checks and intact bonds of intact rings of (1/|N_i| + 1/|N_j|)
        self.s_bonds = 0            # number of such bond-checks
        self.n_checks = 0
        self.hidden_intervals = 0   # check intervals with ≥ 1 accepted Break while every ring stayed intact
        self.hidden_breaks = 0
        self.clean_intervals = 0
        self.prev_breaks = 0
        self.prev_all_intact = True

    def __call__(self, sim):
        import numpy as np
        b = sim.bonds
        s = int(sim.step)
        present = (b[self.bi] == self.bj[:, None]).any(1)
        alive = self.first < 0
        newly = np.zeros(self.n_ring, dtype=bool)
        miss = ~present
        if miss.any():
            rings = np.unique(self.ring_of_bond[miss])
            for r in rings:
                if self.first[r] < 0:
                    self.first[r] = s
                    self.first_bond[r] = int(self.bi[miss & (self.ring_of_bond == r)][0])
                    newly[r] = True
        nb = int(sim.totals[2])                 # T_BREAK (accepted Breaks, cumulative)
        if s > 0 and self.prev_all_intact:
            self.clean_intervals += 1
            if not newly.any() and nb > self.prev_breaks:
                self.hidden_intervals += 1
                self.hidden_breaks += nb - self.prev_breaks
        self.prev_breaks = nb
        self.prev_all_intact = bool((self.first < 0).all())
        # neighbour counts for k (intact bonds of rings intact at this check)
        keep = alive & ~newly
        if keep.any():
            p = np.asarray(sim.pos)
            idx = np.nonzero(np.repeat(keep, self.n))[0]
            d = p[idx][:, None, :] - p[None, :, :]
            d -= self.L * np.rint(d / self.L)
            cnt = ((d ** 2).sum(-1) < self.rr * self.rr).sum(1) - 1
            nmap = np.zeros(len(p))
            nmap[idx] = cnt
            bsel = keep[self.ring_of_bond]
            bi, bj = self.bi[bsel], self.bj[bsel]
            db = p[bi] - p[bj]
            db -= self.L * np.rint(db / self.L)
            inr = (db ** 2).sum(1) < self.rr * self.rr      # a bond longer than r_react cannot be picked
            ni, nj = nmap[bi], nmap[bj]
            self.s_sum += float((inr * (1.0 / np.maximum(ni, 1) + 1.0 / np.maximum(nj, 1))).sum())
            self.s_bonds += int(bsel.sum())
        self.n_checks += 1

    def to_dict(self):
        return {"first_break_step": self.first.tolist(), "first_break_bond": self.first_bond.tolist(),
                "mean_inv_neighbours_sum": self.s_sum / max(self.s_bonds, 1), "bond_checks": self.s_bonds,
                "n_checks": self.n_checks, "hidden_intervals": self.hidden_intervals,
                "hidden_breaks": self.hidden_breaks, "clean_intervals": self.clean_intervals}


class StepBreak:
    """Secondary, read-only: the same first-break test at every step (exact step resolution), to
    measure what the preregistered 100-step check misses (a break healed within one interval)."""

    def __init__(self, n, n_ring):
        import numpy as np
        self.every = 1
        i = np.arange(n_ring * n)
        self.bi, self.bj, self.ring_of_bond = i, (i // n) * n + (i % n + 1) % n, i // n
        self.first = np.full(n_ring, -1, dtype=np.int64)
        self.done = False

    def __call__(self, sim):
        if self.done:
            return
        miss = ~(sim.bonds[self.bi] == self.bj[:, None]).any(1)
        if miss.any():
            for r in set(self.ring_of_bond[miss].tolist()):
                if self.first[r] < 0:
                    self.first[r] = int(sim.step)
            self.done = bool((self.first >= 0).all())


def worker(args):
    plan, r = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    from ark_oracle.run import Runner
    t0 = time.time()
    try:
        cfg = cfg_for(plan, r)
        import numpy as np
        L = cfg.box
        ob = FirstBreak(r["n"], N_RING, L, cfg.physics().r_react)
        sb = StepBreak(r["n"], N_RING)
        runner = Runner(cfg, RUNS, observers=[ob, sb], quiet=True)
        runner.run()
        out = ob.to_dict() | {"first_break_step_exact": sb.first.tolist(), "steps": int(runner.sim.step), "totals": runner.sim.totals.tolist(), "N": cfg.N, "L": L}
        (RUNS / r["id"] / "first_break.json").write_text(json.dumps(out))
        return r["id"], "done", time.time() - t0
    except Exception as e:  # noqa: BLE001
        return r["id"], f"failed: {type(e).__name__}: {e} {traceback.format_exc()[-800:]}", time.time() - t0


def run_done(rid, steps):
    p = RUNS / rid / "progress.json"
    if not p.exists() or not (RUNS / rid / "first_break.json").exists():
        return False
    d = json.loads(p.read_text())
    return d.get("status") == "done" and int(d.get("step", 0)) >= steps


def cmd_run(plan, workers):
    import multiprocessing as mp
    todo = [r for r in plan.runs() if not run_done(r["id"], plan.steps)]
    print(f"{len(todo)} runs to do, {workers} workers", flush=True)
    with mp.get_context("spawn").Pool(min(workers, max(1, len(todo)))) as pool:
        for rid, st, el in pool.imap_unordered(worker, [(plan, r) for r in todo]):
            print(time.strftime("%H:%M:%S"), rid, st, f"{el:.0f}s", flush=True)


def cmd_status(plan):
    for r in plan.runs():
        p = RUNS / r["id"] / "progress.json"
        print(r["id"], json.loads(p.read_text()).get("status") if p.exists() else "missing",
              json.loads(p.read_text()).get("step") if p.exists() else "")


# ------------------------------------------------------------------ analysis

def wls(x, y, w):
    import numpy as np
    X = np.column_stack([np.ones_like(x), x]) if x.ndim == 1 else np.column_stack([np.ones(len(y)), x])
    W = np.diag(w)
    A = X.T @ W @ X
    beta = np.linalg.solve(A, X.T @ W @ y)
    res = y - X @ beta
    dof = max(1, len(y) - X.shape[1])
    s2 = float(res @ W @ res) / dof
    cov = np.linalg.inv(A) * s2
    return beta, np.sqrt(np.diag(cov)), float(np.sqrt(s2))


def posthoc_acceptance(plan):
    """POST-HOC (not preregistered): parameter-free prediction of τ_break from the sampled
    geometry of intact rings. For an intact ring the forces do not depend on B or G0, so the bond
    length distribution and neighbour counts are pooled over all six runs of one n (snapshots at
    50 … 400 τ, rings with all original bonds present). Per bond: proposal weight
    w = [r < r_react](1/|N_i| + 1/|N_j|) and acceptance A = exp(−max(0, |B| − k_s(r − r0)²/2 + U_nb(r)) − G0).
    Predicted τ = 1 / (n · (p_att/2)/Δt · ⟨w·A⟩)."""
    import numpy as np
    from ark_oracle.config import Physics
    from ark_oracle.energy import u_nb
    P = Physics()
    out = {}
    for n in (12, 24):
        rs, ws = [], []
        for r in [q for q in plan.runs() if q["n"] == n]:
            d = RUNS / r["id"]
            N = N_RING * n
            L = math.sqrt(N / 0.1)
            i = np.arange(N)
            j = (i // n) * n + (i % n + 1) % n
            for s in range(50_000, plan.steps + 1, 50_000):
                pos = np.fromfile(d / "snapshots" / f"pos_{s}.f32", dtype=np.float32).reshape(N, 2).astype(float)
                bonds = np.fromfile(d / "snapshots" / f"bonds_{s}.i32", dtype=np.int32).reshape(N, -1)
                intact = (bonds[i] == j[:, None]).any(1).reshape(N_RING, n).all(1)
                if not intact.any():
                    continue
                dd = pos[:, None] - pos[None]
                dd -= L * np.rint(dd / L)
                r2 = (dd ** 2).sum(-1)
                cnt = (r2 < P.r_react ** 2).sum(1) - 1
                sel = np.repeat(intact, n)
                bi, bj = i[sel], j[sel]
                rr = np.sqrt(r2[bi, bj])
                rs.append(rr)
                ws.append((rr < P.r_react) * (1 / np.maximum(cnt[bi], 1) + 1 / np.maximum(cnt[bj], 1)))
        rr = np.concatenate(rs)
        w = np.concatenate(ws)
        unb = np.array([u_nb(x, 0.0, P.A, P.r_c, P.sigma)[0] for x in rr])
        res = {"bonds_sampled": int(len(rr)), "bond_length_mean": float(rr.mean()), "bond_length_sd": float(rr.std()),
               "mean_w": float(w.mean())}
        for B in (4, 6, 8):
            A = np.exp(-np.maximum(0.0, B - 0.5 * P.k_s * (rr - P.r0) ** 2 + unb))
            res[f"B{B}"] = {"stretch_enhancement_vs_e^-|B|": float((w * A).mean() / w.mean() * math.exp(B))}
            for G in (4, 6):
                res[f"B{B}"][f"tau_pred_G{G}"] = float(1.0 / (n * 0.05 / DT * (w * A).mean() * math.exp(-G)))
        out[str(n)] = res
    return out


def cmd_analyze(plan):
    import csv
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ark_oracle.config import SPEC_VERSION
    runs = plan.runs()
    miss = [r["id"] for r in runs if not run_done(r["id"], plan.steps)]
    if miss:
        raise SystemExit(f"not finished: {miss}")
    out = EXP_DIR if not plan.quick else RUNS / "exp-008-quick-analysis"
    (out / "media").mkdir(parents=True, exist_ok=True)
    conds = {}
    for r in runs:
        fb = json.loads((RUNS / r["id"] / "first_break.json").read_text())
        rows = list(csv.DictReader(open(RUNS / r["id"] / "ledger.csv")))
        bad = sum(1 for q in rows if not (q["ledger_ok"] == "1" and q["atoms_ok"] == "1" and q["bonds_ok"] == "1"))
        steps = fb["steps"]
        T_end = steps * DT
        first = np.array(fb["first_break_step"])
        ev = first >= 0
        times = np.where(ev, first * DT, T_end)
        n_ev = int(ev.sum())
        exposure = float(times.sum())
        tau = exposure / n_ev if n_ev else None
        fx = np.array(fb["first_break_step_exact"])
        evx = fx >= 0
        tx = np.where(evx, fx * DT, T_end)
        tau_exact = float(tx.sum()) / int(evx.sum()) if evx.any() else None
        healed = int(((fx >= 0) & ((first < 0) | (first > fx + CHECK))).sum())
        tot = fb["totals"]
        N = fb["N"]
        rp = tot[4] / (N * steps)                 # T_PAIR_PROP per atom per step
        s_bar = fb["mean_inv_neighbours_sum"]
        k = rp / DT * s_bar                        # Break proposals per bond per τ
        x = abs(r["B"]) + r["G0"]
        conds[r["id"]] = {
            "n": r["n"], "B": r["B"], "G0": r["G0"], "G0s": r["G0"] + 4, "x": x,
            "rings": N_RING, "first_breaks": n_ev, "censored": N_RING - n_ev, "exposure_tau": exposure,
            "tau_break_mle": tau, "run_end_tau": T_end, "seed": r["seed"],
            "exact_first_breaks": int(evx.sum()), "tau_break_mle_exact_step": tau_exact,
            "rings_first_break_healed_before_check": healed,
            "first_break_times_tau": sorted(float(t) for t in times[ev]),
            "pair_proposals_per_atom_per_step": rp, "mean_inv_neighbours_sum": s_bar, "k_per_bond_per_tau": k,
            "predicted_tau_c0": math.exp(x) / (k * r["n"]),
            "hidden_break_intervals": fb["hidden_intervals"], "hidden_breaks": fb["hidden_breaks"],
            "clean_intervals": fb["clean_intervals"],
            "totals": {"attempts": tot[0], "form": tot[1], "break": tot[2], "swap": tot[3], "pair_prop": tot[4],
                       "swap_prop": tot[5], "invalid": tot[6], "reject": tot[7]},
            "ledger_checks": len(rows), "ledger_violations": bad,
            "included_in_fit": n_ev >= MIN_EVENTS,
        }
    # CI via the Wilson–Hilferty χ² quantile (no scipy)
    def chi2q(p, dof):
        from statistics import NormalDist
        z = NormalDist().inv_cdf(p)
        return dof * (1 - 2 / (9 * dof) + z * math.sqrt(2 / (9 * dof))) ** 3
    for c in conds.values():
        if c["first_breaks"]:
            m = c["first_breaks"]
            c["tau_ci95"] = [2 * c["exposure_tau"] / chi2q(0.975, 2 * m), 2 * c["exposure_tau"] / chi2q(0.025, 2 * m)]
        else:
            c["tau_ci95"] = [c["exposure_tau"] / 3.689, None]     # one-sided 97.5% lower bound, 0 events
    def slope_fit(sel):
        if len(sel) < 3 or len({c["x"] for c in sel}) < 2:
            return None
        xv = np.array([c["x"] for c in sel], dtype=float)
        y = np.log([c["tau_break_mle"] * c["k_per_bond_per_tau"] * c["n"] for c in sel])
        b, se, rms = wls(xv, y, np.array([c["first_breaks"] for c in sel], dtype=float))
        return {"slope": float(b[1]), "slope_se": float(se[1]), "c": float(b[0]), "n_conditions": len(sel)}
    sens = {"all_with_>=1_break": slope_fit([c for c in conds.values() if c["first_breaks"] >= 1]),
            "fully_uncensored_40_of_40": slope_fit([c for c in conds.values() if c["first_breaks"] == N_RING]),
            "n12_only": slope_fit([c for c in conds.values() if c["included_in_fit"] and c["n"] == 12]),
            "n24_only": slope_fit([c for c in conds.values() if c["included_in_fit"] and c["n"] == 24]),
            "G0_4_only": slope_fit([c for c in conds.values() if c["included_in_fit"] and c["G0"] == 4]),
            "G0_6_only": slope_fit([c for c in conds.values() if c["included_in_fit"] and c["G0"] == 6])}
    inc = [c for c in conds.values() if c["included_in_fit"]]
    fits = {}
    if len(inc) >= 3:
        xv = np.array([c["x"] for c in inc], dtype=float)
        lt = np.log([c["tau_break_mle"] for c in inc])
        lkn = np.log([c["k_per_bond_per_tau"] * c["n"] for c in inc])
        w = np.array([c["first_breaks"] for c in inc], dtype=float)
        beta, se, rms = wls(xv, lt + lkn, w)
        fits["primary"] = {"model": "log(tau·k·n) = c + slope·(|B|+G0), WLS weights = first breaks",
                           "slope": float(beta[1]), "slope_se": float(se[1]), "c": float(beta[0]), "c_se": float(se[0]),
                           "rms_resid": rms, "n_conditions": len(inc)}
        beta2, se2, rms2 = wls(np.column_stack([xv, np.log([c["n"] for c in inc])]), lt, w)
        fits["free"] = {"model": "log tau = c + a·(|B|+G0) + b·log n (k not used)", "a": float(beta2[1]), "a_se": float(se2[1]),
                        "b": float(beta2[2]), "b_se": float(se2[2]), "c": float(beta2[0]), "rms_resid": rms2}
        beta3, _, rms3 = wls(xv, lt + lkn - xv, w)
        fits["slope1"] = {"model": "log(tau·k·n) − (|B|+G0) = c", "c": float(beta3[0]), "rms_resid": rms3}
    fits["sensitivity"] = sens
    pairs = []
    for B in (-4, -6, -8):
        for G in (4, 6):
            a = conds[f"{plan.prefix}-n12-B{abs(B)}-G{G}"]
            b = conds[f"{plan.prefix}-n24-B{abs(B)}-G{G}"]
            if a["included_in_fit"] and b["included_in_fit"]:
                pairs.append({"B": B, "G0": G, "ratio_12_over_24": a["tau_break_mle"] / b["tau_break_mle"],
                              "k_ratio_24_over_12": b["k_per_bond_per_tau"] / a["k_per_bond_per_tau"]})
    pooled = float(np.exp(np.mean(np.log([p["ratio_12_over_24"] for p in pairs])))) if pairs else None
    slope_ok = bool(fits and abs(fits["primary"]["slope"] - 1.0) <= 0.2)
    n_ok = bool(pooled is not None and 2 / 1.5 <= pooled <= 2 * 1.5)
    verdict = {"slope_within_1.0+-0.2": slope_ok, "n_ratio_pooled": pooled, "n_ratio_within_[1.33,3.0]": n_ok,
               "each_pair_within": [bool(2 / 1.5 <= p["ratio_12_over_24"] <= 3.0) for p in pairs],
               "pass": slope_ok and n_ok}
    ph = posthoc_acceptance(plan)
    inside = 0
    for c in conds.values():
        tp = ph[str(c["n"])][f"B{abs(c['B'])}"][f"tau_pred_G{c['G0']}"]
        c["post_hoc_tau_pred_parameter_free"] = tp
        lo, hi = c["tau_ci95"]
        c["post_hoc_pred_inside_ci95"] = bool(lo <= tp <= (hi if hi is not None else float("inf")))
        inside += c["post_hoc_pred_inside_ci95"]
    ph["conditions_with_prediction_inside_ci95"] = inside
    # plot
    JIT = {(12, 4): -0.15, (12, 6): -0.05, (24, 4): 0.05, (24, 6): 0.15}
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for n, mk in ((12, "o"), (24, "s")):
        for G, col in ((4, "#0072B2"), (6, "#D55E00")):
            cs = [c for c in conds.values() if c["n"] == n and c["G0"] == G]
            for c in cs:
                y = c["tau_break_mle"]
                if y is None:
                    ax[0].plot(c["x"] + JIT[(n, G)], c["tau_ci95"][0], marker="^", color=col, mfc="white", ls="none")
                    continue
                lo, hi = c["tau_ci95"]
                ax[0].plot(c["x"] + JIT[(n, G)], c["post_hoc_tau_pred_parameter_free"], marker="x", color="k", ms=5, ls="none",
                           label="post-hoc parameter-free prediction" if (n, G, c["B"]) == (12, 4, -4) else None)
                ax[0].errorbar(c["x"] + JIT[(n, G)], y, yerr=[[y - lo], [hi - y]], marker=mk, color=col, ls="none", capsize=3,
                               mfc=col if c["included_in_fit"] else "white",
                               label=f"n={n}, G0={G}" if c["B"] == -4 else None)
                kn = c["k_per_bond_per_tau"] * c["n"]
                ax[1].errorbar(c["x"] + JIT[(n, G)], y * kn, yerr=[[(y - lo) * kn], [(hi - y) * kn]], marker=mk, color=col, ls="none",
                               capsize=3, mfc=col if c["included_in_fit"] else "white",
                               label=f"n={n}, G0={G}" if c["B"] == -4 else None)
    xs = np.linspace(7.5, 14.5, 50)
    if fits:
        c1 = fits["slope1"]["c"]
        ax[1].plot(xs, np.exp(xs + c1), "k-", lw=1, label=f"prediction slope 1, fitted c = {c1:.2f}")
        ax[1].plot(xs, np.exp(xs), color="0.6", lw=1, ls="-.", label="prediction slope 1, c = 0")
        ax[1].plot(xs, np.exp(fits["primary"]["c"] + fits["primary"]["slope"] * xs), "k--", lw=1,
                   label=f"WLS fit, slope {fits['primary']['slope']:.2f} ± {fits['primary']['slope_se']:.2f}")
        kn12 = np.mean([c["k_per_bond_per_tau"] * 12 for c in conds.values() if c["n"] == 12])
        kn24 = np.mean([c["k_per_bond_per_tau"] * 24 for c in conds.values() if c["n"] == 24])
        ax[0].plot(xs, np.exp(xs + c1) / kn12, color="0.4", lw=1, label="prediction n=12")
        ax[0].plot(xs, np.exp(xs + c1) / kn24, color="0.4", lw=1, ls=":", label="prediction n=24")
    ax[0].axhline(plan.steps * DT, color="k", lw=0.5, ls=":")
    for a in ax:
        a.set_yscale("log")
        a.set_xlabel("|B| + G0 (kT)")
        a.legend(frameon=False, fontsize=7)
    ax[0].set_ylabel("first-break time τ_break (τ), exponential MLE ± 95%")
    ax[0].set_title("ring first-break time (open marker = < 10 breaks); x = post-hoc prediction")
    ax[1].set_ylabel("τ_break · k · n")
    ax[1].set_title("collapsed: τ_break · k · n against |B| + G0")
    fig.tight_layout()
    fig.savefig(out / "media" / "tau_break_vs_barrier.png", dpi=120)
    plt.close(fig)
    cfg0 = json.loads((RUNS / runs[0]["id"] / "config.json").read_text())
    result = {"experiment": "exp-008", "title": "Does covalent ring lifetime follow tau_ring ~ e^{|B|+G0}/(k n)?",
              "track": "A (designed, labelled)", "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
              "spec_version": SPEC_VERSION, "git_commit": cfg0.get("git_commit"),
              "setup": {"rings_per_condition": N_RING, "density": 0.1, "steps": plan.steps, "dt": DT, "check_every_steps": CHECK,
                        "run_seed": "1..12, one per condition (D1)", "min_events_for_fit": MIN_EVENTS},
              "checks": {"invariants": {"pass": all(c["ledger_violations"] == 0 for c in conds.values()),
                                        "detail": f"{sum(c['ledger_checks'] for c in conds.values())} ledger checks"}},
              "conditions": conds, "fits": fits,
              "post_hoc_parameter_free_prediction": {"note": posthoc_acceptance.__doc__.strip(), **ph}, "n_pairs": pairs, "verdict": verdict,
              "media": ["tau_break_vs_barrier.png"]}
    (out / "result.json").write_text(json.dumps(result, indent=1))
    short = {k: {kk: c[kk] for kk in ("first_breaks", "tau_break_mle", "tau_ci95", "k_per_bond_per_tau", "predicted_tau_c0",
                                       "hidden_break_intervals", "clean_intervals", "tau_break_mle_exact_step",
                                       "rings_first_break_healed_before_check")} for k, c in conds.items()}
    print(json.dumps({"checks": result["checks"], "fits": fits, "pairs": pairs, "verdict": verdict, "conds": short}, indent=1))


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
        cmd_analyze(plan)


if __name__ == "__main__":
    main()
