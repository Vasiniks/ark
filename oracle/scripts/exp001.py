"""exp-001 "Dead universe" — runs and checks exactly as preregistered in
lab/experiments/exp-001-dead-universe/README.md, Amendments A2 and A2.1 (spec v0.2.2,
Leimkuhler–Matthews motion, ADR-0012). Attempt A1 (Euler, v0.2.1) is kept in
result-A1.json and media/A1/; its run directories (prefix exp-001-) are not reused.

    python scripts/exp001.py                 # full A2 experiment (parallel over runs)
    python scripts/exp001.py --quick         # short smoke version -> runs/exp-001-A2-quick/
    python scripts/exp001.py --analyze-only  # recompute checks from finished runs
    python scripts/exp001.py --workers 12
    python scripts/exp001.py --sets A --equil 60000 --window 60000   # trial (not preregistered)
    python scripts/exp001.py ... --integrator euler                  # comparison only (not A2)

Run sets (A2 = A1 run sets, except set B equilibration):
  A: one type, valence 1, Track A table ε = 0, B = −1.04, N = 2000, density 0.1,
     seeds 1..3, Δt ∈ {0.002, 0.001, 0.0005}; 2×10⁵ steps equilibration + 2×10⁵
     measurement (same step counts at every Δt, as written).
  B: chemistry seeds 1, 2, 3 (§3.5 prior) × run seeds 1, 2; N = 4000, density 0.4,
     Δt = 0.001; 5×10⁵ equilibration + 2×10⁵ measurement steps (A2).
  D: determinism pair: set-B configuration (chem 1, seed 1), 10⁴ steps, run twice
     in separate processes.
All T = T0 = 1 (no vents). Integrator "lm" (recorded in each run's config.json).

Every run writes the standard run directory runs/<run_id>/ (progress.json etc.)
plus exp001_data.npz (per-block event-count snapshots, type-pair bond-count series
and, for set A, the P(bonded | r) histograms). Runs are deterministic and
independent; finished runs are skipped (resumable), and unfinished runs resume
from their last block checkpoint. Each worker process uses one numba thread.

Checks (A2):
 1 atom conservation exact at every check (all runs)
 2 ledger closure within 10⁻⁹·max(1,|U|) at every check (all runs)
 3 set A: logit deviation δ(r, Δt) = logit P̂(bonded|r) − logit P_Boltzmann (bin-averaged)
   for pairs within r_react where neither atom is bonded to a third atom; per bin,
   weighted linear fit of δ against Δt, extrapolated to Δt → 0. Pass if the
   extrapolated χ²/dof < 2 AND the logit error at Δt = 0.001 ≤ 0.02 (A2). The logit
   error at the other Δt values is reported.
   SPEC-AMBIGUITY (as in A1): "logit error" = inverse-variance-weighted RMS of δ over
   bins. Standard errors by block bootstrap (20 blocks per run, pooled over seeds).
   Bins used: ≥ 50 bonded and ≥ 50 unbonded samples at every Δt.
 4 distance-binned flux balance: per channel D = forward − reverse events in the window
   (Form vs Break per (type pair, r-bin); Swap (broken pair, formed pair, r-bins) vs its
   reverse), channels with ≥ 20 events; Var(D) = 20-block variance of the window sum
   (= 20·var_pop of block values); statistic = Σ D²/Var over channels. Under H0 each
   term is (20/19)·F(1,19); the null of the sum is a Monte Carlo of 10⁵ sums of that
   many independent such variables. Pass if p > 0.001 for set A at Δt = 0.001 (sum over
   its 3 seeds) AND for set B (sum over its 6 runs). χ² per channel vs Δt for set A is
   reported (with its own Monte Carlo p per Δt).
   SPEC-AMBIGUITY: "must decrease toward the null" is reported (flag
   setA_chi2_trend_ok: χ²/channel at the smallest Δt ≤ at the largest Δt, or every Δt
   consistent with the null at p > 0.001), not part of the pass criterion.
 5 no collapse: max atoms within 1σ of any atom ≤ 8 at every observation (all runs).
 6 determinism: the two D runs are bit-identical in all state arrays after 10⁴ steps.
 7 stationarity in the window (A2 tests, A2.1 statistics), per run of sets A and B: OLS
   slope of 20 block means, SE by block bootstrap, two-sided p of t = slope/SE from a t
   distribution with 19 dof (A2.1). Pass/fail tests: n_bonds, every type-pair bond count
   (pairs with bonds at any sampled time in the window), and upward U (p = two-sided p if
   the slope is positive, else 1). Holm–Bonferroni at family-wise α = 0.01 per run set
   (A, B); a rejected test fails its run. Raw and Holm-adjusted p are reported. A
   downward U trend (relaxation), and largest-molecule and distinct-hash trends, are
   reported with the A2 3-SE rule, not failed. Diagnostic only: the same Holm procedure
   with the classical OLS slope SE and t(18). Type-pair channels with bonds and
   < 100 Break events in the window are counted and reported (A1 rule), not exempted.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import multiprocessing as mp
import os
import pathlib
import sys
import time
import traceback

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[2]
TITLE = "Dead universe — attempt A2 (Leimkuhler–Matthews, v0.2.2)"
CHECK3_DT = 0.001           # A2: logit error limit applies at this Δt
CHECK3_LIMIT = 0.02
CHECK4_DT = 0.001           # A2: set A flux balance is tested at this Δt
NULL_DRAWS = 100_000        # A2: Monte Carlo draws for the check-4 null
TREND_DOF = 19              # A2.1: t distribution dof for the check-7 block t-statistic
HOLM_ALPHA = 0.01           # A2.1: family-wise α per run set (Holm–Bonferroni)
EXP_DIR = REPO / "lab" / "experiments" / "exp-001-dead-universe"
RUNS = REPO / "runs"
NBLOCKS = 20
# SPEC-AMBIGUITY: A1 gives ε and B only; the single-type catalysis table is set to 0.
SET_A_CHEM = {"designed": {"valence": [1], "eps": [[0.0]], "B": [[-1.04]],
                           "label": "exp-001 set A: one type, valence 1, eps=0, B=-1.04"}}


# ---------------------------------------------------------------------- plan
PREFIX = "exp-001-A2"     # attempt A2 run directories (A1 used "exp-001-")


def plan(quick: bool, equil=None, window=None, sets="ABD", integrator="lm"):
    eqA, eqB, win = (2000, 2000, 2000) if quick else (200_000, 500_000, 200_000)
    det_steps = 2000 if quick else 10_000
    pre = f"{PREFIX}-quick" if quick else PREFIX
    if equil or window:                       # trial, NOT the preregistered run
        eqA = eqB = equil or eqA
        win = window or win
        pre = f"{PREFIX}-trial-e{eqA}-w{win}"
    if integrator != "lm":                    # comparison only, NOT the preregistered run
        pre = f"{pre}-{integrator}"
    runs = []
    for chem in (1, 2, 3):
        for seed in (1, 2):
            runs.append({"id": f"{pre}-B-c{chem}-s{seed}", "set": "B", "chem": {"seed": chem}, "seed": seed,
                         "N": 4000, "density": 0.4, "dt": 0.001, "equil": eqB, "window": win})
    for dt in (0.002, 0.001, 0.0005):
        for seed in (1, 2, 3):
            runs.append({"id": f"{pre}-A-dt{dt:g}-s{seed}", "set": "A", "chem": SET_A_CHEM, "seed": seed,
                         "N": 2000, "density": 0.1, "dt": dt, "equil": eqA, "window": win})
    for k in (1, 2):
        runs.append({"id": f"{pre}-D-c1-s1-copy{k}", "set": "D", "chem": {"seed": 1}, "seed": 1, "N": 4000,
                     "density": 0.4, "dt": 0.001, "equil": det_steps, "window": 0})
    for r in runs:
        r["experiment"] = "exp-001" if pre == PREFIX else pre
        r["integrator"] = integrator
    return pre, [r for r in runs if r["set"] in sets]


# ---------------------------------------------------------------------- worker
class Collector:
    """Read-only observer: block snapshots of cumulative event counters, the
    type-pair bond-count series in the window (check 7, A2) and, for set A,
    P(bonded | r) histograms per block. Saves its own state at every block
    boundary so runs can resume from the matching sim checkpoint."""

    def __init__(self, spec, path):
        self.spec = spec
        self.path = path
        self.block = max(1, spec["window"] // NBLOCKS) if spec["window"] else spec["equil"]
        self.pair_every = math.gcd(500, self.block)    # bond-pair series sampling (divides the block)
        self.every = math.gcd(100, self.block) if spec["set"] == "A" else self.pair_every
        if spec["set"] == "A":
            assert self.block % 100 == 0
        self.snaps = {"form": [], "break": [], "swap": []}
        self.snap_steps = []
        self.pair_steps = []
        self.pair_counts = []
        self.hist = np.zeros((NBLOCKS, 3, 15))   # [block, (n_bonded, n_unbonded, p_sum), bin]
        self.step = -1

    def load(self, step):
        if not os.path.exists(self.path):
            return False
        d = np.load(self.path)
        if int(d["step"]) != step:
            return False
        self.snap_steps = d["snap_steps"].tolist()
        for k in self.snaps:
            self.snaps[k] = list(d[f"snap_{k}"]) if len(self.snap_steps) else []
        self.hist = d["hist"]
        self.pair_steps = d["pair_steps"].tolist() if "pair_steps" in d else []
        self.pair_counts = list(d["pair_counts"]) if len(self.pair_steps) else []
        self.step = step
        return True

    def save(self, step):
        arrs = {"step": np.array(step), "snap_steps": np.array(self.snap_steps, dtype=np.int64), "hist": self.hist}
        for k, v in self.snaps.items():
            if v:
                arrs[f"snap_{k}"] = np.stack(v)
        arrs["pair_steps"] = np.array(self.pair_steps, dtype=np.int64)
        if self.pair_counts:
            arrs["pair_counts"] = np.stack(self.pair_counts)
        tmp = self.path + ".tmp.npz"
        np.savez_compressed(tmp, **arrs)
        os.replace(tmp, self.path)

    def __call__(self, sim):
        s = sim.step
        eq, win = self.spec["equil"], self.spec["window"]
        if self.spec["set"] == "A" and eq < s <= eq + win:
            from ark_oracle.observe import pair_bond_histogram
            nb, nu, ps = pair_bond_histogram(sim.pos, sim.types, sim.bonds, sim.eps, sim.Btab, sim.P, sim.L)
            k = min(NBLOCKS - 1, (s - eq - 1) // self.block)
            self.hist[k, 0] += nb
            self.hist[k, 1] += nu
            self.hist[k, 2] += ps
        if win and eq <= s <= eq + win and s % self.pair_every == 0 and s not in self.pair_steps:
            from ark_oracle.observe import bonds_by_pair
            self.pair_steps.append(s)
            self.pair_counts.append(bonds_by_pair(sim.types, sim.bonds, sim.chem.K))
        if win and s >= eq and (s - eq) % self.block == 0 and s not in self.snap_steps:
            self.snap_steps.append(s)
            self.snaps["form"].append(sim.form_cnt.copy())
            self.snaps["break"].append(sim.break_cnt.copy())
            self.snaps["swap"].append(sim.swap_cnt.copy())
        if s % self.block == 0:       # same steps as the sim checkpoints -> consistent resume
            self.save(s)
        self.step = s


def run_one(spec, out_root=str(RUNS)):
    """Run one preregistered run (in a worker process). Returns a short status dict."""
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import numba
    numba.set_num_threads(1)
    from ark_oracle.config import RunConfig
    from ark_oracle.run import Runner
    rdir = pathlib.Path(out_root) / spec["id"]
    done = rdir / "exp001_data.npz"
    if done.exists():
        return {"id": spec["id"], "status": "skipped (done)"}
    total = spec["equil"] + spec["window"]
    cfg = RunConfig(run_id=spec["id"], experiment=spec.get("experiment", "exp-001"), N=spec["N"], density=spec["density"], steps=total,
                    run_seed=spec["seed"], chemistry=spec["chem"], dt=spec["dt"],
                    integrator=spec.get("integrator", "lm"),
                    n_obs=500 if total >= 20000 else 100, n_check=500 if total >= 20000 else 100,
                    checkpoint_every=0 if spec["set"] == "D" else max(1, spec["window"] // NBLOCKS),
                    notes=f"exp-001 A2 set {spec['set']} ({spec.get('integrator', 'lm')})")
    t0 = time.time()
    rdir.mkdir(parents=True, exist_ok=True)
    col = Collector(spec, str(rdir / "exp001_partial.npz"))
    runner = Runner(cfg, out_root, observers=[col], quiet=True)
    ck = rdir / "checkpoint.npz"
    if ck.exists():
        step = int(np.load(ck)["step"])
        if not col.load(step):          # observer state does not match: restart cleanly
            ck.unlink()
            for f in ("metrics.csv", "ledger.csv"):
                (rdir / f).unlink(missing_ok=True)
    try:
        runner.run()
    except Exception as e:
        return {"id": spec["id"], "status": f"failed: {type(e).__name__}: {e}", "trace": traceback.format_exc()}
    col.save(runner.sim.step)
    os.replace(col.path, done)
    ck.unlink(missing_ok=True)
    return {"id": spec["id"], "status": "done", "seconds": round(time.time() - t0, 1)}


# ---------------------------------------------------------------------- stats
def gammaincc(a, x):
    """Regularized upper incomplete gamma Q(a, x) (Numerical Recipes)."""
    if x <= 0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(100000):
            ap += 1
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-15:
                break
        return max(0.0, 1.0 - s * math.exp(-x + a * math.log(x) - gln))
    b = x + 1 - a
    c = 1e300
    d = 1 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        de = d * c
        h *= de
        if abs(de - 1) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def chi2_sf(chi2, dof):
    return gammaincc(dof / 2.0, chi2 / 2.0) if dof > 0 else float("nan")


def mc_null_p(stat, n, nbk=NBLOCKS, draws=NULL_DRAWS, seed=0):
    """A2 check-4 null: P(Σ_{k<n} (nbk/(nbk−1))·F(1, nbk−1) ≥ stat), Monte Carlo with
    `draws` independent sums (chunked to bound memory)."""
    if n <= 0:
        return float("nan")
    if not np.isfinite(stat):
        return 0.0
    g = np.random.default_rng(seed)
    c = nbk / (nbk - 1)
    chunk = max(1, int(2e7 // n))
    hit, done = 0, 0
    while done < draws:
        m = min(chunk, draws - done)
        ref = c * g.f(1, nbk - 1, size=(m, n)).sum(1)
        hit += int((ref >= stat).sum())
        done += m
    return hit / draws


def logit(p):
    return np.log(p) - np.log1p(-p)


def betainc_reg(a, b, x):
    """Regularized incomplete beta I_x(a, b) (Numerical Recipes continued fraction)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)

    def cf(a, b, x):
        qab, qap, qam = a + b, a + 1.0, a - 1.0
        c, d = 1.0, 1.0 - qab * x / qap
        d = 1e-300 if abs(d) < 1e-300 else d
        d = 1.0 / d
        h = d
        for m in range(1, 10000):
            m2 = 2 * m
            aa = m * (b - m) * x / ((qam + m2) * (a + m2))
            d = 1.0 + aa * d
            d = 1e-300 if abs(d) < 1e-300 else d
            c = 1.0 + aa / c
            c = 1e-300 if abs(c) < 1e-300 else c
            d = 1.0 / d
            h *= d * c
            aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
            d = 1.0 + aa * d
            d = 1e-300 if abs(d) < 1e-300 else d
            c = 1.0 + aa / c
            c = 1e-300 if abs(c) < 1e-300 else c
            d = 1.0 / d
            de = d * c
            h *= de
            if abs(de - 1.0) < 1e-15:
                break
        return h

    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbt) * cf(a, b, x) / a
    return 1.0 - math.exp(lbt) * cf(b, a, 1.0 - x) / b


def t_two_sided_p(t, dof=TREND_DOF):
    """Two-sided p-value of a t statistic: P(|T_dof| ≥ |t|) = I_{dof/(dof+t²)}(dof/2, 1/2)."""
    if not np.isfinite(t):
        return 0.0
    return float(betainc_reg(dof / 2.0, 0.5, dof / (dof + t * t)))


def holm(pvals, alpha=HOLM_ALPHA):
    """Holm–Bonferroni step-down. Returns (adjusted p-values, reject flags) in input order."""
    p = np.asarray(pvals, float)
    m = len(p)
    if m == 0:
        return np.zeros(0), np.zeros(0, bool)
    order = np.argsort(p, kind="stable")
    adj_sorted = np.minimum(1.0, np.maximum.accumulate((m - np.arange(m)) * p[order]))
    adj = np.empty(m)
    adj[order] = adj_sorted
    return adj, adj <= alpha


def trend_test(t, y, nblocks=NBLOCKS, nboot=2000, seed=0):
    """OLS slope of block means vs block centre; SE by bootstrap over blocks.
    `trend` is the A2 3-SE rule (used for reported-only trends); `p` is the A2.1
    two-sided p-value of t = slope/SE against a t distribution with TREND_DOF dof."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    idx = np.array_split(np.arange(len(t)), nblocks)
    idx = [i for i in idx if len(i)]
    tm = np.array([t[i].mean() for i in idx])
    ym = np.array([y[i].mean() for i in idx])

    def slope(tt, yy):              # rows = bootstrap samples
        tc = tt - tt.mean(-1, keepdims=True)
        den = (tc * tc).sum(-1)
        num = (tc * (yy - yy.mean(-1, keepdims=True))).sum(-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(den == 0, 0.0, num / np.where(den == 0, 1.0, den))

    s = float(slope(tm, ym))
    rng = np.random.default_rng(seed)
    k = rng.integers(0, len(tm), (nboot, len(tm)))     # same draws as nboot sequential calls
    se = float(np.std(slope(tm[k], ym[k])))
    trend = (abs(s) > 3 * se) if se > 0 else (s != 0)
    tstat = s / se if se > 0 else (0.0 if s == 0 else math.copysign(math.inf, s))
    # Reported only (diagnostic, not A2.1): classical OLS slope SE on the block means,
    # t distribution with n − 2 dof (exact for independent normal block means).
    n = len(tm)
    tc = tm - tm.mean()
    den = float((tc * tc).sum())
    res = ym - ym.mean() - s * tc
    se_ols = math.sqrt(float((res * res).sum()) / (n - 2) / den) if (n > 2 and den > 0) else 0.0
    t_ols = s / se_ols if se_ols > 0 else (0.0 if s == 0 else math.copysign(math.inf, s))
    return {"slope": s, "se": se, "t": float(tstat), "p": t_two_sided_p(tstat), "trend": bool(trend),
            "trend_over_window": float(s * (t[-1] - t[0])),
            "p_ols_t18": t_two_sided_p(t_ols, n - 2) if n > 2 else float("nan")}


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------------- analysis
def analyze(runs, out_dir: pathlib.Path, runs_root=RUNS, quick=False):
    os.environ.setdefault("MPLCONFIGDIR", str(REPO / "oracle" / ".numba_cache" / "mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    media = out_dir / "media"
    media.mkdir(parents=True, exist_ok=True)
    checks, metrics, media_files = [], {}, []
    status_of = {}
    data, mrows, lrows, cfgs = {}, {}, {}, {}
    missing = []
    for r in runs:
        d = runs_root / r["id"]
        if not (d / "exp001_data.npz").exists():
            missing.append(r["id"])
            continue
        data[r["id"]] = np.load(d / "exp001_data.npz")
        mrows[r["id"]] = read_csv(d / "metrics.csv")
        lrows[r["id"]] = read_csv(d / "ledger.csv")
        cfgs[r["id"]] = json.loads((d / "config.json").read_text())
    if missing:
        return {"id": "exp-001", "title": TITLE, "status": "inconclusive",
                "summary": f"{len(missing)} of {len(runs)} runs did not finish: {', '.join(missing)}",
                "metrics": {}, "checks": [], "media": []}

    # 1, 2 ------------------------------------------------------------------
    n_checks = sum(len(v) for v in lrows.values())
    atoms_bad = [(k, r["step"]) for k, v in lrows.items() for r in v if r["atoms_ok"] != "1"]
    led_bad = [(k, r["step"]) for k, v in lrows.items() for r in v if r["ledger_ok"] != "1"]
    max_rel = max(float(r["ledger_error"]) / max(1.0, abs(float(r["U"]))) for v in lrows.values() for r in v)
    checks.append({"name": "1 atom conservation", "pass": not atoms_bad,
                   "detail": f"{n_checks} checks over {len(lrows)} runs; violations: {len(atoms_bad)}"})
    checks.append({"name": "2 ledger closure", "pass": not led_bad,
                   "detail": f"max |U - U_booked|/max(1,|U|) = {max_rel:.2e} (tol 1e-9); violations: {len(led_bad)}"})
    metrics["ledger_max_rel_error"] = max_rel
    metrics["ledger_checks"] = n_checks

    # R per step (reported, never hidden)
    rps = {}
    for k, v in mrows.items():
        if len(v) > 1:
            rps[k] = (float(v[-1]["R_integrator"]) - float(v[0]["R_integrator"])) / max(1, int(v[-1]["step"]))
    metrics["integrator_R_per_step"] = rps

    # 3 ---------------------------------------------------------------------
    A = [r for r in runs if r["set"] == "A"]
    dts = sorted({r["dt"] for r in A})
    if not A:
        checks.append({"name": "3 P(bonded|r) vs Boltzmann, extrapolated to dt -> 0", "pass": False,
                       "status": "inconclusive", "detail": "set A not run in this trial"})
    width = 0.1
    centers = (np.arange(15) + 0.5) * width
    per_dt = {}
    rng = np.random.default_rng(1)
    for dt in dts:
        H = np.concatenate([data[r["id"]]["hist"] for r in A if r["dt"] == dt])   # [blocks, 3, 15]
        tot = H.sum(0)
        nb, nu, ps = tot
        n = nb + nu
        with np.errstate(divide="ignore", invalid="ignore"):
            phat = nb / n
            pth = ps / n
            delta = logit(phat) - logit(pth)
        boots = []
        for _ in range(2000):
            k = rng.integers(0, H.shape[0], H.shape[0])
            t = H[k].sum(0)
            with np.errstate(divide="ignore", invalid="ignore"):
                boots.append(logit(t[0] / (t[0] + t[1])) - logit(t[2] / (t[0] + t[1])))
        se = np.nanstd(np.array(boots), axis=0)
        per_dt[dt] = {"nb": nb, "nu": nu, "phat": phat, "pth": pth, "delta": delta, "se": se}
    use = np.ones(15, bool) if A else np.zeros(15, bool)
    for dt in dts:
        use &= (per_dt[dt]["nb"] >= 50) & (per_dt[dt]["nu"] >= 50) & (per_dt[dt]["se"] > 0) \
            & np.isfinite(per_dt[dt]["delta"]) & np.isfinite(per_dt[dt]["se"])
    bins = np.nonzero(use)[0]
    d0, s0 = [], []
    X = np.array(dts)
    for b in bins:
        y = np.array([per_dt[dt]["delta"][b] for dt in dts])
        w = 1 / np.array([per_dt[dt]["se"][b] for dt in dts]) ** 2
        Xm = np.vstack([np.ones_like(X), X]).T
        cov = np.linalg.inv(Xm.T @ (w[:, None] * Xm))
        beta = cov @ (Xm.T @ (w * y))
        d0.append(beta[0])
        s0.append(math.sqrt(cov[0, 0]))
    d0, s0 = np.array(d0), np.array(s0)
    chi2_ex = float(((d0 / s0) ** 2).sum()) if len(bins) else float("nan")
    chi2dof = chi2_ex / len(bins) if len(bins) else float("nan")
    logit_err = {}
    for dt in dts:
        dl = per_dt[dt]["delta"][bins]
        w = 1 / per_dt[dt]["se"][bins] ** 2
        e = float(np.sqrt((w * dl ** 2).sum() / w.sum())) if len(bins) else float("nan")
        chi = float(((dl / per_dt[dt]["se"][bins]) ** 2).sum() / max(1, len(bins)))
        logit_err[str(dt)] = {"logit_err_wrms": e, "chi2_per_dof_at_dt": chi,
                              "max_abs_delta": float(np.max(np.abs(dl))) if len(bins) else float("nan")}
    e_ref = logit_err.get(str(CHECK3_DT), {}).get("logit_err_wrms", float("nan"))
    ok_err = bool(e_ref <= CHECK3_LIMIT)
    pass3 = bool(len(bins) >= 3 and chi2dof < 2 and ok_err)
    if A:
        checks.append({"name": "3 P(bonded|r) vs Boltzmann, extrapolated to dt -> 0", "pass": pass3,
                   "detail": f"bins used {len(bins)} (r centres {np.round(centers[bins], 2).tolist()}); "
                             f"extrapolated chi2/dof = {chi2dof:.2f} (< 2); logit error at dt={CHECK3_DT:g}: "
                             f"{e_ref:.4f} (limit {CHECK3_LIMIT}); all dt (reported): "
                             + "; ".join(f"dt={k}: {v['logit_err_wrms']:.4f}" for k, v in logit_err.items())
                             + " (A1 Euler: 0.028 / 0.055 / 0.096 at dt 0.0005 / 0.001 / 0.002)"})
    metrics["check3"] = {"chi2_per_dof_extrapolated": chi2dof, "bins": centers[bins].tolist(),
                         "delta0": d0.tolist(), "delta0_se": s0.tolist(), "per_dt": logit_err,
                         "limit_at_dt": {"dt": CHECK3_DT, "limit": CHECK3_LIMIT, "logit_err": e_ref}}
    bonded_frac = {}
    for dt in dts:
        f = []
        for r in A:
            if r["dt"] == dt:
                rows = [x for x in mrows[r["id"]] if int(x["step"]) > r["equil"]]
                f.append(np.mean([2 * int(x["n_bonds"]) / r["N"] for x in rows]))
        bonded_frac[str(dt)] = float(np.mean(f))
    metrics["setA_bonded_fraction"] = bonded_frac

    if A:
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        for dt in dts:
            pd = per_dt[dt]
            m = (pd["nb"] + pd["nu"]) > 0
            ax[0].plot(centers[m], pd["phat"][m], "o", ms=4, label=f"measured, dt={dt:g}")
            ax[1].errorbar(centers[bins], pd["delta"][bins], yerr=pd["se"][bins], fmt="o-", ms=3, label=f"dt={dt:g}")
        m = (per_dt[dts[0]]["nb"] + per_dt[dts[0]]["nu"]) > 0
        ax[0].plot(centers[m], per_dt[dts[0]]["pth"][m], "k-", lw=1, label="Boltzmann")
        ax[0].set_xlabel("r (σ)"); ax[0].set_ylabel("P(bonded | r)"); ax[0].legend(fontsize=7)
        if len(bins):
            ax[1].errorbar(centers[bins], d0, yerr=s0, fmt="ks", ms=4, label="extrapolated dt→0")
        ax[1].axhline(0, color="grey", lw=0.8)
        ax[1].set_xlabel("r (σ)"); ax[1].set_ylabel("logit deviation δ"); ax[1].legend(fontsize=7)
        fig.suptitle("exp-001 set A: bond state given distance")
        fig.tight_layout()
        fig.savefig(media / "exp001_pbond.png", dpi=110)
        plt.close(fig)
        media_files.append("media/exp001_pbond.png")

    # 4 ---------------------------------------------------------------------
    terms, zs, per_run4, nbk_seen = {}, [], {}, set()
    for r in runs:
        if r["set"] == "D":
            continue
        d = data[r["id"]]
        if "snap_form" not in d:
            continue
        F, Bk, S = d["snap_form"], d["snap_break"], d["snap_swap"]
        dF, dB, dS = np.diff(F, axis=0), np.diff(Bk, axis=0), np.diff(S, axis=0)   # per block
        nbk = dF.shape[0]
        nbk_seen.add(nbk)
        chans = []    # (block values of forward − reverse, total events)
        K = F.shape[1]
        for a in range(K):
            for b in range(a, K):
                for rb in range(F.shape[3]):
                    tot = F[-1, a, b, rb] - F[0, a, b, rb] + Bk[-1, a, b, rb] - Bk[0, a, b, rb]
                    if tot >= 20:
                        chans.append((dF[:, a, b, rb] - dB[:, a, b, rb], tot))
        Stot = S[-1] - S[0]
        nz = np.argwhere(Stot > 0)
        seen = set()
        for (ta, tb, tc, i, j) in nz:
            key = (ta, tb, tc, i, j)
            rev = (tc, tb, ta, j, i)
            if key == rev or rev in seen or key in seen:
                continue
            seen.add(key)
            tot = Stot[key] + Stot[rev]
            if tot >= 20:
                chans.append((dS[(slice(None),) + key] - dS[(slice(None),) + rev], tot))
        t = []
        for vals, tot in chans:
            D = vals.sum()
            var = nbk * np.mean((vals - vals.mean()) ** 2)
            if var > 0:
                t.append(D * D / var)
                zs.append(D / math.sqrt(var))
            elif D != 0:
                t.append(float("inf"))
        terms[r["id"]] = t
        c2 = float(np.sum(t)) if t else 0.0
        per_run4[r["id"]] = {"channels": len(t), "chi2": c2,
                             "chi2_per_channel": c2 / len(t) if t else None,
                             "p_mc": mc_null_p(c2, len(t), nbk, seed=11) if t else None}
    nbk = nbk_seen.pop() if len(nbk_seen) == 1 else NBLOCKS
    # E[F(1, m)] = m/(m−2) for m > 2, so E[(nb/(nb−1))·F(1, nb−1)] = nb/(nb−3) (≈ 1.18 for nb = 20).
    null_mean = nbk / (nbk - 3)

    def group(ids, seed):
        t = [x for i in ids for x in terms.get(i, [])]
        c2 = float(np.sum(t)) if t else float("nan")
        return {"runs": list(ids), "channels": len(t), "chi2": c2,
                "chi2_per_channel": c2 / len(t) if t else None,
                "p_mc": mc_null_p(c2, len(t), nbk, seed=seed) if t else float("nan")}

    setA4 = {}
    for k, dt in enumerate(dts):
        setA4[str(dt)] = group([r["id"] for r in A if r["dt"] == dt], seed=100 + k)
    Bids = [r["id"] for r in runs if r["set"] == "B"]
    setB4 = group(Bids, seed=200) if Bids else None
    gA = setA4.get(str(CHECK4_DT))
    passA4 = bool(gA and gA["channels"] > 0 and gA["p_mc"] > 0.001)
    passB4 = bool(setB4 and setB4["channels"] > 0 and setB4["p_mc"] > 0.001)
    # reported: χ²/channel vs Δt for set A must decrease toward the null
    cpc = [setA4[str(dt)]["chi2_per_channel"] for dt in dts if setA4[str(dt)]["channels"]]
    trend_ok = bool(len(cpc) >= 2 and (cpc[0] <= cpc[-1] or all(setA4[str(dt)]["p_mc"] > 0.001 for dt in dts)))
    parts = []
    if gA:
        parts.append(f"set A dt={CHECK4_DT:g}: chi2 = {gA['chi2']:.1f} over {gA['channels']} channels "
                     f"({gA['chi2_per_channel']:.2f}/channel), p = {gA['p_mc']:.3g}")
    if setB4:
        parts.append(f"set B: chi2 = {setB4['chi2']:.1f} over {setB4['channels']} channels "
                     f"({setB4['chi2_per_channel']:.2f}/channel), p = {setB4['p_mc']:.3g}")
    parts.append(f"null: sum of independent ({nbk}/{nbk - 1})·F(1,{nbk - 1}), mean {null_mean:.3f}/channel, "
                 f"{NULL_DRAWS} Monte Carlo draws; pass if p > 0.001")
    if A:
        parts.append("set A chi2/channel vs dt (reported): "
                     + ", ".join(f"dt={dt:g}: {setA4[str(dt)]['chi2_per_channel']:.2f} (p {setA4[str(dt)]['p_mc']:.3g})"
                                 for dt in dts if setA4[str(dt)]["channels"])
                     + f"; decreasing toward the null: {trend_ok} (A1 Euler: 6.2 / 2.7 / 1.4 at dt 0.002 / 0.001 / 0.0005)")
    if not A or not Bids:
        st4 = "inconclusive" if ((not A or passA4) and (not Bids or passB4)) else "fail"
    else:
        st4 = "pass" if (passA4 and passB4) else "fail"
    checks.append({"name": "4 distance-binned flux balance", "pass": st4 == "pass", "status": st4,
                   "detail": "; ".join(parts) + ("" if (A and Bids) else " (only some sets run in this trial)")})
    metrics["check4"] = {"null_blocks": nbk, "null_mean_per_channel": null_mean, "null_draws": NULL_DRAWS,
                         "setA_at_dt": {"dt": CHECK4_DT, **(gA or {})}, "setA_per_dt": setA4, "setB": setB4,
                         "setA_chi2_trend_ok": trend_ok, "per_run": per_run4}
    if zs:
        fig, ax = plt.subplots(figsize=(5, 3.5))
        ax.hist(zs, bins=40, density=True, color="#888", label="channels")
        x = np.linspace(-5, 5, 200)
        ax.plot(x, np.exp(-x * x / 2) / np.sqrt(2 * np.pi), "k-", lw=1, label="N(0,1)")
        ax.set_xlabel("(forward − reverse) / block-bootstrap σ"); ax.legend(fontsize=8)
        ax.set_title("exp-001 flux balance per channel")
        fig.tight_layout()
        fig.savefig(media / "exp001_flux.png", dpi=110)
        plt.close(fig)
        media_files.append("media/exp001_flux.png")

    # 5 ---------------------------------------------------------------------
    mld = max(int(x["max_local_density"]) for v in mrows.values() for x in v)
    checks.append({"name": "5 no collapse", "pass": mld <= 8,
                   "detail": f"max atoms within 1σ of any atom, over all runs and observations: {mld} (<= 8)"})
    metrics["max_local_density"] = mld

    # 6 ---------------------------------------------------------------------
    D = [r for r in runs if r["set"] == "D"]
    hashes = ["", ""]
    if D:
        hashes = []
    for r in D:
        z = np.load(runs_root / r["id"] / "final_state.npz")
        h = hashlib.sha256()
        for k in sorted(z.files):
            if k != "config_json":
                h.update(k.encode())
                h.update(np.ascontiguousarray(z[k]).tobytes())
        hashes.append(h.hexdigest())
    if D:
        pass6 = len(hashes) == 2 and hashes[0] == hashes[1]
        checks.append({"name": "6 determinism", "pass": pass6,
                       "detail": f"state sha256 after {D[0]['equil']} steps: {hashes[0][:16]} vs {hashes[1][:16]}"})
    else:
        checks.append({"name": "6 determinism", "pass": False, "status": "inconclusive",
                       "detail": "set D not run in this trial"})

    # 7 ---------------------------------------------------------------------
    # A2 tests, A2.1 statistics: per-test two-sided p from the block t-statistic
    # (t, 19 dof); Holm–Bonferroni at family-wise α = 0.01 per run set (A, B) over the
    # pass/fail tests (n_bonds, every type-pair bond count with bonds, upward U).
    # Upward U: p = two-sided p if slope > 0, else 1 (a downward trend cannot fail).
    from ark_oracle.observe import bonds_by_pair
    obs_names = ["U", "n_bonds", "largest_molecule", "n_distinct"]
    run7, not_eq_total = {}, 0
    reported7 = {"U_down": [], "largest_molecule": [], "n_distinct": []}
    fam = {}            # set -> list of (run id, test name, p, p_ols diagnostic)
    fig, axes = plt.subplots(2, 2, figsize=(10, 6))
    for r in runs:
        if r["set"] == "D":
            continue
        rows = [x for x in mrows[r["id"]] if int(x["step"]) >= r["equil"]]
        t = [int(x["step"]) for x in rows]
        res = {o: trend_test(t, [float(x[o]) for x in rows]) for o in obs_names}
        z = np.load(runs_root / r["id"] / "final_state.npz")
        K = z["break_cnt"].shape[0]
        d = data[r["id"]]
        tests = fam.setdefault(r["set"], [])
        tests.append((r["id"], "n_bonds", res["n_bonds"]["p"], res["n_bonds"]["p_ols_t18"]))
        up = res["U"]["slope"] > 0
        tests.append((r["id"], "U upward", res["U"]["p"] if up else 1.0, res["U"]["p_ols_t18"] if up else 1.0))
        pair_res = {}
        if "pair_counts" in d and len(d["pair_steps"]):
            ps, pc = d["pair_steps"], d["pair_counts"]
            for a_ in range(K):
                for b_ in range(a_, K):
                    y = pc[:, a_, b_]
                    if y.max() > 0:
                        tr = trend_test(ps, y)
                        pair_res[f"{a_}-{b_}"] = tr
                        tests.append((r["id"], f"bond pair {a_}-{b_}", tr["p"], tr["p_ols_t18"]))
        bbp = bonds_by_pair(z["types"], z["bonds"], K)
        brk = (d["snap_break"][-1] - d["snap_break"][0]).sum(-1) if "snap_break" in d else np.zeros((K, K))
        not_eq = [(int(a_), int(b_)) for a_ in range(K) for b_ in range(a_, K) if bbp[a_, b_] > 0 and brk[a_, b_] < 100]
        not_eq_total += len(not_eq)
        if res["U"]["trend"] and res["U"]["slope"] < 0:
            reported7["U_down"].append(r["id"])
        for o in ("largest_molecule", "n_distinct"):
            if res[o]["trend"]:
                reported7[o].append(r["id"])
        run7[r["id"]] = {"set": r["set"], "fail_reasons": [],
                         "reported_trends_3se": [o for o in obs_names if res[o]["trend"]],
                         "not_equilibrated_channels": not_eq, "tests": res, "pair_tests": pair_res}
        for ax, o in zip(axes.flat, obs_names):
            allrows = mrows[r["id"]]
            ax.plot([int(x["step"]) * float(r["dt"]) for x in allrows], [float(x[o]) for x in allrows], lw=0.7,
                    label=r["id"].split("-", 3)[-1])
            ax.set_title(o, fontsize=9)
            ax.set_xlabel("time (τ)", fontsize=8)
    holm7, fails7, n_tests7, diag7 = {}, [], 0, {}
    for st_, tests in fam.items():
        adj, rej = holm([x[2] for x in tests], HOLM_ALPHA)
        adj_o, rej_o = holm([x[3] for x in tests], HOLM_ALPHA)
        n_tests7 += len(tests)
        holm7[st_] = {"m": len(tests), "alpha": HOLM_ALPHA,
                      "tests": [{"run": rid, "test": nm, "p_raw": float(pr), "p_holm": float(pa), "reject": bool(rj)}
                                for (rid, nm, pr, _), pa, rj in zip(tests, adj, rej)]}
        diag7[st_] = {"m": len(tests), "rejected": [f"{x[0]}: {x[1]}" for x, rj in zip(tests, rej_o) if rj],
                      "min_p_holm": float(adj_o.min()) if len(tests) else None}
        for (rid, nm, _, _), rj in zip(tests, rej):
            if rj:
                run7[rid]["fail_reasons"].append(nm)
    for rid, v in run7.items():
        v["status"] = "fail" if v["fail_reasons"] else "pass"
        if v["fail_reasons"]:
            fails7.append(rid)
    axes.flat[0].legend(fontsize=5, ncol=2)
    fig.suptitle("exp-001 A2 observables (equilibration + window)")
    fig.tight_layout()
    fig.savefig(media / "exp001_timeseries.png", dpi=110)
    plt.close(fig)
    media_files.append("media/exp001_timeseries.png")
    st7 = "fail" if fails7 else "pass"
    min_adj = {k: min((x["p_holm"] for x in v["tests"]), default=None) for k, v in holm7.items()}
    min_raw = {k: min((x["p_raw"] for x in v["tests"]), default=None) for k, v in holm7.items()}
    checks.append({"name": "7 stationarity (reaction equilibrium)", "pass": st7 == "pass", "status": st7,
                   "detail": "A2.1: Holm–Bonferroni, family-wise alpha 0.01 per run set over "
                             + ", ".join(f"set {k}: {v['m']} tests (min raw p {min_raw[k]:.3g}, min Holm-adjusted p "
                                         f"{min_adj[k]:.3g})" for k, v in holm7.items())
                             + "; rejected (fail): "
                             + ("; ".join(f"{k}: {', '.join(run7[k]['fail_reasons'])}" for k in fails7) or "none")
                             + f". Reported only (3 SE rule): downward U trend {len(reported7['U_down'])} runs, "
                             f"largest-molecule trend {len(reported7['largest_molecule'])}, distinct-hash trend "
                             f"{len(reported7['n_distinct'])}; not-equilibrated channels (bonds present, < 100 Break "
                             f"events): {not_eq_total}. Diagnostic (not A2.1): OLS-SE t(18) + Holm rejects "
                             + ("; ".join(f"set {k}: {len(v['rejected'])}" for k, v in diag7.items()))})
    metrics["check7"] = run7
    metrics["check7_holm"] = holm7
    metrics["check7_diagnostic_ols_t18_holm"] = diag7
    metrics["check7_reported"] = reported7
    metrics["check7_n_tests"] = n_tests7
    metrics["not_equilibrated_channels"] = not_eq_total

    # ledger plot
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
    for k, v in lrows.items():
        ax[0].semilogy([int(x["step"]) for x in v],
                       [max(1e-18, float(x["ledger_error"]) / max(1, abs(float(x["U"])))) for x in v], lw=0.6)
        m = mrows[k]
        ax[1].plot([int(x["step"]) for x in m], [float(x["R_integrator"]) for x in m], lw=0.6)
    ax[0].axhline(1e-9, color="r", lw=0.8)
    ax[0].set_title("ledger error / max(1,|U|)", fontsize=9)
    ax[1].set_title("integrator residual R (cumulative, kT)", fontsize=9)
    fig.tight_layout()
    fig.savefig(media / "exp001_ledger.png", dpi=110)
    plt.close(fig)
    media_files.append("media/exp001_ledger.png")

    for c in checks:
        c.setdefault("status", "pass" if c["pass"] else "fail")
    any_fail = any(c["status"] == "fail" for c in checks)
    any_inc = any(c["status"] == "inconclusive" for c in checks)
    status = "failed" if any_fail else ("inconclusive" if any_inc else "passed")
    npass = sum(c["status"] == "pass" for c in checks)
    summary = (f"{'TRIAL/QUICK (not the preregistered run) — ' if quick else ''}"
               f"{npass}/7 checks passed"
               + (f"; failed: {', '.join(c['name'] for c in checks if c['status'] == 'fail')}" if any_fail else "")
               + (f"; inconclusive: {', '.join(c['name'] for c in checks if c['status'] == 'inconclusive')}"
                  if any_inc else "")
               + f". Spec {next(iter(cfgs.values()))['spec_version']}, integrator "
                 f"{next(iter(cfgs.values())).get('integrator', '?')}, {len(runs)} runs.")
    return {"id": "exp-001", "title": TITLE, "status": status, "summary": summary,
            "metrics": metrics, "checks": checks, "media": media_files,
            "runs": [r["id"] for r in runs], "quick": quick,
            "git_commit": next(iter(cfgs.values())).get("git_commit"),
            "spec_version": next(iter(cfgs.values()))["spec_version"],
            "integrator": next(iter(cfgs.values())).get("integrator"), "attempt": "A2",
            "amendments_applied": ["A2", "A2.1"]}


# ---------------------------------------------------------------------- main
def warm_cache():
    """Compile every kernel once in this process so workers load the cache
    instead of compiling concurrently."""
    from ark_oracle.config import RunConfig
    from ark_oracle.observe import pair_bond_histogram, summary
    from ark_oracle.simulation import Simulation
    for ch in ({"seed": 1}, SET_A_CHEM):
        sim = Simulation(RunConfig(N=200, density=0.4, chemistry=ch))
        sim.advance(5)
        sim.ledger_check()
        summary(sim.pos, sim.types, sim.bonds, sim.L, sim.chem.K)
        pair_bond_histogram(sim.pos, sim.types, sim.bonds, sim.eps, sim.Btab, sim.P, sim.L)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--quick", action="store_true", help="short smoke version (writes to runs/exp-001-quick/)")
    ap.add_argument("--workers", type=int, default=min(12, os.cpu_count() or 4))
    ap.add_argument("--analyze-only", action="store_true")
    ap.add_argument("--only", nargs="*", help="run only these run ids")
    ap.add_argument("--equil", type=int, help="trial only: override equilibration steps (not preregistered)")
    ap.add_argument("--window", type=int, help="trial only: override window steps (must be a multiple of 2000)")
    ap.add_argument("--sets", default="ABD", help="subset of run sets, e.g. A (trial/debug)")
    ap.add_argument("--integrator", default="lm", choices=["lm", "euler"],
                    help="comparison only: euler is NOT the A2 preregistered run")
    a = ap.parse_args(argv)
    pre, runs = plan(a.quick, a.equil, a.window, a.sets, a.integrator)
    trial = bool(a.quick or a.equil or a.window or a.sets != "ABD" or a.integrator != "lm")
    out_dir = RUNS / (pre + ("" if a.sets == "ABD" else f"-sets{a.sets}")) if trial else EXP_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    if not a.analyze_only:
        todo = [r for r in runs if not a.only or r["id"] in a.only]
        todo.sort(key=lambda r: -(r["N"] * (r["equil"] + r["window"])))      # longest first
        warm_cache()
        ctx = mp.get_context("spawn")
        os.environ["NUMBA_NUM_THREADS"] = "1"
        t0 = time.time()
        with ctx.Pool(processes=min(a.workers, len(todo))) as pool:
            for res in pool.imap_unordered(run_one, todo):
                print(f"[{time.time() - t0:7.0f}s] {res['id']}: {res['status']}", flush=True)
                if "trace" in res:
                    print(res["trace"], file=sys.stderr)
    result = analyze(runs, out_dir, quick=bool(trial))
    path = out_dir / "result.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    os.replace(tmp, path)
    print(json.dumps({k: result[k] for k in ("status", "summary")}, indent=1))
    for c in result["checks"]:
        print(f"  [{c['status']:>12}] {c['name']}: {c['detail']}")
    print(path)


if __name__ == "__main__":
    main()
