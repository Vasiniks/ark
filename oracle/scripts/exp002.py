"""exp-002 "First driven universes (pilot)" — runs and analysis exactly as preregistered in
lab/experiments/exp-002-first-vents/README.md (preregistration, Amendment A1, Deviation D1),
spec v0.2.2 (Leimkuhler–Matthews motion), trend statistics per ADR-0013.

    python scripts/exp002.py --workers 10      # all runs, then the analysis
    python scripts/exp002.py --analyze-only    # recompute the analysis from finished runs
    python scripts/exp002.py --quick           # smoke version -> runs/exp-002-quick/

Runs (run seed 1, N = 4000, density 0.4 -> L = 100, all T0 = 1):
  chemistry seeds 101..112 (§3.5 prior) x conditions
    D  driven: vents T_v = 3, R_v = 8 at (L/4, L/4) and (3L/4, 3L/4)
    E  equilibrium twin: the same vents with T_v = 1
    M  motion-only control: D with reactions off (p_att = 0)
  Δt = 0.001, 3x10⁵ steps (300 τ). Observables every 1000 steps; D runs render a frame
  every 2000 steps (sample.gif / sample.mp4).
  A1(c) spot check: chemistry seeds 101 and 102 (chosen up front, "seeds 101 and 102 if
  simpler" — so all runs can start at once), D and E only, Δt = 0.0005, 6x10⁵ steps
  (the same 300 τ), observables every 2000 steps (the same 1 τ).

Analysis (second half of each run = the last 150 τ; 20 consecutive blocks):
  H1 (hard check, A1):
   (a) Σ̇_env(D) − Σ̇_env(E) > 0 beyond 3 SE for every chemistry. Σ̇ = (Σ_env(t_end) −
       Σ_env(t_mid)) / 150 τ; SE from the 20 paired block differences (D and E blocks
       cover the same steps): SE = sd(block differences) / sqrt(20).
   (b) Σ̇_env(E) agrees with ⟨Ṙ⟩/T₀ within 3 SE for every chemistry (paired blocks of
       Σ̇_env − Ṙ/T₀ in the E run). Note: by the §8.3 identity this difference equals −U̇/T₀.
   (c) for seeds 101 and 102: |Δ(Δt = 0.0005) − Δ(Δt = 0.001)| ≤ 0.2·|Δ(Δt = 0.001)|,
       with Δ = Σ̇(D) − Σ̇(E) in units of 1/τ.
  D vs E over the second half (measurement 2): number-average molecule size (N / number
   of molecules incl. free atoms), distinct hashes, largest molecule, n_bonds, bonds by
   type pair, Break events per τ, and the atom-weighted molecule size distribution (size
   classes 1, 2, 3–4, 5–8, 9–16, 17–32, 33–64, ≥ 65). Mean and SE per run from 20 block
   means (SE = sd/sqrt(20)); difference Δ = D − E with SE = sqrt(SE_D² + SE_E²).
   A difference is claimed only if |Δ| > 3 SE AND |Δ| > |E-twin drift over the second
   half| (D1; drift = OLS slope of the E series x 150 τ).
  H3 (prediction): a chemistry "shows a measurable driven difference in molecular
   organisation" if distinct hashes, largest molecule or mean molecule size differs by
   the rule above. H3 holds if 1 to 3 of 12 chemistries do.
   SPEC-AMBIGUITY: H3's "outside the 3-SE band of the equilibrium twin" is implemented as
   |D − E| > 3·sqrt(SE_D² + SE_E²) plus the D1 drift condition.
  H2 (prediction): holds if at least 7 of 12 ("most") chemistries show no such
   organisation difference. SPEC-AMBIGUITY: "no qualitative difference beyond vent
   depletion and more bond turnover near vents" is operationalised with the same three
   organisation measures; bond-pair counts, Break rate and size classes are reported.
  Density profile (measurement 3): atom density against distance to the nearest vent
   centre (0.5σ bins, area of each annulus on the torus computed on a 0.1σ grid),
   accumulated over the second half for D, M and E. Reported: core (d < 6σ) and bulk
   (d > 15σ) densities, the core/bulk ratio, and D/M per bin with 20-block SE; D vs M core
   density differs if |Δ| > 3 SE.
  Outcome label per D run (measurement 4): gas (mean molecule size < 1.5), gel (largest
   molecule > 50% of atoms), clusters (otherwise), from second-half means.
Outputs: lab/experiments/exp-002-first-vents/result.json and media/ (plots, contact sheet
of all 12 final D frames, the 3 most interesting D samples as mp4 ≤ 3 MB), plus copies of
those mp4s in lab/samples/exp002-<chem>.mp4.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import pathlib
import shutil
import subprocess
import sys
import time
import traceback

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[2]
EXP_DIR = REPO / "lab" / "experiments" / "exp-002-first-vents"
SAMPLES = REPO / "lab" / "samples"
RUNS = REPO / "runs"
TITLE = "First driven universes (pilot)"
CHEMS = list(range(101, 113))
SPOT_CHEMS = [101, 102]
NBLOCKS = 20
N_ATOMS = 4000
DENSITY = 0.4
T_HOT = 3.0
R_VENT = 8.0
SIZE_EDGES = [1, 2, 3, 5, 9, 17, 33, 65]          # class k = sizes in [edge_k, edge_{k+1})
SIZE_LABELS = ["1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", ">=65"]
PROF_W = 0.5
PROF_NB = 72                                      # distances 0 .. 36σ (max nearest-vent distance ≈ 35.4)
CORE_R, BULK_R = 6.0, 15.0


def box_L():
    return math.sqrt(N_ATOMS / DENSITY)


def vents_for(T):
    L = box_L()
    return [{"x": L / 4, "y": L / 4, "R": R_VENT, "T": T}, {"x": 3 * L / 4, "y": 3 * L / 4, "R": R_VENT, "T": T}]


# ---------------------------------------------------------------------- plan
def plan(quick=False):
    steps, obs = (6000, 100) if quick else (300_000, 1000)
    pre = "exp-002-quick" if quick else "exp-002"
    runs = []
    for c in CHEMS:
        for cond in ("D", "E", "M"):
            runs.append({"id": f"{pre}-c{c}-{cond}", "chem": c, "cond": cond, "dt": 0.001, "steps": steps,
                         "obs": obs, "render": 2 * obs if cond == "D" else 0, "spot": False})
    for c in SPOT_CHEMS:
        for cond in ("D", "E"):
            runs.append({"id": f"{pre}-c{c}-{cond}-dt0.0005", "chem": c, "cond": cond, "dt": 0.0005,
                         "steps": 2 * steps, "obs": 2 * obs, "render": 0, "spot": True})
    for r in runs:
        r["experiment"] = "exp-002" if not quick else pre
    return pre, runs


# ---------------------------------------------------------------------- worker
def nearest_vent_distance(pos, L, centres):
    d = None
    for cx, cy in centres:
        dx = pos[:, 0] - cx
        dy = pos[:, 1] - cy
        dx -= L * np.rint(dx / L)
        dy -= L * np.rint(dy / L)
        r = np.hypot(dx, dy)
        d = r if d is None else np.minimum(d, r)
    return d


class Collector:
    """Read-only observer (law 6): molecule-size statistics and type-pair bond counts at
    every observation, and the nearest-vent density profile per block of the second half.
    Saves its state at checkpoint steps so a run resumes consistently."""

    def __init__(self, spec, path, ck_every):
        self.spec = spec
        self.path = path
        self.every = spec["obs"]
        self.ck_every = ck_every
        L = box_L()
        self.L = L
        self.centres = [(L / 4, L / 4), (3 * L / 4, 3 * L / 4)]
        self.steps, self.mean_size, self.n_comp, self.size_cls, self.pairs = [], [], [], [], []
        self.prof = np.zeros((NBLOCKS, PROF_NB))
        self.prof_frames = np.zeros(NBLOCKS)

    def load(self, step):
        if not os.path.exists(self.path):
            return False
        d = np.load(self.path)
        if int(d["step"]) != step:
            return False
        self.steps = d["steps"].tolist()
        self.mean_size = d["mean_size"].tolist()
        self.n_comp = d["n_comp"].tolist()
        self.size_cls = list(d["size_cls"]) if len(self.steps) else []
        self.pairs = list(d["pairs"]) if len(self.steps) else []
        self.prof = d["prof"]
        self.prof_frames = d["prof_frames"]
        return True

    def save(self, step):
        arrs = {"step": np.array(step), "steps": np.array(self.steps, dtype=np.int64),
                "mean_size": np.array(self.mean_size), "n_comp": np.array(self.n_comp, dtype=np.int64),
                "prof": self.prof, "prof_frames": self.prof_frames}
        if self.steps:
            arrs["size_cls"] = np.stack(self.size_cls)
            arrs["pairs"] = np.stack(self.pairs)
        tmp = self.path + ".tmp.npz"
        np.savez_compressed(tmp, **arrs)
        os.replace(tmp, self.path)

    def __call__(self, sim):
        from ark_oracle.observe import bonds_by_pair, components
        s = sim.step
        if s in self.steps:
            return
        comp = components(sim.bonds)
        sizes = np.bincount(comp)
        sizes = sizes[sizes > 0]
        ncomp = len(sizes)
        cls = np.zeros(len(SIZE_EDGES))
        k = np.searchsorted(SIZE_EDGES, sizes, side="right") - 1
        np.add.at(cls, k, sizes)
        self.steps.append(s)
        self.mean_size.append(sim.N / ncomp)
        self.n_comp.append(ncomp)
        self.size_cls.append(cls / sim.N)
        self.pairs.append(bonds_by_pair(sim.types, sim.bonds, sim.chem.K))
        half = self.spec["steps"] // 2
        if s > half:
            b = min(NBLOCKS - 1, (s - half - 1) * NBLOCKS // half)
            d = nearest_vent_distance(sim.pos, self.L, self.centres)
            h = np.bincount(np.minimum((d / PROF_W).astype(np.int64), PROF_NB - 1), minlength=PROF_NB)
            self.prof[b] += h
            self.prof_frames[b] += 1
        if s % self.ck_every == 0:
            self.save(s)


def run_one(spec, out_root=str(RUNS)):
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import numba
    numba.set_num_threads(1)
    from ark_oracle.config import RunConfig
    from ark_oracle.run import Runner
    rdir = pathlib.Path(out_root) / spec["id"]
    done = rdir / "exp002_data.npz"
    if done.exists():
        return {"id": spec["id"], "status": "skipped (done)"}
    ck_every = 10 * spec["obs"]
    cfg = RunConfig(run_id=spec["id"], experiment=spec["experiment"], N=N_ATOMS, density=DENSITY,
                    steps=spec["steps"], run_seed=1, chemistry={"seed": spec["chem"]}, dt=spec["dt"],
                    vents=vents_for(1.0 if spec["cond"] == "E" else T_HOT),
                    n_obs=spec["obs"], n_check=spec["obs"], render_every=spec["render"], render_size=480,
                    checkpoint_every=ck_every,
                    physics_overrides={"p_att": 0.0} if spec["cond"] == "M" else {},
                    notes=f"exp-002 condition {spec['cond']}" + (" (A1(c) spot check)" if spec["spot"] else ""))
    t0 = time.time()
    rdir.mkdir(parents=True, exist_ok=True)
    col = Collector(spec, str(rdir / "exp002_partial.npz"), ck_every)
    ck = rdir / "checkpoint.npz"
    if ck.exists():
        step = int(np.load(ck)["step"])
        if not col.load(step):
            ck.unlink()
            for f in ("metrics.csv", "ledger.csv"):
                (rdir / f).unlink(missing_ok=True)
            shutil.rmtree(rdir / "frames", ignore_errors=True)
    runner = Runner(cfg, out_root, observers=[col], quiet=True)
    try:
        runner.run()
    except Exception as e:
        return {"id": spec["id"], "status": f"failed: {type(e).__name__}: {e}", "trace": traceback.format_exc()}
    col.save(runner.sim.step)
    os.replace(col.path, done)
    ck.unlink(missing_ok=True)
    return {"id": spec["id"], "status": "done", "seconds": round(time.time() - t0, 1)}


# ---------------------------------------------------------------------- stats
def read_metrics(path):
    import csv
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def second_half(steps, total):
    """Indices of observations in the second half, including the midpoint (for increments)."""
    steps = np.asarray(steps)
    return np.nonzero(steps >= total // 2)[0]


def block_edges(n_points, nb=NBLOCKS):
    """Boundaries (indices into n_points samples) of nb consecutive increment blocks."""
    nb = min(nb, n_points - 1)
    return np.unique(np.round(np.linspace(0, n_points - 1, nb + 1)).astype(int))


def block_rates(t, y):
    """Mean rate over the span and its block rates (dy/dt over consecutive blocks)."""
    e = block_edges(len(t))
    r = np.array([(y[e[i + 1]] - y[e[i]]) / (t[e[i + 1]] - t[e[i]]) for i in range(len(e) - 1)])
    return (y[-1] - y[0]) / (t[-1] - t[0]), r


def mean_se(t, y, nb=NBLOCKS):
    """Mean of a sampled observable and SE from nb block means; OLS drift over the span."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    bm = np.array([b.mean() for b in np.array_split(y, min(nb, len(y))) if len(b)])
    se = float(bm.std(ddof=1) / math.sqrt(len(bm))) if len(bm) > 1 else float("nan")
    tc = t - t.mean()
    den = float((tc * tc).sum())
    slope = float((tc * (y - y.mean())).sum() / den) if den > 0 else 0.0
    return float(y.mean()), se, slope * float(t[-1] - t[0])


def compare(D, E):
    """D, E: (mean, se, drift). Returns Δ, SE, z and whether a driven difference is claimed."""
    d = D[0] - E[0]
    se = math.sqrt(D[1] ** 2 + E[1] ** 2)
    z = d / se if se > 0 else (0.0 if d == 0 else math.copysign(math.inf, d))
    claim = bool(abs(z) > 3 and abs(d) > abs(E[2]))
    return {"D": D[0], "E": E[0], "diff": d, "se": se, "z": z, "E_drift": E[2], "D_drift": D[2], "claim": claim}


def annulus_areas(L, centres, h=0.1):
    g = (np.arange(int(round(L / h))) + 0.5) * h
    X, Y = np.meshgrid(g, g, indexing="ij")
    P = np.stack([X.ravel(), Y.ravel()], 1)
    d = nearest_vent_distance(P, L, centres)
    cnt = np.bincount(np.minimum((d / PROF_W).astype(np.int64), PROF_NB - 1), minlength=PROF_NB)
    return cnt * h * h


# ---------------------------------------------------------------------- analysis
def analyze(runs, out_dir: pathlib.Path, runs_root=RUNS, quick=False):
    os.environ.setdefault("MPLCONFIGDIR", str(REPO / "oracle" / ".numba_cache" / "mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    media = out_dir / "media"
    media.mkdir(parents=True, exist_ok=True)
    missing = [r["id"] for r in runs if not (runs_root / r["id"] / "exp002_data.npz").exists()]
    if missing:
        return {"id": "exp-002", "title": TITLE, "status": "inconclusive",
                "summary": f"{len(missing)} of {len(runs)} runs did not finish: {', '.join(missing)}",
                "metrics": {}, "checks": [], "media": []}
    M, C, CFG = {}, {}, {}
    for r in runs:
        d = runs_root / r["id"]
        M[r["id"]] = read_metrics(d / "metrics.csv")
        C[r["id"]] = np.load(d / "exp002_data.npz")
        CFG[r["id"]] = json.loads((d / "config.json").read_text())
    byk = {(r["chem"], r["cond"], r["spot"]): r for r in runs}
    checks, metrics, media_files = [], {}, []
    T0 = 1.0
    L = box_L()

    # invariants (reported as a check: the run would have aborted otherwise)
    viol = 0
    nchk = 0
    for rid in M:
        import csv
        rows = list(csv.DictReader(open(runs_root / rid / "ledger.csv")))
        nchk += len(rows)
        viol += sum(1 for x in rows if not (x["ledger_ok"] == "1" and x["atoms_ok"] == "1" and x["bonds_ok"] == "1"))
    checks.append({"name": "invariants (§2.2 atom conservation, §8.3 ledger closure)", "pass": viol == 0,
                   "detail": f"{nchk} checks over {len(M)} runs; violations: {viol}"})

    # ---------------------------------------------------------------- H1
    def sigma_rates(r):
        m = M[r["id"]]
        idx = second_half(m["step"], r["steps"])
        t = m["time"][idx]
        return t, m["entropy_prod"][idx], m["R_integrator"][idx], m["U"][idx]

    def h1_delta(rD, rE):
        tD, SD, _, _ = sigma_rates(rD)
        tE, SE_, RE, UE = sigma_rates(rE)
        assert np.allclose(tD, tE)
        mD, bD = block_rates(tD, SD)
        mE, bE = block_rates(tE, SE_)
        mR, bR = block_rates(tE, RE)
        diff = bD - bE
        se_a = float(diff.std(ddof=1) / math.sqrt(len(diff)))
        b_b = bE - bR / T0
        se_b = float(b_b.std(ddof=1) / math.sqrt(len(b_b)))
        mU, _ = block_rates(tE, UE)
        sdD = float(bD.std(ddof=1) / math.sqrt(len(bD)))
        sdE = float(bE.std(ddof=1) / math.sqrt(len(bE)))
        return {"sigma_D": mD, "sigma_D_se": sdD, "sigma_E": mE, "sigma_E_se": sdE, "R_rate_E": mR,
                "delta": mD - mE, "delta_se": se_a, "delta_z": (mD - mE) / se_a if se_a > 0 else float("inf"),
                "E_minus_R": mE - mR / T0, "E_minus_R_se": se_b,
                "E_minus_R_z": (mE - mR / T0) / se_b if se_b > 0 else float("inf"), "U_rate_E": mU}

    h1 = {}
    for c in CHEMS:
        h1[c] = h1_delta(byk[(c, "D", False)], byk[(c, "E", False)])
    fa = [c for c in CHEMS if not (h1[c]["delta"] > 3 * h1[c]["delta_se"])]
    fb = [c for c in CHEMS if not (abs(h1[c]["E_minus_R"]) <= 3 * h1[c]["E_minus_R_se"])]
    checks.append({"name": "H1(a) Σ̇(D) − Σ̇(E) > 0 beyond 3 SE, every chemistry", "pass": not fa,
                   "detail": f"failing chemistries: {fa or 'none'}; Δ/SE range "
                             f"{min(h1[c]['delta_z'] for c in CHEMS):.1f} .. {max(h1[c]['delta_z'] for c in CHEMS):.1f}; "
                             f"Δ range {min(h1[c]['delta'] for c in CHEMS):.1f} .. {max(h1[c]['delta'] for c in CHEMS):.1f} per τ"})
    checks.append({"name": "H1(b) Σ̇(E) agrees with ⟨Ṙ⟩/T0 within 3 SE, every chemistry", "pass": not fb,
                   "detail": f"failing chemistries: {fb or 'none'}; (Σ̇(E) − Ṙ/T0)/SE per chemistry: "
                             + ", ".join(f"{c}: {h1[c]['E_minus_R_z']:.1f}" for c in CHEMS)
                             + " (equals −U̇(E)/T0 by §8.3)"})
    spot = {}
    for c in SPOT_CHEMS:
        hs = h1_delta(byk[(c, "D", True)], byk[(c, "E", True)])
        full = h1[c]["delta"]
        rel = abs(hs["delta"] - full) / abs(full) if full != 0 else float("inf")
        spot[c] = {"delta_dt0.001": full, "delta_dt0.001_se": h1[c]["delta_se"], "delta_dt0.0005": hs["delta"],
                   "delta_dt0.0005_se": hs["delta_se"], "rel_change": rel, "ok": bool(rel <= 0.2), "detail": hs}
    fc = [c for c in SPOT_CHEMS if not spot[c]["ok"]]
    checks.append({"name": "H1(c) D − E stable under Δt/2 within 20% (seeds 101, 102)", "pass": not fc,
                   "detail": "; ".join(f"chem {c}: Δ = {spot[c]['delta_dt0.001']:.2f} ± {spot[c]['delta_dt0.001_se']:.2f} "
                                       f"(Δt 0.001) vs {spot[c]['delta_dt0.0005']:.2f} ± {spot[c]['delta_dt0.0005_se']:.2f} "
                                       f"(Δt 0.0005), change {100 * spot[c]['rel_change']:.1f}%" for c in SPOT_CHEMS)})
    metrics["H1"] = {str(c): v for c, v in h1.items()}
    metrics["H1c_spot"] = {str(c): v for c, v in spot.items()}

    fig, ax = plt.subplots(figsize=(9, 3.8))
    x = np.arange(len(CHEMS))
    ax.bar(x - 0.27, [h1[c]["sigma_D"] for c in CHEMS], 0.27, yerr=[h1[c]["sigma_D_se"] for c in CHEMS], label="Σ̇ D")
    ax.bar(x, [h1[c]["sigma_E"] for c in CHEMS], 0.27, yerr=[h1[c]["sigma_E_se"] for c in CHEMS], label="Σ̇ E")
    ax.bar(x + 0.27, [h1[c]["R_rate_E"] / T0 for c in CHEMS], 0.27, label="Ṙ/T0 (E)")
    ax.set_xticks(x, [str(c) for c in CHEMS])
    ax.set_xlabel("chemistry seed"); ax.set_ylabel("rate (k_B per τ)"); ax.legend(fontsize=8)
    ax.set_title("exp-002 H1: entropy production, second half")
    fig.tight_layout(); fig.savefig(media / "exp002_entropy.png", dpi=110); plt.close(fig)
    media_files.append("media/exp002_entropy.png")

    # ---------------------------------------------------------------- D vs E
    def series(r):
        m, cd = M[r["id"]], C[r["id"]]
        half = r["steps"] // 2
        im = np.nonzero(m["step"] > half)[0]
        ic = np.nonzero(cd["steps"] > half)[0]
        assert np.array_equal(m["step"][im].astype(int), cd["steps"][ic])
        t = m["time"][im]
        out = {"mean_size": cd["mean_size"][ic], "n_distinct": m["n_distinct"][im],
               "largest_molecule": m["largest_molecule"][im], "n_bonds": m["n_bonds"][im]}
        for k, lab in enumerate(SIZE_LABELS):
            out[f"size_frac_{lab}"] = cd["size_cls"][ic, k]
        K = cd["pairs"].shape[1]
        for a in range(K):
            for b in range(a, K):
                out[f"bonds_{a}-{b}"] = cd["pairs"][ic, a, b]
        return t, out

    ORG = ["n_distinct", "largest_molecule", "mean_size"]
    dve, org_claims, labels = {}, {}, {}
    for c in CHEMS:
        rD, rE = byk[(c, "D", False)], byk[(c, "E", False)]
        tD, sD = series(rD)
        tE, sE = series(rE)
        res = {}
        for k in sD:
            if k.startswith("bonds_") and sD[k].max() == 0 and sE[k].max() == 0:
                continue
            res[k] = compare(mean_se(tD, sD[k]), mean_se(tE, sE[k]))
        # Break events per τ (block rates; drift of the E rate from OLS on its block rates)
        bres = []
        for r_ in (rD, rE):
            m = M[r_["id"]]
            idx = second_half(m["step"], r_["steps"])
            t = m["time"][idx]
            mr, br = block_rates(t, m["break_events"][idx])
            e = block_edges(len(t))
            tm = np.array([(t[e[i]] + t[e[i + 1]]) / 2 for i in range(len(e) - 1)])
            _, _, drift = mean_se(tm, br)
            bres.append((mr, float(br.std(ddof=1) / math.sqrt(len(br))), drift))
        res["break_rate"] = compare(*bres)
        dve[c] = res
        org_claims[c] = [k for k in ORG if res[k]["claim"]]
        ms = res["mean_size"]["D"]
        lg = res["largest_molecule"]["D"] / N_ATOMS
        lab = "gas" if ms < 1.5 else ("gel" if lg > 0.5 else "clusters")
        msE, lgE = res["mean_size"]["E"], res["largest_molecule"]["E"] / N_ATOMS
        labE = "gas" if msE < 1.5 else ("gel" if lgE > 0.5 else "clusters")
        labels[c] = {"D": lab, "E": labE, "D_mean_size": ms, "D_largest_frac": lg, "E_mean_size": msE,
                     "E_largest_frac": lgE}
    n_org = sum(1 for c in CHEMS if org_claims[c])
    h3 = 1 <= n_org <= 3
    h2 = (len(CHEMS) - n_org) >= 7
    metrics["D_vs_E"] = {str(c): v for c, v in dve.items()}
    metrics["organisation_differences"] = {str(c): v for c, v in org_claims.items()}
    metrics["outcome_labels"] = {str(c): v for c, v in labels.items()}
    other = {}
    for c in CHEMS:
        other[str(c)] = [k for k, v in dve[c].items() if v["claim"] and k not in ORG]
    metrics["other_differences"] = other

    # heatmap of z (clipped) for the headline observables
    keys = ORG + ["n_bonds", "break_rate"] + [f"size_frac_{l}" for l in SIZE_LABELS]
    Z = np.array([[np.clip(dve[c][k]["z"], -10, 10) if k in dve[c] else 0 for k in keys] for c in CHEMS])
    fig, ax = plt.subplots(figsize=(10, 5))
    im = ax.imshow(Z.T, cmap="RdBu_r", vmin=-10, vmax=10, aspect="auto")
    for i, c in enumerate(CHEMS):
        for j, k in enumerate(keys):
            if k in dve[c] and dve[c][k]["claim"]:
                ax.text(i, j, "*", ha="center", va="center", fontsize=10)
    ax.set_xticks(range(len(CHEMS)), [str(c) for c in CHEMS])
    ax.set_yticks(range(len(keys)), keys, fontsize=8)
    ax.set_xlabel("chemistry seed")
    fig.colorbar(im, label="(D − E) / SE, clipped at ±10")
    ax.set_title("exp-002 D vs E, second half (* = claimed: |z| > 3 and beyond E drift)")
    fig.tight_layout(); fig.savefig(media / "exp002_d_vs_e.png", dpi=110); plt.close(fig)
    media_files.append("media/exp002_d_vs_e.png")

    # ---------------------------------------------------------------- density profile
    areas = annulus_areas(L, [(L / 4, L / 4), (3 * L / 4, 3 * L / 4)])
    rc = (np.arange(PROF_NB) + 0.5) * PROF_W
    ok_bins = areas > 0
    core = (rc < CORE_R) & ok_bins
    bulk = (rc > BULK_R) & ok_bins

    def profile(r):
        cd = C[r["id"]]
        P, nf = cd["prof"], cd["prof_frames"]
        good = nf > 0
        dens = np.where(ok_bins, P[good] / nf[good, None] / np.where(ok_bins, areas, 1), np.nan)  # [blocks, bins]
        nb = dens.shape[0]
        core_b = (P[good][:, core].sum(1) / nf[good]) / areas[core].sum()
        bulk_b = (P[good][:, bulk].sum(1) / nf[good]) / areas[bulk].sum()
        return {"mean": np.nanmean(dens, 0), "se": np.nanstd(dens, 0, ddof=1) / math.sqrt(nb),
                "core": float(core_b.mean()), "core_se": float(core_b.std(ddof=1) / math.sqrt(nb)),
                "bulk": float(bulk_b.mean()), "bulk_se": float(bulk_b.std(ddof=1) / math.sqrt(nb))}

    prof, dens_claims = {}, []
    for c in CHEMS:
        p = {k: profile(byk[(c, k, False)]) for k in ("D", "E", "M")}
        dc = p["D"]["core"] - p["M"]["core"]
        se = math.sqrt(p["D"]["core_se"] ** 2 + p["M"]["core_se"] ** 2)
        prof[c] = {k: {"core": v["core"], "core_se": v["core_se"], "bulk": v["bulk"], "bulk_se": v["bulk_se"],
                       "core_over_bulk": v["core"] / v["bulk"]} for k, v in p.items()}
        prof[c]["D_minus_M_core"] = {"diff": dc, "se": se, "z": dc / se if se > 0 else float("inf"),
                                     "differs": bool(abs(dc) > 3 * se)}
        prof[c]["_curves"] = p
        if abs(dc) > 3 * se:
            dens_claims.append(c)
    fig, axes = plt.subplots(3, 4, figsize=(13, 8), sharex=True, sharey=True)
    for ax, c in zip(axes.flat, CHEMS):
        for k, col in (("M", "#999999"), ("E", "#0072B2"), ("D", "#D55E00")):
            cv = prof[c]["_curves"][k]
            m_ = ok_bins & np.isfinite(cv["mean"])
            ax.plot(rc[m_], cv["mean"][m_] / DENSITY, color=col, lw=1, label=k)
            ax.fill_between(rc[m_], (cv["mean"][m_] - cv["se"][m_]) / DENSITY, (cv["mean"][m_] + cv["se"][m_]) / DENSITY,
                            color=col, alpha=0.25, lw=0)
        ax.axvline(R_VENT, color="k", lw=0.5, ls=":")
        ax.set_title(f"chem {c}", fontsize=9)
    axes.flat[0].legend(fontsize=7)
    for ax in axes[-1]:
        ax.set_xlabel("distance to nearest vent centre (σ)", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("density / 0.4", fontsize=8)
    fig.suptitle("exp-002 density profile, second half (D driven, M motion-only, E equilibrium twin)")
    fig.tight_layout(); fig.savefig(media / "exp002_density.png", dpi=110); plt.close(fig)
    media_files.append("media/exp002_density.png")
    for c in CHEMS:
        prof[c].pop("_curves")
    metrics["density_profile"] = {str(c): v for c, v in prof.items()}
    metrics["density_D_vs_M_core_differs"] = dens_claims

    # time series plot
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.5))
    for i, c in enumerate(CHEMS):
        col = plt.cm.tab20(i / max(1, len(CHEMS) - 1))
        for cond, ls in (("D", "-"), ("E", ":")):
            r = byk[(c, cond, False)]
            m, cd = M[r["id"]], C[r["id"]]
            axes[0, 0].plot(cd["steps"] * r["dt"], cd["mean_size"], ls, lw=0.8, color=col,
                            label=str(c) if cond == "D" else None)
            axes[0, 1].plot(m["time"], m["largest_molecule"], ls, lw=0.8, color=col)
            axes[1, 0].plot(m["time"], m["n_distinct"], ls, lw=0.8, color=col)
            axes[1, 1].plot(m["time"], m["entropy_prod"], ls, lw=0.8, color=col)
    for ax, t_ in zip(axes.flat, ["mean molecule size", "largest molecule", "distinct hashes", "Σ_env (cumulative)"]):
        ax.set_title(t_, fontsize=9); ax.set_xlabel("time (τ)", fontsize=8)
    axes[0, 0].legend(fontsize=6, ncol=3, title="solid D, dotted E", title_fontsize=6)
    fig.tight_layout(); fig.savefig(media / "exp002_timeseries.png", dpi=110); plt.close(fig)
    media_files.append("media/exp002_timeseries.png")

    # ---------------------------------------------------------------- samples
    from PIL import Image
    tiles = []
    for c in CHEMS:
        fr = sorted((runs_root / byk[(c, "D", False)]["id"] / "frames").glob("frame_*.png"))
        tiles.append((c, Image.open(fr[-1]).convert("RGB") if fr else Image.new("RGB", (480, 480), "white")))
    tw = 300
    sheet = Image.new("RGB", (4 * tw, 3 * (tw + 18)), "white")
    from PIL import ImageDraw
    dr = ImageDraw.Draw(sheet)
    for k, (c, im_) in enumerate(tiles):
        x0, y0 = (k % 4) * tw, (k // 4) * (tw + 18)
        sheet.paste(im_.resize((tw, tw), Image.LANCZOS), (x0, y0 + 18))
        dr.text((x0 + 4, y0 + 3), f"chem {c} D  [{labels[c]['D']}]", fill=(40, 40, 40))
    sheet.quantize(colors=64).save(media / "exp002_contact_sheet.png", optimize=True)
    media_files.append("media/exp002_contact_sheet.png")

    def interest(c):
        zs = [abs(dve[c][k]["z"]) for k in ORG if np.isfinite(dve[c][k]["z"])]
        return (len(org_claims[c]), max(zs) if zs else 0.0)
    top = sorted(CHEMS, key=interest, reverse=True)[:3]
    SAMPLES.mkdir(parents=True, exist_ok=True)
    samples = []
    for c in top:
        src = runs_root / byk[(c, "D", False)]["id"] / "sample.mp4"
        if not src.exists():
            continue
        dst = media / f"exp002_c{c}_D.mp4"
        shrink_mp4(src, dst)
        shutil.copyfile(dst, SAMPLES / f"exp002-{c}.mp4")
        media_files.append(f"media/exp002_c{c}_D.mp4")
        samples.append({"chem": c, "media": f"media/exp002_c{c}_D.mp4", "sample": f"lab/samples/exp002-{c}.mp4",
                        "bytes": dst.stat().st_size, "why": {"organisation_claims": org_claims[c],
                                                             "max_abs_z": interest(c)[1]}})
    metrics["samples"] = samples

    # ---------------------------------------------------------------- verdict
    preds = [
        {"name": "H2 most chemistries (>= 7 of 12) show no organisation difference", "held": bool(h2),
         "detail": f"{len(CHEMS) - n_org} of 12 without a claimed organisation difference"},
        {"name": "H3 1 to 3 of 12 show an organisation difference", "held": bool(h3),
         "detail": f"{n_org} of 12: " + (", ".join(f"{c} ({', '.join(org_claims[c])})" for c in CHEMS if org_claims[c])
                                          or "none")},
    ]
    for c in checks:
        c["status"] = "pass" if c["pass"] else "fail"
    h1_ok = all(c["pass"] for c in checks)
    status = "passed" if h1_ok else "failed"
    lab_counts = {k: sum(1 for c in CHEMS if labels[c]["D"] == k) for k in ("gas", "clusters", "gel")}
    summary = ((f"TRIAL/QUICK (not the preregistered run) — " if quick else "")
               + f"H1 {'passed' if h1_ok else 'FAILED'} ("
               + ", ".join(f"{c['name'].split(' ')[0]} {c['status']}" for c in checks) + "). "
               + f"H2 {'held' if h2 else 'did not hold'}; H3 {'held' if h3 else 'did not hold'} "
               + f"({n_org}/12 chemistries with a driven organisation difference). "
               + f"D outcome labels: {lab_counts['gas']} gas, {lab_counts['clusters']} clusters, {lab_counts['gel']} gel. "
               + f"D vs M core density differs in {len(dens_claims)}/12. Spec {next(iter(CFG.values()))['spec_version']}, "
               + f"integrator {next(iter(CFG.values())).get('integrator')}, {len(runs)} runs.")
    return {"id": "exp-002", "title": TITLE, "status": status, "summary": summary, "metrics": metrics,
            "checks": checks, "predictions": preds, "media": media_files, "runs": [r["id"] for r in runs],
            "quick": quick, "git_commit": next(iter(CFG.values())).get("git_commit"),
            "spec_version": next(iter(CFG.values()))["spec_version"],
            "integrator": next(iter(CFG.values())).get("integrator"),
            "spot_check_chemistries": SPOT_CHEMS, "amendments_applied": ["A1", "D1"]}


def shrink_mp4(src, dst, limit=3_000_000):
    """Copy an mp4, re-encoding smaller if it exceeds `limit` bytes."""
    shutil.copyfile(src, dst)
    ff = shutil.which("ffmpeg")
    for scale, crf in ((480, 28), (360, 30), (320, 34)):
        if dst.stat().st_size <= limit or ff is None:
            return
        subprocess.run([ff, "-y", "-loglevel", "error", "-i", str(src), "-vf", f"scale={scale}:-2",
                        "-c:v", "libx264", "-crf", str(crf), "-pix_fmt", "yuv420p", str(dst)], check=True, timeout=600)
    if dst.stat().st_size > limit:          # last resort: fixed bitrate sized to the limit
        dur = float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0",
                                    str(src)], capture_output=True, text=True).stdout.strip() or 10)
        kbps = int(0.85 * limit * 8 / dur / 1000)
        subprocess.run([ff, "-y", "-loglevel", "error", "-i", str(src), "-vf", "scale=320:-2", "-c:v", "libx264",
                        "-b:v", f"{kbps}k", "-maxrate", f"{kbps}k", "-bufsize", f"{2 * kbps}k", "-pix_fmt", "yuv420p",
                        str(dst)], check=True, timeout=600)


# ---------------------------------------------------------------------- main
def warm_cache():
    from ark_oracle.config import RunConfig
    from ark_oracle.observe import bonds_by_pair, components, summary
    from ark_oracle.simulation import Simulation
    sim = Simulation(RunConfig(N=200, density=0.4, chemistry={"seed": 101},
                               vents=[{"x": 5.0, "y": 5.0, "R": 3.0, "T": 3.0}]))
    sim.advance(5)
    sim.ledger_check()
    summary(sim.pos, sim.types, sim.bonds, sim.L, sim.chem.K)
    components(sim.bonds)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--analyze-only", action="store_true")
    a = ap.parse_args(argv)
    pre, runs = plan(a.quick)
    out_dir = RUNS / pre if a.quick else EXP_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    if not a.analyze_only:
        todo = sorted(runs, key=lambda r: (-r["steps"], r["cond"] == "M"))      # longest first, M (cheap) last
        warm_cache()
        ctx = mp.get_context("spawn")
        os.environ["NUMBA_NUM_THREADS"] = "1"
        t0 = time.time()
        with ctx.Pool(processes=min(a.workers, len(todo))) as pool:
            for res in pool.imap_unordered(run_one, todo):
                print(f"[{time.time() - t0:7.0f}s] {res['id']}: {res['status']}", flush=True)
                if "trace" in res:
                    print(res["trace"], file=sys.stderr)
    global SAMPLES
    if a.quick:
        SAMPLES = out_dir / "samples"
    result = analyze(runs, out_dir, quick=a.quick)
    path = out_dir / "result.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    os.replace(tmp, path)
    print(json.dumps({k: result[k] for k in ("status", "summary")}, indent=1))
    for c in result["checks"]:
        print(f"  [{c['status']:>5}] {c['name']}: {c['detail']}")
    for p in result.get("predictions", []):
        print(f"  [{'held' if p['held'] else 'not held':>8}] {p['name']}: {p['detail']}")
    print(path)


if __name__ == "__main__":
    main()
