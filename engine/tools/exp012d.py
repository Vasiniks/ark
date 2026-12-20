"""exp-012d "Λ census": the §6.3 catalytic sum at bonded pairs in the far bulk of the exp-012c chemistries, as
preregistered in lab/experiments/exp-012d-lambda-census/README.md (commit cd9106d; pre-compute amendments R1–R4,
commit 1ae16d2). Reanalysis of saved runs only; no new simulation, no GPU.

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp012d.py selftest                 # unit checks (synthetic + one real snapshot, prints no statistic)
    $PY engine/tools/exp012d.py timing                   # census path on one real snapshot: prints the time only
    $PY engine/tools/exp012d.py analyze [--jobs 4]       # result.json + media/ (README "Measurements")

READ-ONLY on runs/exp-012c-c<s>-{D,D0} and on every start state named in their config.json.

Definitions (README "Setup" and amendment R3):
  Λ(i, j)   spec §6.3: Σ λ_{t_c}(t_i, t_j) over atoms c ∉ {i, j} with |x_c − m_ij| < r_cat (strict, minimum image),
            m_ij the canonical torus midpoint. Computed by the oracle's cell-list `reactions.catalysis_pair`
            (excl = −1, i.e. the Form/Break exclusion {i, j}) on an oracle `CellList` with the simulation's cut
            max(r_c, r_react, r_cat). λ is the oracle `Chemistry.from_config(config["chemistry"]).lam` (§3.4).
            Every pair is stored with i < j, so the oracle's midpoint x_lo + ½·minimg(x_hi − x_lo) is exactly the
            R3 form x_i + ½·minimg(x_j − x_i).
  Pairs     bonded: i < j with j in bonds[i] (bonds_<step>.i32, [N, 4] partner ids ascending, −1 padded; the
            mapping exp012c.components uses). Candidate: every i < j with minimum-image r_ij < r_react (strict),
            bonded or not (the oracle's §6.2 N_b list, `reactions.gather_neighbors`).
  Zone      of the midpoint: d = torus distance to the nearest vent centre − R_E (exp012c.molecules / geometry),
            zones by exp012c.zone_bins (far d ≥ ℓ_S = 4.7, near 0 ≤ d < ℓ_S, vent d < 0).
  Order     snapshot arrays are indexed by atom id (engine sim.rs read_positions / read_bonds use by_id), as is
            final_state/types.i32. Checked per run: sizes N; types = the start state's types (types are constant per
            atom) and match config type_counts; the final snapshot (step 5 000 000) equals final_state pos/bonds; in
            every snapshot the bond table is symmetric, ids are in range and no atom exceeds its type's valence.
  Census    all (pair, snapshot) instances of the 100 late-window snapshots pooled per run; quantiles by numpy's
            default (linear interpolation).
  P         lower weighted median (exp012c.wmedian_rows) of the per-chemistry p90 of far-zone bonded Λ, D arms only,
            exp-012c weights (exp012c.strata_and_weights ← exp010b.strata_of; checked against exp-012c's result.json),
            chemistries with < 100 far-zone bonded instances excluded and the rest renormalised (R1).
  Rows      1: P ≤ κ0 and no cluster chemistry (1015, 1024, 1042, 1044, 1062, 1088) has p90 ≥ 2κ0;
            2: P ≥ 2κ0; 3: otherwise, or no chemistry left. Point value decides; the bootstrap is descriptive.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import pathlib
import statistics
import sys
import time

import numpy as np
from numba import njit

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp012c as E  # noqa: E402  (loaders, zone function, weights, weighted median; nothing in it is changed)

from ark_oracle.chemistry import Chemistry  # noqa: E402
from ark_oracle.config import DEFAULT_PHYSICS  # noqa: E402
from ark_oracle.reactions import catalysis_pair, gather_neighbors, pair_midpoint  # noqa: E402
from ark_oracle.world import CellList  # noqa: E402

X = E.X
REPO = E.REPO
RUNS = E.RUNS
EXP_DIR = REPO / "lab" / "experiments" / "exp-012d-lambda-census"
EXP012C_RESULT = E.EXP_DIR / "result.json"

# ============================================================================ preregistered constants (README)
CHEMS = E.PILOT + E.MAIN                                # 1109, 1015, 1111, 1024, 1044, 1088, 1062, 1042
CLUSTER_CHEMS = (1015, 1024, 1042, 1044, 1062, 1088)    # R1: the row 1 clause, per individual chemistry
ARMS = ("D", "D0")                                      # D decides (R1); D0 descriptive
ROW_ARM = "D"
KAPPA0 = 3.0                                            # §3.4 κ0 (asserted against every run's config)
THRESHOLDS = {"1": 1.0, "2": 2.0, "k0": KAPPA0, "2k0": 2 * KAPPA0, "3k0": 3 * KAPPA0}
P_LO, P_HI = KAPPA0, 2 * KAPPA0                         # row boundaries: P ≤ κ0 (row 1), P ≥ 2κ0 (row 2)
CLUSTER_CLAUSE = 2 * KAPPA0                             # row 1 fails if a cluster chemistry has p90 ≥ 2κ0
MIN_FAR_PAIRS = 100                                     # R1: fewer far-zone bonded instances → excluded from P
N_BOOT = 10_000
BOOT_SEED = 12024                                       # PCG64(12024)
ELL_S = E.ELL_S                                         # 4.7 σ
ZONES = E.ZONES                                         # far, near, vent
PAIR_CLASSES = ("bonded", "candidate")
SNAP_STEPS = E.late_snapshot_steps()                    # 100 snapshots, total age (3000, 5000] τ
FINAL_STEP = E.END_STEP                                 # 5 000 000 = final_state
LAM_BIN = 0.1                                           # Λ histogram: [0, 30) in 0.1, last bin open
LAM_NB = 301
LAM_EDGES = np.round(np.arange(LAM_NB) * LAM_BIN, 10)  # lower edges, exact decimals
R_BIN = 0.4                                             # d histogram: distance to the vent centre, rxn_hist bins
R_NB = 141                                              # (width 0.4 σ, 141 bins, last open) → d = r − R_E
ROWS = {
    1: "P ≤ κ0 and no cluster chemistry has p90 ≥ 2κ0: the ADR proposes A (drawn per-pair G0, §6.3 sum, no cap).",
    2: "P ≥ 2κ0: the ADR proposes a cap, F (min(Λ, κ0)) as primary and B (single best catalyst) as the "
       "alternative, the choice argued in the ADR.",
    3: "Otherwise: the ADR proposes A and F as two arms of the Track A storage proof, which decides between them.",
}


def run_dir(chem, arm):
    return RUNS / f"exp-012c-c{chem}-{arm}"


# ============================================================================ Λ kernels (oracle physics only)
@njit(cache=True)
def candidate_pairs(pos, L, nc, cell_of, cell_start, cell_atoms, rreact):
    """All i < j with minimum-image r_ij < r_react (strict): the oracle's §6.2 N_i list, j > i kept."""
    N = pos.shape[0]
    buf = np.empty(256, dtype=np.int64)
    cap = 8 * N
    out = np.empty((cap, 2), dtype=np.int64)
    m = 0
    for i in range(N):
        n = gather_neighbors(i, pos, L, nc, cell_of, cell_start, cell_atoms, rreact, buf)
        for q in range(n):
            j = buf[q]
            if j > i:
                if m >= cap:
                    new = np.empty((2 * cap, 2), dtype=np.int64)
                    new[:m] = out[:m]
                    out = new
                    cap *= 2
                out[m, 0] = i
                out[m, 1] = j
                m += 1
    return out[:m]


@njit(cache=True)
def lambda_pairs(pairs, pos, types, lam, L, nc, cell_start, cell_atoms, rcat):
    """§6.3 Λ and the canonical midpoint of every pair (oracle catalysis_pair, Form/Break exclusion {i, j})."""
    M = pairs.shape[0]
    lam_out = np.empty(M)
    mid = np.empty((M, 2))
    for p in range(M):
        i = pairs[p, 0]
        j = pairs[p, 1]
        lam_out[p] = catalysis_pair(i, j, pos, types, lam, L, nc, cell_start, cell_atoms, rcat, -1)
        mx, my = pair_midpoint(i, j, pos, L)
        mid[p, 0] = mx
        mid[p, 1] = my
    return lam_out, mid


def bonded_pairs(bonds):
    """i < j pairs of the bond table (as exp012c.components)."""
    i, k = np.nonzero(bonds >= 0)
    j = bonds[i, k]
    m = i < j
    return np.stack([i[m], j[m]], 1).astype(np.int64)


def brute_lambda(pairs, pos, types, lam, L, rcat, chunk=256):
    """Independent numpy Λ: every atom c against every pair midpoint (no cell list). Midpoint m = x_i +
    ½·minimg(x_j − x_i) (i < j), wrapped into [0, L); minimum image and wrap by the §1.2/§5.1 rules."""
    def mi(d):
        h = 0.5 * L
        return np.where(d > h, d - L, np.where(d < -h, d + L, d))

    def wr(x):
        x = x - L * np.floor(x / L)
        x = np.where(x >= L, x - L, x)
        return np.where(x < 0.0, 0.0, x)

    out = np.empty(len(pairs))
    N = len(pos)
    ids = np.arange(N)
    for s in range(0, len(pairs), chunk):
        pr = pairs[s:s + chunk]
        i, j = pr[:, 0], pr[:, 1]
        assert np.all(i < j)
        m = wr(pos[i] + 0.5 * mi(pos[j] - pos[i]))
        dx = mi(pos[None, :, 0] - m[:, None, 0])
        dy = mi(pos[None, :, 1] - m[:, None, 1])
        inside = (dx * dx + dy * dy < rcat * rcat) & (ids[None, :] != i[:, None]) & (ids[None, :] != j[:, None])
        vals = lam[types[None, :], types[i][:, None], types[j][:, None]]
        out[s:s + chunk] = np.where(inside, vals, 0.0).sum(1)
    return out


# ============================================================================ zones (exp-012c's definition)
def vent_distance(pts, L, vents):
    """d = torus distance to the nearest vent centre − R_E: the formula of exp012c.molecules."""
    r = np.full(len(pts), np.inf)
    for v in vents:
        dv = pts - np.asarray(v)[None, :]
        dv -= L * np.round(dv / L)
        r = np.minimum(r, np.hypot(dv[:, 0], dv[:, 1]))
    return r - X.R_E


def zone_labels(d):
    """0 far, 1 near, 2 vent: exp012c.zone_bins applied to the points' d."""
    zb = E.zone_bins({"d": np.asarray(d)})
    lab = np.full(len(d), -1, dtype=np.int8)
    for k, z in enumerate(ZONES):
        lab[zb[z]] = k
    assert np.all(lab >= 0), "zone_bins left a point unassigned"
    return lab


# ============================================================================ run loading and checks
class CheckFailed(RuntimeError):
    """A README stop condition (atom order, sizes, physics, brute force). RuntimeError, not SystemExit, so that a
    multiprocessing worker reports it instead of dying silently."""


class RunCtx:
    """config, chemistry, types and geometry of one run; every fact the census needs is asserted here."""

    def __init__(self, chem, arm):
        self.chem, self.arm = chem, arm
        self.rdir = run_dir(chem, arm)
        cfg = json.loads((self.rdir / "config.json").read_text())
        self.cfg = cfg
        ph = cfg["physics"]
        self.N, self.L = int(cfg["N"]), float(cfg["L"])
        self.rcat, self.rreact, self.rc = float(ph["r_cat"]), float(ph["r_react"]), float(ph["r_c"])
        if not (ph["kappa0"] == KAPPA0 == DEFAULT_PHYSICS.kappa0 and ph["n_cat"] == DEFAULT_PHYSICS.n_cat
                and self.rcat == DEFAULT_PHYSICS.r_cat and self.rreact == DEFAULT_PHYSICS.r_react):
            raise CheckFailed(f"{self.rdir}: physics {ph} differs from the oracle defaults used for λ")
        if int(cfg["chemistry"]["seed"]) != chem or cfg.get("run_seed") != 1:
            raise CheckFailed(f"{self.rdir}: chemistry/run seed {cfg['chemistry']} {cfg.get('run_seed')}")
        self.chemistry = Chemistry.from_config(cfg["chemistry"])
        self.lam = np.ascontiguousarray(self.chemistry.lam, dtype=np.float64)
        self.K = self.chemistry.K
        self.valence = np.asarray(self.chemistry.valence, dtype=np.int64)
        self.vents = [[v["x"], v["y"]] for v in cfg["vents"]]
        if any(float(v["R"]) != X.R_V for v in cfg["vents"]):
            raise CheckFailed(f"{self.rdir}: vent radius ≠ {X.R_V}")
        self.cut = max(self.rc, self.rreact, self.rcat)
        self.types = np.fromfile(self.rdir / "final_state" / "types.i32", "<i4").astype(np.int64)

    # ------------------------------------------------------------------ checks (README "Atom order", R3)
    def static_checks(self):
        """Returns [(name, ok)]; prints nothing about the data."""
        out = []
        fs = self.rdir / "final_state"
        meta = json.loads((fs / "meta.json").read_text())
        out.append(("types.i32 has N entries", len(self.types) == self.N == int(meta["n"])))
        out.append(("types in [0, K) and counts = config type_counts",
                    bool(self.types.min() >= 0 and self.types.max() < self.K)
                    and np.bincount(self.types, minlength=self.K).tolist() == list(self.cfg["type_counts"])))
        st = pathlib.Path(self.cfg["state_dir"]) / "types.i32"
        t0 = np.fromfile(st, "<i4").astype(np.int64) if st.exists() else None
        out.append(("final types = start-state types (types constant per atom id)",
                    t0 is not None and np.array_equal(t0, self.types)))
        lm = np.asarray(meta["lam"], dtype=np.float64)
        out.append(("oracle λ table = final_state meta λ", lm.shape == self.lam.shape
                    and float(np.max(np.abs(lm - self.lam))) <= 1e-12))
        out.append(("oracle K, valence = meta", int(meta["k"]) == self.K
                    and list(meta["valence"]) == self.valence.tolist()))
        sp, sb = self.load_snapshot(FINAL_STEP, check=False)
        fpos = np.fromfile(fs / "pos.f64", "<f8").reshape(-1, 2)
        fb = np.fromfile(fs / "bonds.i32", "<i4").reshape(-1, 4)
        out.append(("final snapshot positions = final_state pos (same atom order)",
                    fpos.shape == sp.shape and np.array_equal(fpos.astype(np.float32).astype(np.float64), sp)))
        out.append(("final snapshot bonds = final_state bonds (same atom order)",
                    fb.shape == sb.shape and np.array_equal(fb, sb)))
        return out

    def load_snapshot(self, step, check=True):
        sd = self.rdir / "snapshots"
        pos = np.fromfile(sd / f"pos_{step}.f32", "<f4").astype(np.float64)
        bonds = np.fromfile(sd / f"bonds_{step}.i32", "<i4")
        if pos.size != 2 * self.N or bonds.size != 4 * self.N:
            raise CheckFailed(f"{self.rdir} step {step}: snapshot size ≠ N")
        pos, bonds = pos.reshape(-1, 2), bonds.reshape(-1, 4).astype(np.int64)
        if check:
            errs = snapshot_errors(pos, bonds, self.types, self.valence, self.L)
            if errs:
                raise CheckFailed(f"STOP (atom-order / snapshot check) {self.rdir} step {step}: {errs}")
        return pos, bonds


def snapshot_errors(pos, bonds, types, valence, L):
    """Per-snapshot consistency: positions in [0, L); bond ids in range, rows ascending (−1 padded), the bond table
    symmetric, no self bond, no atom above its type's valence (a misaligned type array fails this)."""
    errs = []
    if not (np.all(pos >= 0.0) and np.all(pos < L)):
        errs.append("position outside [0, L)")
    N = len(bonds)
    if not (np.all(bonds >= -1) and np.all(bonds < N)):
        errs.append("bond id out of range")
    i, k = np.nonzero(bonds >= 0)
    j = bonds[i, k]
    if np.any(i == j):
        errs.append("self bond")
    deg = (bonds >= 0).sum(1)
    if np.any(deg > valence[types]):
        errs.append("degree above valence")
    pad_ok = np.all((bonds >= 0) == (np.arange(4)[None, :] < deg[:, None]))
    if not pad_ok:
        errs.append("bond row not left-packed")
    a, b = np.minimum(i, j), np.maximum(i, j)
    key = a * N + b
    u, c = np.unique(key, return_counts=True)
    if np.any(c != 2):
        errs.append("bond table not symmetric")
    return errs


# ============================================================================ census of one run
def census_snapshot(ctx, step, cl=None):
    """Λ, d and bonded flag of every bonded and every candidate pair of one snapshot."""
    pos, bonds = ctx.load_snapshot(step)
    cl = cl or CellList(ctx.N, ctx.L, ctx.cut)
    cl.build(pos, ctx.L)
    bp = bonded_pairs(bonds)
    cp = candidate_pairs(pos, ctx.L, cl.nc, cl.cell_of, cl.cell_start, cl.cell_atoms, ctx.rreact)
    out = {}
    for name, pr in (("bonded", bp), ("candidate", cp)):
        lam, mid = lambda_pairs(pr, pos, ctx.types, ctx.lam, ctx.L, cl.nc, cl.cell_start, cl.cell_atoms, ctx.rcat)
        out[name] = (lam, vent_distance(mid, ctx.L, ctx.vents))
    return out


def summary(lam):
    """README "Measurements": p50, p90, p95, mean, fractions Λ ≥ 1, 2, κ0, 2κ0, 3κ0, number of instances."""
    n = int(len(lam))
    if n == 0:
        return {"n": 0, "p50": None, "p90": None, "p95": None, "mean": None,
                "frac_ge": {k: None for k in THRESHOLDS}, "max": None}
    q = np.percentile(lam, [50, 90, 95])
    return {"n": n, "p50": float(q[0]), "p90": float(q[1]), "p95": float(q[2]), "mean": float(lam.mean()),
            "frac_ge": {k: float((lam >= t).mean()) for k, t in THRESHOLDS.items()}, "max": float(lam.max())}


def census_run(args):
    """Full census of one (chemistry, arm); raises CheckFailed on any failed check (README stop rule)."""
    chem, arm = args
    t0 = time.time()
    ctx = RunCtx(chem, arm)
    chk = ctx.static_checks()
    bad = [n for n, ok in chk if not ok]
    if bad:
        raise CheckFailed(f"STOP (atom-order check) {ctx.rdir}: {bad}")
    acc = {c: ([], []) for c in PAIR_CLASSES}
    cl = CellList(ctx.N, ctx.L, ctx.cut)
    for s in SNAP_STEPS:
        o = census_snapshot(ctx, s, cl)
        for c in PAIR_CLASSES:
            acc[c][0].append(o[c][0])
            acc[c][1].append(o[c][1])
    res = {"chem": chem, "arm": arm, "rdir": str(ctx.rdir), "n_snapshots": len(SNAP_STEPS), "K": ctx.K,
           "checks_passed": [n for n, _ in chk] + ["per-snapshot bond/valence/size checks (100)"]}
    lam = {c: np.concatenate(acc[c][0]) for c in PAIR_CLASSES}
    d = {c: np.concatenate(acc[c][1]) for c in PAIR_CLASSES}
    res, hist2d = summarise_run(res, lam, d)
    res["seconds"] = round(time.time() - t0, 1)
    return res, hist2d


def lam_bins(lam):
    """Λ histogram bin: [k·0.1, (k+1)·0.1) with exact decimal edges (Λ = 3.0 falls in [3.0, 3.1)); last bin open."""
    return np.clip(np.searchsorted(LAM_EDGES, lam, side="right") - 1, 0, LAM_NB - 1)


def summarise_run(res, lam, d):
    """Per pair class: zone summaries, the far-zone Λ histogram, the (d, Λ) 2-D histogram and Λ against d."""
    hist2d = {}
    for c in PAIR_CLASSES:
        zl = zone_labels(d[c])
        res[c] = {z: summary(lam[c][zl == k]) for k, z in enumerate(ZONES)}
        lb = lam_bins(lam[c])
        res[c]["far_hist"] = np.bincount(lb[zl == 0], minlength=LAM_NB).tolist()
        rb = np.clip(np.floor((d[c] + X.R_E) / R_BIN).astype(np.int64), 0, R_NB - 1)   # rxn_hist rule floor(r/w)
        h2 = np.zeros((R_NB, LAM_NB), dtype=np.int64)
        np.add.at(h2, (rb, lb), 1)
        hist2d[c] = h2
        # Λ against d (descriptive): per d bin n, mean, p90
        prof = {"n": [], "mean": [], "p90": []}
        order = np.argsort(rb, kind="stable")
        rbs, ls = rb[order], lam[c][order]
        cuts = np.searchsorted(rbs, np.arange(R_NB + 1))
        for b in range(R_NB):
            v = ls[cuts[b]:cuts[b + 1]]
            prof["n"].append(int(len(v)))
            prof["mean"].append(float(v.mean()) if len(v) else None)
            prof["p90"].append(float(np.percentile(v, 90)) if len(v) else None)
        res[c]["vs_d"] = prof
    res["lam_hist_edges_lo"] = LAM_EDGES.tolist()
    return res, hist2d


# ============================================================================ pooling and the row
def pool_and_row(p90, n_far, weights, strata=None):
    """README "Outcome → action" with amendments R1, R2. p90, n_far: {chem: value}; weights: {chem: exp-012c weight}.
    P = lower weighted median (exp012c.wmedian_rows) over chemistries with n_far ≥ 100 (weights renormalised).
    Row 1 clause: no cluster chemistry (CLUSTER_CHEMS) with a defined p90 ≥ 2κ0. R1 excludes low-count chemistries
    "from P" only, so an excluded cluster chemistry with a defined p90 still counts here (literal reading); the row
    under the clause restricted to included chemistries is reported alongside."""
    chems = list(p90)
    use = {c: (n_far[c] >= MIN_FAR_PAIRS and p90[c] is not None and np.isfinite(p90[c])) for c in chems}
    inc = [c for c in chems if use[c]]
    out = {"included": inc, "excluded": [c for c in chems if not use[c]]}
    wsum = sum(weights[c] for c in inc)
    out["weights_renormalised"] = {str(c): weights[c] / wsum for c in inc} if inc else {}
    trig_all = [c for c in CLUSTER_CHEMS if c in p90 and p90[c] is not None and p90[c] >= CLUSTER_CLAUSE]
    trig_inc = [c for c in trig_all if use[c]]
    out["cluster_clause_triggered_by"] = trig_all
    out["cluster_clause_triggered_by_included_only"] = trig_inc
    if not inc:
        out.update({"P": None, "row": 3, "why": "no chemistry with ≥ 100 far-zone bonded instances (R1)"})
        return out
    vals = np.array([p90[c] for c in inc], float)
    wts = np.array([weights[c] for c in inc], float)
    P = float(E.wmedian_rows(vals[None, :], wts[None, :])[0])
    out["P"] = P
    if P <= P_LO and not trig_all:
        row = 1
    elif P >= P_HI:
        row = 2
    else:
        row = 3
    out["row"] = row
    out["row_if_clause_used_included_only"] = (1 if (P <= P_LO and not trig_inc) else 2 if P >= P_HI else 3)
    if strata is not None:
        out["stratum_median_p90"] = {}
        for s in sorted(set(strata.values())):
            v = [p90[c] for c in chems if strata[c] == s and p90[c] is not None and np.isfinite(p90[c])]
            out["stratum_median_p90"][s] = {"median": float(statistics.median(v)) if v else None, "n_chem": len(v)}
    return out


def bootstrap_P(p90, n_far, weights, nboot=N_BOOT, seed=BOOT_SEED):
    """Descriptive chemistry-level bootstrap of P: exp012c.two_level with one replicate per chemistry (unstratified
    resampling of chemistries with replacement, keeping their weights; excluded chemistries carry weight 0)."""
    chems = list(p90)
    pt = np.array([p90[c] if p90[c] is not None else np.nan for c in chems], float)
    use = np.array([n_far[c] >= MIN_FAR_PAIRS and np.isfinite(pt[k]) for k, c in enumerate(chems)])
    wt = np.array([weights[c] for c in chems], float)
    pt0 = np.where(use, pt, 0.0)
    rng = np.random.Generator(np.random.PCG64(seed))
    r = E.two_level(pt0, pt0[:, None], wt, use, rng, nboot=nboot, stat="median")
    lo, hi = r["ci95"]
    r["boundary_in_ci"] = {"k0": bool(lo <= P_LO <= hi), "2k0": bool(lo <= P_HI <= hi)}
    r["seed"], r["n_boot"] = f"PCG64({seed})", nboot
    return r


def weights_and_strata():
    sw = E.strata_and_weights(CHEMS)
    w, st = sw["weights"], sw["stratum"]
    ref = json.loads(EXP012C_RESULT.read_text())
    errs = []
    if {int(k): v for k, v in ref["weights"].items()} != {c: w[c] for c in CHEMS}:
        errs.append(f"weights {w} ≠ exp-012c result.json {ref['weights']}")
    if {int(k): v for k, v in ref["strata"].items()} != {c: st[c] for c in CHEMS}:
        errs.append("strata ≠ exp-012c result.json")
    if sorted(c for c in CHEMS if st[c].startswith("clusters")) != sorted(CLUSTER_CHEMS):
        errs.append("cluster chemistries ≠ README R1 list")
    if errs:
        raise SystemExit("; ".join(errs))
    return w, st


# ============================================================================ commands
def real_brute_check(chem=1015, arm="D", step=SNAP_STEPS[-1], n_cand=3000, seed=1):
    """README "Setup": cell-list Λ vs brute force on one real snapshot (every bonded pair and a random sample of
    candidate pairs). Returns the max |difference| and the instance count only."""
    ctx = RunCtx(chem, arm)
    pos, bonds = ctx.load_snapshot(step)
    cl = CellList(ctx.N, ctx.L, ctx.cut)
    cl.build(pos, ctx.L)
    bp = bonded_pairs(bonds)
    cp = candidate_pairs(pos, ctx.L, cl.nc, cl.cell_of, cl.cell_start, cl.cell_atoms, ctx.rreact)
    rng = np.random.default_rng(seed)
    cp = cp[rng.choice(len(cp), size=min(n_cand, len(cp)), replace=False)]
    pr = np.concatenate([bp, cp])
    lam_c, _ = lambda_pairs(pr, pos, ctx.types, ctx.lam, ctx.L, cl.nc, cl.cell_start, cl.cell_atoms, ctx.rcat)
    lam_b = brute_lambda(pr, pos, ctx.types, ctx.lam, ctx.L, ctx.rcat)
    return float(np.max(np.abs(lam_c - lam_b))), int(len(pr)), f"{ctx.rdir.name} step {step}"


def cmd_selftest():
    t_start = time.time()
    res = []

    def check(name, ok, info=""):
        res.append((name, bool(ok)))
        print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}", flush=True)

    # --- 1. synthetic hand-computed Λ (Track A-style explicit λ table; not a chemistry of the census)
    L = 10.0
    K = 3
    lam = np.zeros((K, K, K))
    vals = {(0, 0, 1): 0.5, (1, 0, 1): 1.25, (2, 0, 1): 2.0, (0, 1, 1): 0.75, (1, 1, 1): 0.1, (2, 1, 1): 0.3,
            (0, 0, 0): 7.0, (1, 0, 0): 7.0, (2, 0, 0): 7.0}
    for (c, a, b), v in vals.items():
        lam[c, a, b] = lam[c, b, a] = v
    #          x     y    type   role (pair A = atoms 0, 1: types 0, 1; midpoint (1.5, 1.0))
    atoms = [(1.0, 1.0, 0),      # 0  i of pair A (inside its own r_cat: must be excluded)
             (2.0, 1.0, 1),      # 1  j of pair A (excluded)
             (1.5, 2.9, 1),      # 2  r = 1.9 from m_A: + λ_1(0, 1) = 1.25
             (1.5, 3.1, 2),      # 3  r = 2.1: outside
             (9.6, 1.0, 2),      # 4  across x = 0: dx = −1.9: + λ_2(0, 1) = 2.0
             (1.5, 3.0, 2),      # 5  r = 2.0 exactly: outside (strict <)
             (1.5, 9.5, 0),      # 6  across y = 0: dy = −1.5: + λ_0(0, 1) = 0.5  (also near pair B)
             (9.5, 5.0, 1),      # 7  i of pair B (types 1, 1), across x: midpoint (0.0, 5.0)
             (0.5, 5.0, 1),      # 8  j of pair B
             (9.0, 5.5, 0),      # 9  r = √1.25 from m_B (dx = −1.0): + λ_0(1, 1) = 0.75
             (1.7, 5.0, 2),      # 10 r = 1.7: + λ_2(1, 1) = 0.3
             (0.0, 7.5, 1)]      # 11 r = 2.5: outside
    pos = np.array([[a[0], a[1]] for a in atoms])
    types = np.array([a[2] for a in atoms], dtype=np.int64)
    cl = CellList(len(pos), L, 2.0)
    cl.build(pos, L)
    pr = np.array([[0, 1], [7, 8]], dtype=np.int64)
    got, mid = lambda_pairs(pr, pos, types, lam, L, cl.nc, cl.cell_start, cl.cell_atoms, 2.0)
    want = np.array([1.25 + 2.0 + 0.5, 0.75 + 0.3])
    check("synthetic Λ = hand values (exclusion of i, j; strict r < r_cat; torus wrap in x and y)",
          np.allclose(got, want, rtol=0, atol=1e-12), f"{got.tolist()} vs {want.tolist()}")
    check("synthetic canonical midpoints (1.5, 1.0) and (0.0, 5.0) (wrapped)",
          np.allclose(mid, [[1.5, 1.0], [0.0, 5.0]], atol=1e-12), str(mid.tolist()))
    check("synthetic brute force = cell list", np.allclose(brute_lambda(pr, pos, types, lam, L, 2.0), got,
                                                           rtol=0, atol=1e-12))
    # λ table formula, §3.4: ψ_c − φ_a − φ_b = 0 → κ0, π/3 → κ0·2^-8, π/2 → ~0
    ph = np.array([0.1, 0.2])
    ps = np.array([0.3, 0.4 + np.pi / 3, 0.3 + np.pi / 2])
    _, _, lt = Chemistry.tables_from_traits(np.zeros(3), np.r_[ph, 0.0], ps)
    check("§3.4 λ formula: κ0, κ0/256, 0 at angle 0, π/3, π/2",
          abs(lt[0, 0, 1] - KAPPA0) < 1e-12 and abs(lt[1, 1, 1] - KAPPA0 / 256) < 1e-12 and lt[2, 0, 1] < 1e-60,
          f"{lt[0, 0, 1]:.6g} {lt[1, 1, 1]:.6g} {lt[2, 0, 1]:.3g}")
    # candidate pairs: strict r < r_react, i < j, against brute force on a random synthetic box
    rng = np.random.default_rng(7)
    Ls = 20.0
    ps2 = rng.uniform(0, Ls, size=(300, 2))
    ps2[1] = ps2[0] + [1.5, 0.0]                      # exactly r_react apart: not a candidate
    ps2[1] %= Ls
    cl2 = CellList(300, Ls, 2.0)
    cl2.build(ps2, Ls)
    cp = candidate_pairs(ps2, Ls, cl2.nc, cl2.cell_of, cl2.cell_start, cl2.cell_atoms, 1.5)
    dd = ps2[:, None, :] - ps2[None, :, :]
    dd = np.where(dd > Ls / 2, dd - Ls, np.where(dd < -Ls / 2, dd + Ls, dd))
    r2 = (dd ** 2).sum(2)
    ii, jj = np.nonzero((r2 < 1.5 ** 2) & (np.arange(300)[:, None] < np.arange(300)[None, :]))
    check("candidate pairs = brute-force i < j, r < r_react (strict)",
          sorted(map(tuple, cp.tolist())) == sorted(zip(ii.tolist(), jj.tolist())) and (0, 1) not in set(map(tuple, cp.tolist())))
    typs2 = rng.integers(0, 3, 300)
    lr = rng.uniform(0, 3, (3, 3, 3))
    lr = 0.5 * (lr + lr.transpose(0, 2, 1))
    a, b = lambda_pairs(cp, ps2, typs2, lr, Ls, cl2.nc, cl2.cell_start, cl2.cell_atoms, 2.0)
    check("random synthetic box: cell-list Λ = brute force (all candidate pairs)",
          float(np.max(np.abs(a - brute_lambda(cp, ps2, typs2, lr, Ls, 2.0)))) < 1e-12)
    bt = -np.ones((5, 4), dtype=np.int64)
    bt[0, :2] = [1, 3]
    bt[1, 0] = 0
    bt[3, 0] = 0
    bt[2, 0], bt[4, 0] = 4, 2
    check("bonded pairs from the bond table (i < j, each bond once)",
          sorted(map(tuple, bonded_pairs(bt).tolist())) == [(0, 1), (0, 3), (2, 4)])
    check("snapshot checks: clean table passes, asymmetric / over-valence tables fail",
          not snapshot_errors(np.zeros((5, 2)), bt, np.zeros(5, int), np.array([2]), 10.0)
          and snapshot_errors(np.zeros((5, 2)), np.where(bt == 0, -1, bt), np.zeros(5, int), np.array([2]), 10.0)
          and snapshot_errors(np.zeros((5, 2)), bt, np.zeros(5, int), np.array([1]), 10.0))

    # --- 2. zone = exp-012c's zone function
    Lr = X.box_L()
    vents = [[Lr / 4, Lr / 4], [3 * Lr / 4, Lr / 4], [Lr / 4, 3 * Lr / 4], [3 * Lr / 4, 3 * Lr / 4]]
    pts = rng.uniform(0, Lr, size=(4000, 2))
    pts[:4] = [[Lr / 4 + X.R_E, Lr / 4], [Lr / 4 + X.R_E + ELL_S, Lr / 4], [Lr / 4, Lr / 4], [0.0, 0.0]]
    d = vent_distance(pts, Lr, vents)
    n_, nb_, dm = E.molecules(pts, -np.ones((len(pts), 4), dtype=np.int64), Lr, vents)
    check("d = exp012c.molecules d (monomers at the midpoints)", np.allclose(d, dm, rtol=0, atol=1e-12))
    zl = zone_labels(d)
    zm = {"far": d >= ELL_S - 1e-9, "near": (d >= -1e-9) & (d < ELL_S - 1e-9), "vent": d < -1e-9}   # o2_snapshot
    check("zones = exp012c.zone_bins = exp012c.o2_snapshot masks (incl. d = 0 and d = ℓ_S)",
          all(np.array_equal(zl == k, zm[z]) for k, z in enumerate(ZONES)) and zl[0] == 1 and zl[1] == 0
          and zl[2] == 2, f"boundary labels {zl[:3].tolist()}")
    gd = E.Y.geometry()["d"]
    check("zone_labels on exp-012c's geometry bins = zone_bins", all(
        np.array_equal(np.where(zone_labels(gd) == k)[0], E.zone_bins({"d": gd})[z]) for k, z in enumerate(ZONES)))

    # --- 3. weights, weighted median, exclusion, row decision (synthetic p90 values)
    w, st = weights_and_strata()
    check("weights = exp-012c (gas 0.05, clusters 0.15), cluster set = README R1",
          all(abs(w[c] - (0.05 if st[c] == "gas" else 0.15)) < 1e-12 for c in CHEMS), str(w))
    gas = [c for c in CHEMS if st[c] == "gas"]
    clu = [c for c in CHEMS if c in CLUSTER_CHEMS]
    nf = {c: 1000 for c in CHEMS}

    def mk(gv, cv):
        p = {c: gv for c in gas}
        p.update({c: (cv[k] if isinstance(cv, (list, tuple)) else cv) for k, c in enumerate(clu)})
        return p
    r = pool_and_row(mk(10.0, [1, 2, 3, 4, 5, 5.5]), nf, w, st)
    check("lower weighted median: gas 10 (0.05 ×2), clusters 1..5, 5.5 (0.15 each) → 4 (cum 0.45 → 0.60)",
          r["P"] == 4.0 and r["row"] == 3, f"P {r['P']} row {r['row']}")
    r = pool_and_row({1109: 1.0, 1015: 5.0}, {1109: 100, 1015: 100}, {1109: 0.5, 1015: 0.5})
    check("lower weighted median at cumulative weight exactly ½ → the lower value", r["P"] == 1.0, str(r["P"]))
    cases = [
        ("all 2 → row 1", mk(2.0, 2.0), nf, 1),
        ("P = κ0 exactly, clusters < 2κ0 → row 1 (≤)", mk(3.0, 3.0), nf, 1),
        ("P = κ0 but one cluster chemistry p90 = 2κ0 exactly → row 3 (clause ≥)", mk(1.0, [3, 3, 3, 3, 3, 6.0]), nf, 3),
        ("P ≤ κ0, gas p90 ≥ 2κ0 → row 1 (clause is clusters only)", mk(9.0, 2.5), nf, 1),
        ("P = 2κ0 exactly → row 2 (≥)", mk(6.0, 6.0), nf, 2),
        ("P just below 2κ0 → row 3", mk(5.999, 5.999), nf, 3),
        ("P just above κ0 → row 3", mk(3.0001, 3.0001), nf, 3),
        ("P ≥ 2κ0 with cluster clause triggered → row 2", mk(8.0, 8.0), nf, 2),
    ]
    for name, p, n, want_row in cases:
        r = pool_and_row(p, n, w, st)
        check(f"row: {name}", r["row"] == want_row, f"P {r['P']} row {r['row']}")
    # exclusion and renormalisation (R1)
    p = mk(1.0, [2, 2, 2, 9, 9, 9])
    n = dict(nf)
    n[clu[0]] = n[clu[1]] = 99                          # excluded (< 100)
    n[clu[2]] = 100                                     # kept (≥ 100)
    r = pool_and_row(p, n, w, st)
    # kept: gas 1, 1 (0.05 each), clusters 2, 9, 9, 9 (0.15 each): total 0.70; cum 0.071, 0.143, 0.357, 0.571 → 9
    check("R1 exclusion: n = 99 excluded, n = 100 kept, weights renormalised; P = 9 (row 2)",
          r["P"] == 9.0 and r["row"] == 2 and sorted(r["excluded"]) == sorted(clu[:2]) and clu[2] in r["included"]
          and abs(sum(r["weights_renormalised"].values()) - 1) < 1e-12
          and abs(r["weights_renormalised"][str(clu[2])] - 0.15 / 0.70) < 1e-12, f"P {r['P']} {r['excluded']}")
    r0 = pool_and_row(p, nf, w, st)
    check("R1 exclusion matters: the same p90s with every chemistry kept give P = 2 (row 3)",
          r0["P"] == 2.0 and r0["row"] == 3, f"P {r0['P']} row {r0['row']}")
    p = mk(1.0, [2, 2, 2, 2, 2, 7])
    n = dict(nf)
    n[clu[5]] = 99
    r = pool_and_row(p, n, w, st)
    check("cluster clause per chemistry: an excluded cluster chemistry with p90 ≥ 2κ0 still blocks row 1 (P = 2 → "
          "row 3); the included-only reading (row 1) is reported alongside",
          r["P"] == 2.0 and r["row"] == 3 and r["row_if_clause_used_included_only"] == 1
          and r["cluster_clause_triggered_by"] == [clu[5]] and r["cluster_clause_triggered_by_included_only"] == [],
          f"P {r['P']} row {r['row']} trig {r['cluster_clause_triggered_by']}")
    r = pool_and_row(mk(1.0, [2, 2, 2, 2, 2, 7]), nf, w, st)
    check("cluster clause: one included cluster chemistry at p90 = 7 with P = 2 → row 3",
          r["row"] == 3 and r["row_if_clause_used_included_only"] == 3, f"row {r['row']}")
    r = pool_and_row(mk(1.0, 1.0), {c: 50 for c in CHEMS}, w, st)
    check("R1: no chemistry with ≥ 100 instances → P None, row 3", r["P"] is None and r["row"] == 3)
    r = pool_and_row(mk(1.0, [1, 1, 1, 1, 1, None]), {c: (0 if c == clu[5] else 500) for c in CHEMS}, w, st)
    check("a chemistry with no far-zone bonded pair (p90 undefined) is excluded and cannot trigger the clause",
          r["row"] == 1 and clu[5] in r["excluded"], f"row {r['row']}")
    b = bootstrap_P(mk(2.0, [1, 2, 3, 4, 5, 6]), nf, w, nboot=2000)
    check("bootstrap: point = P, CI ordered, boundary flags", b["point"] == pool_and_row(
        mk(2.0, [1, 2, 3, 4, 5, 6]), nf, w)["P"] and b["ci95"][0] <= b["point"] <= b["ci95"][1],
          f"{b['point']} {b['ci95']} {b['boundary_in_ci']}")
    s = summary(np.array([0.0, 1.0, 2.0, 3.0, 6.0, 9.0, 10.0, 0.5, 0.5, 0.5]))
    check("summary: fractions use ≥ (Λ = κ0, 2κ0, 3κ0 count), numpy linear p90",
          s["frac_ge"]["k0"] == 0.4 and s["frac_ge"]["2k0"] == 0.3 and s["frac_ge"]["3k0"] == 0.2
          and abs(s["p90"] - 9.1) < 1e-12, f"{s['frac_ge']} {s['p90']}")

    check("Λ histogram bins: exact decimal edges (3.0 → [3.0, 3.1), 2.9999 → [2.9, 3.0), ≥ 30 → last)",
          lam_bins(np.array([3.0, 2.9999, 0.0, 30.0, 99.0, 6.0])).tolist() == [30, 29, 0, 300, 300, 60])

    # --- 3b. assembly of result.json and media on synthetic censuses (no real data; written to a temp dir)
    import tempfile
    outs = []
    for k, c in enumerate(CHEMS):
        for arm in ARMS:
            g = np.random.default_rng(1000 + k)
            lam_s = {cl_: g.gamma(2.0, 0.5 + 0.4 * k, 20000 if cl_ == "bonded" else 9000) for cl_ in PAIR_CLASSES}
            d_s = {cl_: g.uniform(-X.R_E, 45.0, len(lam_s[cl_])) for cl_ in PAIR_CLASSES}
            outs.append(summarise_run({"chem": c, "arm": arm}, lam_s, d_s))
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="exp012d-selftest-"))
    doc, h2 = assemble(outs, w, st, {"synthetic": True})
    write_outputs(doc, h2, tmp, time.time())
    back = json.loads((tmp / "result.json").read_text())
    p90s = {c: back["per_chem"][str(c)]["D"]["bonded"]["far"]["p90"] for c in CHEMS}
    ns = {c: back["per_chem"][str(c)]["D"]["bonded"]["far"]["n"] for c in CHEMS}
    ref = pool_and_row(p90s, ns, w, st)
    check("synthetic assembly: result.json row/P = pool_and_row of its own per-chemistry far p90s; media written; "
          "far histogram sums to the far n; 2-D histogram sums to all instances",
          back["decision"]["row"] == ref["row"] and back["decision"]["P"] == ref["P"]
          and (tmp / "media" / "lambda_hist_far.png").exists() and (tmp / "media" / "lambda_vs_d.png").exists()
          and all(sum(back["per_chem"][str(c)]["D"]["bonded"]["far_hist"]) == ns[c] for c in CHEMS)
          and int(h2[f"c{CHEMS[0]}_D_candidate"].sum()) == 9000,
          f"synthetic row {back['decision']['row']} P {back['decision']['P']:.3f}; {tmp}")

    # --- 4. real data: atom order and brute force (prints PASS/FAIL and the max |difference| only)
    for chem in CHEMS:
        for arm in ARMS:
            ctx = RunCtx(chem, arm)
            chk = ctx.static_checks()
            bad = [nm for nm, ok in chk if not ok]
            errs = []
            for s_ in (SNAP_STEPS[0], SNAP_STEPS[len(SNAP_STEPS) // 2], SNAP_STEPS[-1]):
                pos_, bonds_ = ctx.load_snapshot(s_, check=False)
                errs += snapshot_errors(pos_, bonds_, ctx.types, ctx.valence, ctx.L)
            have = all((ctx.rdir / "snapshots" / f"{k}_{s_}.{e}").exists() for s_ in SNAP_STEPS
                       for k, e in (("pos", "f32"), ("bonds", "i32")))
            check(f"atom order / sizes / λ table: {ctx.rdir.name} ({len(chk)} static checks, 3 snapshots, "
                  f"100 snapshot files present)", not bad and not errs and have, f"{bad} {errs}" if bad or errs else "")
    md, npairs, where = real_brute_check()
    check(f"real snapshot ({where}): cell-list Λ = brute force to 1e-9 (all bonded pairs + 3000 candidate pairs)",
          md <= 1e-9, f"max |Δ| = {md:.3e}")
    print(f"selftest: {sum(ok for _, ok in res)}/{len(res)} passed in {time.time() - t_start:.1f} s", flush=True)
    return all(ok for _, ok in res)


def cmd_timing(chem=1015, arm="D"):
    """Census path (checks, cell list, both pair classes, Λ, d) on one snapshot; prints the time only."""
    ctx = RunCtx(chem, arm)
    census_snapshot(ctx, SNAP_STEPS[0])                 # numba compile / cache load
    t0 = time.time()
    ctx.static_checks()
    t1 = time.time()
    census_snapshot(ctx, SNAP_STEPS[1])
    t2 = time.time()
    per = t2 - t1
    print(f"{ctx.rdir.name}: static checks {t1 - t0:.2f} s, one snapshot {per:.3f} s → one run ≈ "
          f"{t1 - t0 + 100 * per:.1f} s + summaries; 16 runs on 4 processes ≈ {4 * (t1 - t0 + 100 * per):.0f} s")


def cmd_analyze(jobs=4, out_dir=None):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir) if out_dir else EXP_DIR
    w, st = weights_and_strata()
    # gate (README "Pilot and stopping rule"): brute force on one snapshot first
    md, npairs, where = real_brute_check()
    if md > 1e-9:
        raise SystemExit(f"STOP: brute-force check failed ({where}): max |Δ| = {md:.3e}")
    print(f"brute-force check passed ({where}, max |Δ| {md:.2e})", flush=True)
    tasks = [(c, a) for c in CHEMS for a in ARMS]
    try:
        with mp.get_context("spawn").Pool(min(jobs, 4)) as pool:
            outs = pool.map(census_run, tasks)
    except CheckFailed as e:
        raise SystemExit(f"STOP: {e}")
    doc, h2 = assemble(outs, w, st, {"where": where, "n_pairs": npairs, "max_abs_diff": md, "tol": 1e-9})
    write_outputs(doc, h2, out_dir, t0)


def assemble(outs, w, st, brute):
    """result.json document from the per-run censuses (README "Measurements", "Outcome → action", R1–R4)."""
    per, h2 = {}, {}
    for (res, hist2d) in outs:
        per.setdefault(str(res["chem"]), {})[res["arm"]] = res
        for c in PAIR_CLASSES:
            h2[f"c{res['chem']}_{res['arm']}_{c}"] = hist2d[c]
    pooled = {}
    for arm in ARMS:
        pooled[arm] = {}
        for cls in PAIR_CLASSES:
            p90 = {c: per[str(c)][arm][cls]["far"]["p90"] for c in CHEMS}
            n = {c: per[str(c)][arm][cls]["far"]["n"] for c in CHEMS}
            r = pool_and_row(p90, n, w, st)
            r["bootstrap"] = bootstrap_P(p90, n, w) if r["P"] is not None else None
            r["p90"] = {str(c): p90[c] for c in CHEMS}
            r["n_far"] = {str(c): n[c] for c in CHEMS}
            for k in ("k0", "2k0"):
                fr = {c: per[str(c)][arm][cls]["far"]["frac_ge"][k] for c in CHEMS}
                inc = r["included"]
                r[f"frac_ge_{k}"] = {str(c): fr[c] for c in CHEMS}
                r[f"frac_ge_{k}_wmedian"] = (float(E.wmedian_rows(np.array([[fr[c] for c in inc]]),
                                                                  np.array([[w[c] for c in inc]]))[0]) if inc else None)
            pooled[arm][cls] = r
    dec = pooled[ROW_ARM]["bonded"]
    cand = pooled[ROW_ARM]["candidate"]
    bs = dec["bootstrap"]
    doc = {
        "id": "exp-012d", "analysis_git_commit": X.git_commit(), "prereg_commits": ["cd9106d", "1ae16d2"],
        "chemistries": list(CHEMS), "arms": list(ARMS), "weights": {str(c): w[c] for c in CHEMS},
        "strata": {str(c): st[c] for c in CHEMS}, "cluster_chemistries": list(CLUSTER_CHEMS),
        "constants": {"kappa0": KAPPA0, "thresholds": THRESHOLDS, "ELL_S": ELL_S, "R_E": X.R_E,
                      "MIN_FAR_PAIRS": MIN_FAR_PAIRS, "N_BOOT": N_BOOT, "BOOT_SEED": BOOT_SEED,
                      "snapshot_steps": [SNAP_STEPS[0], SNAP_STEPS[-1], len(SNAP_STEPS)],
                      "lam_hist": {"bin": LAM_BIN, "nbins": LAM_NB, "last_open": True},
                      "d_bins": {"r_bin": R_BIN, "nbins": R_NB, "d = r - R_E": True, "last_open": True},
                      "quantiles": "numpy percentile, linear interpolation, over all (pair, snapshot) instances"},
        "brute_force_check": brute,
        "decision": {"row": dec["row"], "action": ROWS[dec["row"]], "P": dec["P"], "arm": ROW_ARM,
                     "P_bootstrap_ci95": bs["ci95"] if bs else None,
                     "boundary_in_ci": bs["boundary_in_ci"] if bs else None,
                     "cluster_clause_triggered_by": dec["cluster_clause_triggered_by"],
                     "row_if_clause_used_included_only": dec.get("row_if_clause_used_included_only"),
                     "excluded": dec["excluded"],
                     "stratum_median_p90": dec.get("stratum_median_p90"),
                     "R4_candidate_row": cand["row"], "R4_candidate_P": cand["P"],
                     "R4_rows_differ": bool(cand["row"] != dec["row"]),
                     "R4_candidate_frac_ge": {k: cand[f"frac_ge_{k}"] for k in ("k0", "2k0")},
                     "D0_descriptive_P": pooled["D0"]["bonded"]["P"]},
        "pooled": pooled,
        "per_chem": per,
        "seconds": None,
    }
    return doc, h2


def write_outputs(doc, h2, out_dir, t0):
    out_dir.mkdir(parents=True, exist_ok=True)
    media = out_dir / "media"
    media.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(media / "lambda_vs_d_hist2d.npz", **h2, r_edges=np.arange(R_NB + 1) * R_BIN,
                        lam_edges_lo=LAM_EDGES)
    plots(doc, media)
    doc["seconds"] = round(time.time() - t0, 1)
    (out_dir / "result.json").write_text(json.dumps(doc, indent=1, default=float))
    print(f"wrote {out_dir / 'result.json'} and {media} in {doc['seconds']} s", flush=True)


def plots(doc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    edges = np.arange(LAM_NB + 1) * LAM_BIN
    fig, axs = plt.subplots(2, 4, figsize=(13, 6), sharex=True)
    for ax, c in zip(axs.flat, CHEMS):
        for arm, ls in (("D", "-"), ("D0", "--")):
            for cls, col in (("bonded", "k"), ("candidate", "tab:blue")):
                h = np.array(doc["per_chem"][str(c)][arm][cls]["far_hist"], float)
                if h.sum() > 0:
                    ax.stairs(h / h.sum() / LAM_BIN, edges, color=col, ls=ls, lw=0.9, label=f"{cls} {arm}")
        for t in (KAPPA0, 2 * KAPPA0):
            ax.axvline(t, color="0.6", lw=0.7)
        ax.set_yscale("log")
        ax.set_xlim(0, 15)
        ax.set_title(f"c{c} ({doc['strata'][str(c)]})", fontsize=9)
    for ax in axs[1]:
        ax.set_xlabel("Λ (far zone; last bin ≥ 30)")
    for ax in axs[:, 0]:
        ax.set_ylabel("density")
    axs[0, 0].legend(fontsize=6)
    fig.suptitle("exp-012d: Λ at far-zone pairs (grey lines: κ0, 2κ0)", fontsize=10)
    fig.tight_layout()
    fig.savefig(media / "lambda_hist_far.png", dpi=120)
    plt.close(fig)
    d = (np.arange(R_NB) + 0.5) * R_BIN - X.R_E
    fig, axs = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
    for ax, stat in zip(axs, ("mean", "p90")):
        for c in CHEMS:
            prof = doc["per_chem"][str(c)]["D"]["bonded"]["vs_d"]
            y = np.array([np.nan if v is None or n < 50 else v for v, n in zip(prof[stat], prof["n"])], float)
            ax.plot(d, y, lw=0.9, ls="--" if doc["strata"][str(c)] == "gas" else "-", label=f"c{c}")
        ax.axvline(0.0, color="0.6", lw=0.7)
        ax.axvline(ELL_S, color="0.6", lw=0.7, ls="--")
        for t in (KAPPA0, 2 * KAPPA0):
            ax.axhline(t, color="0.8", lw=0.7)
        ax.set_xlabel("d = distance to the nearest vent edge (σ); bins with ≥ 50 instances")
        ax.set_title(f"{stat} of Λ at bonded pairs (D)", fontsize=9)
    axs[0].set_ylabel("Λ")
    axs[1].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(media / "lambda_vs_d.png", dpi=120)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selftest")
    sub.add_parser("timing")
    p = sub.add_parser("analyze")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "selftest":
        sys.exit(0 if cmd_selftest() else 1)
    elif a.cmd == "timing":
        cmd_timing()
    elif a.cmd == "analyze":
        cmd_analyze(a.jobs, a.out)


if __name__ == "__main__":
    main()
