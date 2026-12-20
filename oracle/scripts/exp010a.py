"""exp-010a "drive reach": reanalysis of exp-003's saved final states, as preregistered in
lab/experiments/exp-010a-drive-reach/README.md. READ-ONLY on runs/ (project law 6); writes only
lab/experiments/exp-010a-drive-reach/{result.json,media/} (or --out).

    python scripts/exp010a.py analyze                       # all 120 pairs → result.json + media/
    python scripts/exp010a.py analyze --diagnostics-only    # pilot: coverage and atom counts only, no profiles
    python scripts/exp010a.py analyze --seeds 1001-1012 --out "$TMPDIR/x"
    python scripts/exp010a.py selftest [--out DIR]          # synthetic D/E pairs with a known injected reach

Data per chemistry c (seeds 1001–1120): runs/exp-003-c<c>-D (4 vents T_v = 3, R_v = 8) and its equilibrium
twin runs/exp-003-c<c>-E (same vents with T_v = 1, i.e. uniform T = 1), same initial state and run seed,
final snapshot at step 700,000 (700 τ): final_state/{pos.f64, bonds.i32, types.i32, meta.json}.

Method (README "Measurements"):
  per-atom observables O1 saturation k/v, O2 mean bond energy B of the atom's bonds (+ secondary O3, O4),
  density-standardised against the E twin at the same (type, local-count cell), binned by distance to the
  nearest vent (torus), driven minus twin, cross-fit sign alignment between the two vent rows, pooled over
  chemistries with a chemistry-level bootstrap; 1/e-reach bounds ℓ_lo, ℓ_hi beyond the T = T0 boundary
  (r = 1.2 R_v); sham-vent null; prior subgroups; per-chemistry band test calibrated on sham vents.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import subprocess
import sys
import tempfile
import time

HERE = pathlib.Path(__file__).resolve().parent
ORACLE = HERE.parent
REPO = ORACLE.parent
sys.path.insert(0, str(ORACLE))
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

import numpy as np  # noqa: E402

from ark_oracle.observe import components  # noqa: E402
from ark_oracle.reach import (atom_observables, binned_sums, local_count, nearest_centre,  # noqa: E402
                              standardise)

EXP_DIR = REPO / "lab" / "experiments" / "exp-010a-drive-reach"
RUNS = REPO / "runs"
EXP003_RESULT = REPO / "lab" / "experiments" / "exp-003-chemistry-map-pilot" / "result.json"
SEEDS = tuple(range(1001, 1121))

# ---- preregistered constants (README "Measurements" / "Pass / fail thresholds"); do not change after results
VENT_Q = (0.0, 0.4, 0.8, 1.0, 1.2)            # vent bins in units of R_v: core 0–0.8 (s = 1), ramp 0.8–1.2
D_EDGES = (0.0, 1.0, 2.0, 3.5, 5.0, 7.0, 9.0, 12.0, 15.0, 20.0, 25.0, 30.0)  # beyond the T = T0 boundary, σ
RADII = (3.0, 2.0, 5.0)                         # local-density radius r_ρ: primary 3σ, sensitivity 2σ, 5σ
VARIANTS = ("r3", "r2", "r5", "type_only")      # type_only = no density standardisation (comparison only)
PRIMARY = "r3"
OBS = ("sat", "meanB", "endo", "logsize")       # O1, O2 primary; O3, O4 secondary
PRIMARY_OBS = ("sat", "meanB")
MIN_CELL = 20                                   # reference atoms per (type, density) cell
SUPPORT_Q = (0.01, 0.99)                        # density support: E quantiles per type
MIN_BIN_ATOMS = 5                               # per (chemistry, vent row, bin) for a bin mean
ELL_SHORT = 3.5                                 # σ beyond the vent edge
ELL_LONG = 7.0
INV_E = math.exp(-1.0)
SIGN_D = (0.0, 3.5)                             # cross-fit sign region (d, σ)
BAND_D = (3.5, 9.0)                             # per-chemistry reach band (d, σ)
FAR_D = 30.0                                    # far field d ≥ 30σ
SHAM_FLAT_D = (3.5, 15.0)                       # sham contrast: r_sham < edge+1 vs this band
COVERAGE_MIN = 0.90                             # G2, beyond-edge support coverage
CORE_ID_MIN = 0.50                              # A_core identifiable if in-vent support coverage ≥ this
N_SUBGROUPS = 17
ALPHA_SUB = 0.05 / N_SUBGROUPS
MINORITY_K = 12                                 # chemistries with Holm-significant band reach
BOOT = 10000
BOOT_SEED = 10101


# ----------------------------------------------------------------------------- loading (read-only)
def load_run(runs, run_id):
    d = runs / run_id
    cfg = json.loads((d / "config.json").read_text())
    fs = d / "final_state"
    meta = json.loads((fs / "meta.json").read_text())
    N = int(meta["n"])
    pos = np.fromfile(fs / "pos.f64", dtype="<f8").reshape(N, 2)
    types = np.fromfile(fs / "types.i32", dtype="<i4").astype(np.int64)
    bonds = np.fromfile(fs / "bonds.i32", dtype="<i4").reshape(N, 4).astype(np.int64)
    return cfg, meta, pos, types, bonds


def check_pair(cD, mD, tD, bD, cE, mE, tE, bE):
    assert np.array_equal(tD, tE), "D and E types differ"
    assert abs(cD["L"] - cE["L"]) < 1e-9 and cD["N"] == cE["N"]
    vD, vE = cD["vents"], cE["vents"]
    assert len(vD) == len(vE) == 4
    for a, b in zip(vD, vE):
        assert abs(a["x"] - b["x"]) < 1e-9 and abs(a["y"] - b["y"]) < 1e-9 and a["R"] == b["R"]
        assert b["T"] == 1.0, "E twin must be uniform T = T0"
    assert len({(v["R"], v["T"]) for v in vD}) == 1
    for b, m in ((bD, mD), (bE, mE)):
        k = (b >= 0).sum(axis=1)
        assert np.all(k <= np.asarray(m["valence"])[tD]), "degree exceeds valence"
        i, s = np.nonzero(b >= 0)
        j = b[i, s]
        assert np.all((b[j] == i[:, None]).any(axis=1)), "bond table not symmetric"


# ----------------------------------------------------------------------------- geometry
def bin_edges_r(R):
    r_edge = VENT_Q[-1] * R
    return np.array([q * R for q in VENT_Q] + [r_edge + d for d in D_EDGES[1:]] + [np.inf]), r_edge


def regions(R):
    """Bin index sets. Vent bins 0..3 (r < 1.2 R); beyond-edge bin j ≥ 4 covers d ∈ [D_EDGES[j-4], D_EDGES[j-3])."""
    nv = len(VENT_Q) - 1
    d_lo = list(D_EDGES)
    d_hi = list(D_EDGES[1:]) + [np.inf]
    beyond = list(range(nv, nv + len(d_lo)))

    def sel(a, b):
        return [nv + k for k in range(len(d_lo)) if d_lo[k] >= a - 1e-9 and d_hi[k] <= b + 1e-9]
    return {
        "vent": list(range(nv)),
        "edge": [nv],
        "sign": sel(*SIGN_D),
        "band": sel(*BAND_D),
        "far": [nv + len(d_lo) - 1],
        "reach": [j for j in beyond[1:] if d_hi[j - nv] <= FAR_D + 1e-9],
        "sham_core": list(range(nv)) + [nv],
        "sham_flat": sel(*SHAM_FLAT_D),
        "beyond": beyond,
        "d_lo": d_lo, "d_hi": d_hi, "nv": nv,
    }


def vent_centres(cfg):
    return np.array([[v["x"], v["y"]] for v in cfg["vents"]], dtype=np.float64)


def sham_centres(cfg):
    L = cfg["L"]
    c = vent_centres(cfg) + 0.25 * L
    return c - L * np.floor(c / L)  # the four points farthest from every real vent


# ----------------------------------------------------------------------------- per chemistry
def chem_traits(meta, sat_E):
    K = int(meta["k"])
    x = np.asarray(meta["type_counts"], dtype=np.float64)
    x = x / x.sum()
    B = np.asarray(meta["b"], dtype=np.float64)
    lam = np.asarray(meta["lam"], dtype=np.float64)
    val = np.asarray(meta["valence"], dtype=np.float64)
    xx = np.outer(x, x)
    return {
        "K": K,
        "mean_valence": float((x * val).sum()),
        "mean_B": float((xx * B).sum()),
        "endergonic_frac": float((xx * (B > 0)).sum()),
        "catalytic_capacity": float(np.einsum("c,a,b,cab->", x, x, x, lam)),
        "E_saturation": float(np.nanmean(sat_E)),
    }


def observables(meta, types, bonds):
    o = atom_observables(types, bonds, meta["valence"], meta["b"])
    comp = components(np.ascontiguousarray(bonds))
    size = np.bincount(comp, minlength=types.size)[comp]
    o["logsize"] = np.log2(size.astype(np.float64))
    return o


def process_chem(runs, seed):
    cD, mD, pD, tD, bD = load_run(runs, f"exp-003-c{seed}-D")
    cE, mE, pE, tE, bE = load_run(runs, f"exp-003-c{seed}-E")
    check_pair(cD, mD, tD, bD, cE, mE, tE, bE)
    L = float(cD["L"])
    K = int(mD["k"])
    R = float(cD["vents"][0]["R"])
    edges, r_edge = bin_edges_r(R)
    nb = edges.size - 1
    oD, oE = observables(mD, tD, bD), observables(mE, tE, bE)
    out = {"seed": seed, "L": L, "R": R, "T_v": float(cD["vents"][0]["T"]), "r_edge": r_edge,
           "git_commit_runs": cD.get("git_commit"), "spec_version": cD.get("spec_version"),
           "traits": chem_traits(mD, oE["sat"])}
    geo = {}
    for name, cen in (("real", vent_centres(cD)), ("sham", sham_centres(cD))):
        rD, iD = nearest_centre(pD, cen, L)
        rE, iE = nearest_centre(pE, cen, L)
        geo[name] = (np.searchsorted(edges, rD, side="right") - 1, iD // 2,
                     np.searchsorted(edges, rE, side="right") - 1, iE // 2)
    counts = {}
    for rad in RADII:
        counts[rad] = (local_count(pD, L, rad), local_count(pE, L, rad))
    # density profile (all atoms): counts per (row, bin)
    bD_, hD, bE_, hE = geo["real"]
    out["n_atoms"] = {"D": binned_sums(np.ones(tD.size), bD_, hD, nb, 2)[0],
                      "E": binned_sums(np.ones(tE.size), bE_, hE, nb, 2)[0]}
    sums = {}
    cover = {}
    for var in VARIANTS:
        if var == "type_only":
            nD = np.zeros(tD.size, dtype=np.int64)
            nE = np.zeros(tE.size, dtype=np.int64)
        else:
            nD, nE = counts[float(var[1:])]
        for ob in OBS:
            rD_, rE_, supD = standardise(oE[ob], tE, nE, oD[ob], tD, nD, K, MIN_CELL)
            if var != "type_only":
                supE = np.zeros(tE.size, dtype=bool)
                supD = np.zeros(tD.size, dtype=bool)
                ok = ~np.isnan(oE[ob])
                for ty in range(K):
                    m = (tE == ty) & ok
                    if m.sum() < 5:
                        continue
                    lo, hi = np.quantile(nE[m], SUPPORT_Q)
                    supE |= (tE == ty) & (nE >= lo) & (nE <= hi)
                    supD |= (tD == ty) & (nD >= lo) & (nD <= hi)
                validD = ~np.isnan(oD[ob])
                cover[(var, ob)] = binned_sums(np.where(validD & supD, 1.0, 0.0), geo["real"][0],
                                               geo["real"][1], nb, 2)[1].sum(axis=0), \
                    binned_sums(np.where(validD, 1.0, 0.0), geo["real"][0], geo["real"][1], nb, 2)[1].sum(axis=0)
                rD_ = np.where(supD, rD_, np.nan)
                rE_ = np.where(supE, rE_, np.nan)
            for gname, (gbD, ghD, gbE, ghE) in geo.items():
                sums[(var, ob, gname, "D")] = np.stack(binned_sums(rD_, gbD, ghD, nb, 2))
                sums[(var, ob, gname, "E")] = np.stack(binned_sums(rE_, gbE, ghE, nb, 2))
    out["sums"] = sums
    out["cover"] = cover
    out["nbins"] = nb
    out["edges"] = edges
    return out


# ----------------------------------------------------------------------------- statistics
def _mean_var(s, region=None):
    """s: (3, 2, nb) = cnt, s1, s2 per (row, bin). Per (row, bin) or pooled over a region of bins."""
    cnt, s1, s2 = s
    if region is not None:
        cnt, s1, s2 = cnt[:, region].sum(1), s1[:, region].sum(1), s2[:, region].sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = np.where(cnt >= MIN_BIN_ATOMS, s1 / cnt, np.nan)
        v = np.where(cnt >= MIN_BIN_ATOMS, np.maximum(s2 / cnt - (s1 / cnt) ** 2, 0.0) / np.maximum(cnt - 1, 1), np.nan)
    return m, v  # mean and squared SE


def chem_stats(ch, var, ob, gname, reg):
    """Per-chemistry aligned profile and region statistics for one (variant, observable, geometry)."""
    sD, sE = ch["sums"][(var, ob, gname, "D")], ch["sums"][(var, ob, gname, "E")]
    mD, vD = _mean_var(sD)
    mE, vE = _mean_var(sE)
    delta = mD - mE                                   # (2 rows, nb)

    def region(rg):
        a, va = _mean_var(sD, rg)
        b, vb = _mean_var(sE, rg)
        return a - b, va + vb                         # (2,), (2,)

    dsign, _ = region(reg["sign"])
    dvent, _ = region(reg["vent"])
    sg_e = np.sign(dsign)                             # row sign from the edge region
    sg_v = np.sign(dvent)

    def align(x, sg):                                 # cross-fit: row 0 aligned by row 1's sign and vice versa
        x = np.asarray(x, dtype=np.float64)
        t0 = sg[1] * x[0] if sg[1] != 0 else np.full_like(x[0], np.nan)
        t1 = sg[0] * x[1] if sg[0] != 0 else np.full_like(x[1], np.nan)
        return np.nanmean(np.stack([t0, t1]), axis=0)

    with np.errstate(invalid="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            prof = align(delta, sg_e)                 # (nb,)
            a_core = align(dvent, sg_v)
            dband, vband = region(reg["band"])
            num = align(dband, sg_e)
            terms_ok = np.isfinite(dband * sg_e[::-1]) & (sg_e[::-1] != 0) & np.isfinite(vband)
            nt = int(terms_ok.sum())
            se = math.sqrt(float(vband[terms_ok].sum())) / nt if nt else np.nan
            z = float(num / se) if nt and se > 0 and np.isfinite(num) else np.nan
            dsc, _ = region(reg["sham_core"])
            dsf, _ = region(reg["sham_flat"])
            sham_contrast = align(dsc - dsf, sg_e)
            # unaligned (raw-signed) profile, both rows pooled
            cnt = sD[0].sum(0), sE[0].sum(0)
            with np.errstate(invalid="ignore", divide="ignore"):
                raw = np.where((cnt[0] >= MIN_BIN_ATOMS) & (cnt[1] >= MIN_BIN_ATOMS),
                               sD[1].sum(0) / cnt[0] - sE[1].sum(0) / cnt[1], np.nan)
    return {"prof": prof, "a_core": a_core, "band_z": z, "sham_contrast": sham_contrast, "raw": raw}


class Boot:
    """Chemistry-level bootstrap: resample chemistries with replacement, pooled = mean over present values."""

    def __init__(self, n, B, seed):
        rng = np.random.default_rng(seed)
        self.W = np.zeros((B, n))
        idx = rng.integers(0, n, size=(B, n))
        for b in range(B):
            self.W[b] = np.bincount(idx[b], minlength=n)

    def pooled(self, X, sub=None):
        """X: (n,) or (n, k). Returns point estimate and bootstrap replicates (B,) or (B, k)."""
        X = np.asarray(X, dtype=np.float64)
        W = self.W if sub is None else self.W_sub(sub)
        Xs = X if sub is None else X[sub]
        ok = np.isfinite(Xs)
        Xf = np.where(ok, Xs, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            point = Xf.sum(0) / ok.sum(0)
            reps = (W @ Xf) / (W @ ok.astype(np.float64))
        return point, reps

    def W_sub(self, sub):
        key = tuple(sub)
        if not hasattr(self, "_cache"):
            self._cache = {}
        if key not in self._cache:
            n = len(sub)
            rng = np.random.default_rng(BOOT_SEED + n + 7919 * int(np.sum(np.asarray(sub) * 31) % 100003))
            idx = rng.integers(0, n, size=(self.W.shape[0], n))
            W = np.zeros((self.W.shape[0], n))
            for b in range(W.shape[0]):
                W[b] = np.bincount(idx[b], minlength=n)
            self._cache[key] = W
        return self._cache[key]


def pct(reps, q):
    import warnings
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanpercentile(reps, q, axis=0)


def reach_bounds(prof, a_edge, boot, reg, sub=None, alpha=0.05):
    """1/e-reach bounds (README): ρ(d) = pooled aligned Δ(d) / pooled aligned Δ(edge bin d ∈ [0, 1))."""
    pe, re_ = boot.pooled(a_edge, sub)
    pp, rp = boot.pooled(prof, sub)
    lo_q, hi_q = 100 * alpha / 2, 100 * (1 - alpha / 2)
    if sub is not None:                       # subgroups: one-sided Bonferroni level
        lo_q, hi_q = 100 * alpha, 100 * (1 - alpha)
    edge_lo, edge_hi = pct(re_, lo_q), pct(re_, hi_q)
    with np.errstate(invalid="ignore", divide="ignore"):
        rho_reps = rp / re_[:, None]
        rho = pp / pe
    rho_lo, rho_hi = pct(rho_reps, lo_q), pct(rho_reps, hi_q)
    p_lo, p_hi = pct(rp, lo_q), pct(rp, hi_q)
    d_lo, d_hi, nv = reg["d_lo"], reg["d_hi"], reg["nv"]
    edge_sig = bool(np.isfinite(edge_lo) and edge_lo > 0)
    reach = reg["reach"]
    outer_signal = bool(any(np.isfinite(p_lo[j]) and p_lo[j] > 0 for j in reach))
    flag = None
    if not edge_sig:
        l_lo, l_hi = 0.0, 1.0
        if outer_signal:
            flag = "edge_null_but_outer_signal"
    else:
        l_lo = d_hi[0]                         # the edge bin itself (ρ ≡ 1)
        for j in reach:
            if np.isfinite(rho_lo[j]) and rho_lo[j] >= INV_E:
                l_lo = d_hi[j - nv]
            else:
                break
        l_hi = math.inf
        for k, j in enumerate(reach):   # bins without data (NaN; only in boxes smaller than exp-003's) are skipped
            if np.isfinite(rho_hi[j]) and all(not np.isfinite(rho_hi[i]) or rho_hi[i] < INV_E for i in reach[k:]):
                l_hi = d_lo[j - nv]
                break
    det = 0.0                                   # detectable reach: contiguous bins with Δ > 0 from the edge
    for j in reg["edge"] + reach:
        if np.isfinite(p_lo[j]) and p_lo[j] > 0:
            det = d_hi[j - nv]
        else:
            break
    far = reg["far"][0]
    return {"ell_lo": l_lo, "ell_hi": l_hi, "ell_detect": det, "flag": flag,
            "edge": {"point": float(pe), "lo": float(edge_lo), "hi": float(edge_hi), "significant": edge_sig},
            "rho": {"point": rho.tolist(), "lo": rho_lo.tolist(), "hi": rho_hi.tolist()},
            "delta": {"point": pp.tolist(), "lo": p_lo.tolist(), "hi": p_hi.tolist()},
            "far": {"delta_lo": float(p_lo[far]), "delta_point": float(pp[far]),
                    "rho_lo": float(rho_lo[far]) if edge_sig else None,
                    "global_offset": bool(np.isfinite(p_lo[far]) and p_lo[far] > 0),
                    "pervasive": bool(edge_sig and np.isfinite(rho_lo[far]) and rho_lo[far] >= INV_E)}}


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def holm(p, alpha):
    p = np.asarray(p, dtype=np.float64)
    ok = np.isfinite(p)
    idx = np.argsort(np.where(ok, p, np.inf))
    m = ok.sum()
    sig = np.zeros(p.size, dtype=bool)
    for k, i in enumerate(idx[:m]):
        if p[i] <= alpha / (m - k):
            sig[i] = True
        else:
            break
    return sig


def subgroups(chems, classes):
    """Preregistered list (README): outcome class (2) + tertiles of 5 traits (15) = 17."""
    seeds = [c["seed"] for c in chems]
    out = {}
    cl = [classes.get(s) for s in seeds]
    out["class=gas"] = [i for i, x in enumerate(cl) if x == "gas"]
    out["class=clusters"] = [i for i, x in enumerate(cl) if x == "clusters"]
    for tr in ("E_saturation", "mean_B", "catalytic_capacity", "mean_valence", "K"):
        v = np.array([c["traits"][tr] for c in chems], dtype=np.float64)
        if tr == "K":
            bands = [(3, 4), (5, 6), (7, 8)]
            for a, b in bands:
                out[f"K={a}-{b}"] = [i for i in range(len(v)) if a <= v[i] <= b]
            continue
        order = np.lexsort((np.array(seeds), v))          # ties by seed
        n = len(v)
        cuts = [0, n // 3, 2 * n // 3, n]
        for t, name in enumerate(("low", "mid", "high")):
            out[f"{tr}={name}"] = sorted(order[cuts[t]:cuts[t + 1]].tolist())
    assert len(out) == N_SUBGROUPS
    return out


def decide(res, var):
    """Outcome → action rows, checked in order (README table)."""
    g = res["gates"]
    R = {ob: res["variants"][var][ob] for ob in PRIMARY_OBS}
    lo = max(R[ob]["reach"]["ell_lo"] for ob in PRIMARY_OBS)
    if not g["G2_coverage"]["pass"]:
        return 1, "gate fail (G2 coverage)"
    src = any(R[ob]["reach"]["edge"]["significant"] or R[ob]["a_core"]["significant"] for ob in PRIMARY_OBS)
    core_id = g["core_identifiable"]
    if not src:
        return 2, "source-null" if core_id else "source not identifiable (in-vent support < 50%) and edge null"
    if any(R[ob]["reach"]["far"]["pervasive"] for ob in PRIMARY_OBS):
        return 3, "pervasive"
    if not g["G1_sham"]["pass"]:
        return 1, "gate fail (G1 sham contrast)"
    if lo >= ELL_LONG:
        return 4, "long reach"
    if lo >= ELL_SHORT:
        return 5, "intermediate reach"
    sub_hit = [k for k, v in res["subgroups"].items() if any(v[ob]["ell_lo"] >= ELL_SHORT for ob in PRIMARY_OBS)]
    minority = any(R[ob]["per_chem"]["holm_count"] >= MINORITY_K for ob in PRIMARY_OBS)
    if sub_hit or minority:
        return 6, "prior-dominated (subgroups: %s; minority: %s)" % (sub_hit, minority)
    short = all(R[ob]["reach"]["ell_hi"] <= ELL_SHORT and not R[ob]["reach"]["far"]["global_offset"]
                and R[ob]["reach"]["flag"] is None for ob in PRIMARY_OBS)
    if short:
        return 7, "short reach"
    return 8, "ambiguous"


ACTIONS = {
    1: "Do not interpret. Fix the analysis (Deviations section) and rerun; if it cannot be fixed, exp-010b.",
    2: "exp-010b (GPU time series + reactions-off control): a snapshot of bond state cannot see the drive.",
    3: "Reach is not the bottleneck: §3.5 prior review first; exp-012 only if that review finds nothing; "
       "rewrite the STRATEGY.md diagnosis.",
    4: "exp-011a, standard arm: 16 vents R_v = 4 at equal total hot area (current 4×R_v = 8 as reference).",
    5: "exp-011a, small-vent arm: 64 vents R_v = 2 and 16 vents R_v = 4 at equal total hot area.",
    6: "§3.5 prior review first, targeted on the traits of the qualifying subgroup/chemistries; 011a/012 wait.",
    7: "exp-012 (energy-carrier law; ADR-0005 path, Track A existence proof first).",
    8: "exp-010b (GPU time series + reactions-off control, ~12 chemistries).",
}


def analyze(chems, classes, boot_n, out_dir, quiet=False):
    n = len(chems)
    R = chems[0]["R"]
    reg = regions(R)
    edges = chems[0]["edges"]
    boot = Boot(n, boot_n, BOOT_SEED)
    sg = subgroups(chems, classes) if n >= 6 else {}
    res = {"variants": {}, "subgroups": {}}
    for var in VARIANTS:
        res["variants"][var] = {}
        for ob in OBS:
            st = [chem_stats(c, var, ob, "real", reg) for c in chems]
            sh = [chem_stats(c, var, ob, "sham", reg) for c in chems]
            prof = np.array([s["prof"] for s in st])
            a_edge = prof[:, reg["edge"][0]]
            rb = reach_bounds(prof, a_edge, boot, reg)
            ac, acr = boot.pooled(np.array([s["a_core"] for s in st]))
            ac_lo, ac_hi = pct(acr, 2.5), pct(acr, 97.5)
            raw_p, raw_r = boot.pooled(np.array([s["raw"] for s in st]))
            # sham contrast (G1): computed on the sham geometry, its own cross-fit signs
            scp, scr = boot.pooled(np.array([s["sham_contrast"] for s in sh]))
            sc_lo, sc_hi = pct(scr, 0.5), pct(scr, 99.5)
            # per-chemistry band test, calibrated on the sham-vent null
            z = np.array([s["band_z"] for s in st])
            zs = np.array([s["band_z"] for s in sh])
            scale = 1.4826 * np.nanmedian(np.abs(zs)) if np.isfinite(zs).sum() >= 5 else np.nan
            p = np.array([norm_sf(zz / scale) if np.isfinite(zz) and np.isfinite(scale) else np.nan for zz in z])
            hs = holm(p, 0.05)
            res["variants"][var][ob] = {
                "reach": rb,
                "a_core": {"point": float(ac), "lo": float(ac_lo), "hi": float(ac_hi),
                           "significant": bool(np.isfinite(ac_lo) and ac_lo > 0)},
                "raw_profile": {"point": raw_p.tolist(), "lo": pct(raw_r, 2.5).tolist(), "hi": pct(raw_r, 97.5).tolist()},
                "sham_contrast": {"point": float(scp), "lo99": float(sc_lo), "hi99": float(sc_hi),
                                  "includes_0": bool(sc_lo <= 0 <= sc_hi) if np.isfinite(sc_lo) else None},
                "per_chem": {"null_scale": float(scale) if np.isfinite(scale) else None,
                             "holm_count": int(hs.sum()), "uncorrected_p01": int(np.nansum(p < 0.01)),
                             "holm_seeds": [chems[i]["seed"] for i in np.nonzero(hs)[0]],
                             "n": int(np.isfinite(p).sum())},
            }
            if var == PRIMARY and ob in PRIMARY_OBS:
                for name, idx in sg.items():
                    if len(idx) < 3:
                        res["subgroups"].setdefault(name, {})[ob] = {"n": len(idx), "ell_lo": 0.0, "note": "n < 3"}
                        continue
                    sb = reach_bounds(prof, a_edge, boot, reg, sub=idx, alpha=ALPHA_SUB)
                    res["subgroups"].setdefault(name, {})[ob] = {
                        "n": len(idx), "seeds": [chems[i]["seed"] for i in idx], "ell_lo": sb["ell_lo"],
                        "ell_hi": sb["ell_hi"], "edge": sb["edge"]}
    # gates
    # ADR-0020 review R1: gate on the worst of the primary observables (O1, O2), not O1 alone.
    cb_obs, cv_obs = {}, {}
    for ob in PRIMARY_OBS:
        sb = sum(c["cover"][(PRIMARY, ob)][0][reg["beyond"]].sum() for c in chems)
        tb = sum(c["cover"][(PRIMARY, ob)][1][reg["beyond"]].sum() for c in chems)
        sv = sum(c["cover"][(PRIMARY, ob)][0][reg["vent"]].sum() for c in chems)
        tv = sum(c["cover"][(PRIMARY, ob)][1][reg["vent"]].sum() for c in chems)
        cb_obs[ob] = sb / max(1, tb)
        cv_obs[ob] = sv / max(1, tv)
    cb = min(cb_obs.values())
    cv = min(cv_obs.values())
    sham_ok = all(res["variants"][PRIMARY][ob]["sham_contrast"]["includes_0"] is not False for ob in PRIMARY_OBS)
    res["gates"] = {"G2_coverage": {"beyond_edge": cb, "by_obs": cb_obs, "pass": bool(cb >= COVERAGE_MIN)},
                    "in_vent_coverage": cv, "in_vent_by_obs": cv_obs, "core_identifiable": bool(cv >= CORE_ID_MIN),
                    "G1_sham": {"pass": bool(sham_ok)}}
    if not res["gates"]["core_identifiable"]:
        for var in VARIANTS:
            if var == "type_only":
                continue
            for ob in OBS:
                res["variants"][var][ob]["a_core"]["significant"] = False
                res["variants"][var][ob]["a_core"]["note"] = "not identifiable (in-vent support < 50%)"
    # density profile D/E (all atoms, same areas → ratio of counts)
    dens = np.array([(c["n_atoms"]["D"].sum(0) / np.maximum(c["n_atoms"]["E"].sum(0), 1)) for c in chems])
    dp, dr = boot.pooled(dens)
    res["density_ratio_DE"] = {"point": dp.tolist(), "lo": pct(dr, 2.5).tolist(), "hi": pct(dr, 97.5).tolist()}
    # decisions
    rows = {}
    for var in ("r3", "r2", "r5"):
        rows[var] = decide(res, var)
    row, why = rows[PRIMARY]
    sens = [rows["r2"][0], rows["r5"][0]]
    final = row if row in sens else 8
    res["decision"] = {"primary_row": row, "primary_reason": why, "sensitivity_rows": {"r2": rows["r2"], "r5": rows["r5"]},
                       "final_row": final, "action": ACTIONS[final],
                       "note": "final row = primary row unless neither density-radius sensitivity variant agrees "
                               "(then row 8)."}
    res["bins"] = {"r_edges": [float(x) for x in edges], "d_lo": reg["d_lo"], "d_hi": reg["d_hi"][:-1] + [None],
                   "regions": {k: v for k, v in reg.items() if k not in ("d_lo", "d_hi", "nv")}}
    res["chemistries"] = [{"seed": c["seed"], "class": classes.get(c["seed"]), **c["traits"]} for c in chems]
    return res


def _yerr(d):
    p, lo, hi = (np.array(d[k], dtype=np.float64) for k in ("point", "lo", "hi"))
    return [np.nan_to_num(np.clip(p - lo, 0, None)), np.nan_to_num(np.clip(hi - p, 0, None))]


def plots(res, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media = out_dir / "media"
    media.mkdir(parents=True, exist_ok=True)
    edges = np.array(res["bins"]["r_edges"])
    mid = 0.5 * (edges[:-1] + np.where(np.isfinite(edges[1:]), edges[1:], edges[:-1] + 10))
    r_edge = edges[len(VENT_Q) - 1]
    files = []
    for ob in OBS:
        v = res["variants"][PRIMARY][ob]
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
        d = v["reach"]["delta"]
        ax[0].errorbar(mid, d["point"], yerr=_yerr(d),
                       fmt="o-", ms=3, color="#333", label="aligned, density-standardised")
        rp = v["raw_profile"]
        ax[0].plot(mid, rp["point"], "s--", ms=3, color="#999", label="raw-signed")
        ax[0].axhline(0, color="k", lw=0.5)
        ax[0].axvline(r_edge, color="#c44", lw=0.8)
        ax[0].set_xlabel("distance to nearest vent r (σ)")
        ax[0].set_ylabel(f"Δ {ob} (D − twin)")
        ax[0].legend(fontsize=7)
        rho = v["reach"]["rho"]
        ax[1].errorbar(mid, rho["point"], yerr=_yerr(rho),
                       fmt="o-", ms=3, color="#333")
        ax[1].axhline(INV_E, color="#46c", lw=0.8, ls=":")
        for x in (ELL_SHORT, ELL_LONG):
            ax[1].axvline(r_edge + x, color="#888", lw=0.6, ls="--")
        ax[1].axvline(r_edge, color="#c44", lw=0.8)
        ax[1].set_xlim(r_edge - 1, r_edge + 32)
        ax[1].set_ylim(-0.5, 1.5)
        ax[1].set_xlabel("r (σ)")
        ax[1].set_ylabel("ρ = Δ(r) / Δ(edge bin)")
        fig.suptitle(f"exp-010a {ob}: ℓ ∈ [{v['reach']['ell_lo']}, {v['reach']['ell_hi']}] σ beyond the vent edge", fontsize=9)
        fig.tight_layout()
        f = media / f"profile_{ob}.png"
        fig.savefig(f, dpi=110)
        plt.close(fig)
        files.append(str(f.relative_to(out_dir)))
    dr = res["density_ratio_DE"]
    fig, ax = plt.subplots(figsize=(5, 3.4))
    ax.errorbar(mid, dr["point"], yerr=_yerr(dr),
                fmt="o-", ms=3, color="#333")
    ax.axhline(1, color="k", lw=0.5)
    ax.axvline(r_edge, color="#c44", lw=0.8)
    ax.set_xlabel("r (σ)")
    ax.set_ylabel("atom density D / twin")
    fig.tight_layout()
    f = media / "density_ratio.png"
    fig.savefig(f, dpi=110)
    plt.close(fig)
    files.append(str(f.relative_to(out_dir)))
    if res["subgroups"]:
        names = list(res["subgroups"].keys())
        fig, ax = plt.subplots(figsize=(6, 5))
        for k, ob in enumerate(PRIMARY_OBS):
            y = np.arange(len(names)) + 0.2 * k
            ax.plot([res["subgroups"][n][ob]["ell_lo"] for n in names], y, "o", ms=4, label=f"{ob} ℓ_lo")
        ax.set_yticks(np.arange(len(names)), names, fontsize=7)
        ax.axvline(ELL_SHORT, color="#888", ls="--", lw=0.6)
        ax.axvline(ELL_LONG, color="#888", ls="--", lw=0.6)
        ax.set_xlabel("ℓ_lo (σ beyond vent edge), one-sided Bonferroni level")
        ax.legend(fontsize=7)
        fig.tight_layout()
        f = media / "subgroups.png"
        fig.savefig(f, dpi=110)
        plt.close(fig)
        files.append(str(f.relative_to(out_dir)))
    return files


def to_jsonable(x):
    if isinstance(x, dict):
        return {str(k): to_jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [to_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return to_jsonable(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not math.isfinite(float(x)) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def git_commit():
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True,
                              timeout=10).stdout.strip() or None
    except Exception:
        return None


def parse_seeds(s):
    if not s:
        return list(SEEDS)
    a, _, b = s.partition("-")
    return list(range(int(a), int(b or a) + 1))


def run_analysis(runs, seeds, out_dir, boot_n, diagnostics_only, classes_path, quiet):
    t0 = time.time()
    classes = {}
    if classes_path.exists():
        lab = json.loads(classes_path.read_text())["metrics"]["outcome_labels"]
        classes = {int(k): v["D"] for k, v in lab.items()}
    chems = []
    for s in seeds:
        chems.append(process_chem(runs, s))
        if not quiet:
            print(f"loaded c{s} ({len(chems)}/{len(seeds)})", flush=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    head = {"id": "exp-010a", "title": "drive reach: reanalysis of exp-003 saved states",
            "spec_version": chems[0]["spec_version"], "runs_git_commit": chems[0]["git_commit_runs"],
            "analysis_git_commit": git_commit(), "n_chemistries": len(chems), "seeds": seeds,
            "vent": {"R": chems[0]["R"], "T_v": chems[0]["T_v"], "r_edge": chems[0]["r_edge"], "L": chems[0]["L"]},
            "constants": {"D_EDGES": D_EDGES, "VENT_Q": VENT_Q, "RADII": RADII, "MIN_CELL": MIN_CELL,
                          "SUPPORT_Q": SUPPORT_Q, "ELL_SHORT": ELL_SHORT, "ELL_LONG": ELL_LONG, "BOOT": boot_n,
                          "BOOT_SEED": BOOT_SEED, "ALPHA_SUB": ALPHA_SUB, "MINORITY_K": MINORITY_K,
                          "COVERAGE_MIN": COVERAGE_MIN, "CORE_ID_MIN": CORE_ID_MIN}}
    reg = regions(chems[0]["R"])
    if diagnostics_only:
        cov = {}
        for var in ("r3", "r2", "r5"):
            for ob in PRIMARY_OBS:
                s = sum(c["cover"][(var, ob)][0] for c in chems)
                t = sum(c["cover"][(var, ob)][1] for c in chems)
                cov[f"{var}/{ob}"] = {"per_bin": (s / np.maximum(t, 1)).tolist(),
                                      "beyond_edge": float(s[reg["beyond"]].sum() / max(1, t[reg["beyond"]].sum())),
                                      "in_vent": float(s[reg["vent"]].sum() / max(1, t[reg["vent"]].sum()))}
        atoms = {"D_per_bin": sum(c["n_atoms"]["D"].sum(0) for c in chems).tolist(),
                 "E_per_bin": sum(c["n_atoms"]["E"].sum(0) for c in chems).tolist()}
        res = {**head, "status": "pilot diagnostics only (no profiles computed)", "coverage": cov, "atoms": atoms,
               "r_edges": chems[0]["edges"].tolist()}
        (out_dir / "pilot-diagnostics.json").write_text(json.dumps(to_jsonable(res), indent=1))
        if not quiet:
            print(f"wrote {out_dir / 'pilot-diagnostics.json'} ({time.time() - t0:.0f}s)")
        return res
    res = analyze(chems, classes, boot_n, out_dir, quiet)
    res = {**head, "status": "analysed", **res}
    res["media"] = plots(res, out_dir)
    res["seconds"] = time.time() - t0
    (out_dir / "result.json").write_text(json.dumps(to_jsonable(res), indent=1))
    if not quiet:
        d = res["decision"]
        print(f"wrote {out_dir / 'result.json'}: row {d['final_row']} — {d['action']}")
    return res


# ----------------------------------------------------------------------------- synthetic self-test
def _temp_field(pos, vents, T0=1.0):
    """§7.1 T(x) (vectorised copy for the synthetic generator only)."""
    T = np.full(pos.shape[0], T0)
    for (x, y, R, Tv) in vents:
        r, _ = nearest_centre(pos, np.array([[x, y]]), SYN_L)
        q = r / R
        s = np.where(q <= 0.8, 1.0, np.where(q >= 1.2, 0.0, 1 - (3 * ((q - 0.8) / 0.4) ** 2 - 2 * ((q - 0.8) / 0.4) ** 3)))
        T += (Tv - T0) * s
    return T


SYN_L = 100.0


def synth_run(root, seed, cond, scenario, a=0.35, ell=5.0):
    """Synthetic 'exp-003-like' run: N = 4000 atoms as 2000 close pairs; a pair is bonded with probability
    p = p_density(local count) − a·f(r) (f = 1 inside the vent edge, exp(−d/ell) beyond; driven runs only;
    a = 0 in the 'density' scenario). Driven runs are thermophoretically depleted (pair centres ∝ 1/T)."""
    rng = np.random.default_rng(1000 * seed + (1 if cond == "D" else 2))
    L = SYN_L
    N = 4000
    K = 4
    crng = np.random.default_rng(seed)
    valence = crng.permutation([1, 2, 3, 4]).tolist()
    Bt = crng.uniform(-4, 4, (K, K))
    Bt = 0.5 * (Bt + Bt.T)
    Tv = 3.0 if cond == "D" else 1.0
    vents = [(L / 4, L / 4, 8.0, Tv), (3 * L / 4, L / 4, 8.0, Tv), (L / 4, 3 * L / 4, 8.0, Tv), (3 * L / 4, 3 * L / 4, 8.0, Tv)]
    cen = []
    while len(cen) < N // 2:
        c = rng.uniform(0, L, (4000, 2))
        T = _temp_field(c, vents)
        keep = rng.random(c.shape[0]) < 1.0 / T
        cen.extend(c[keep].tolist())
    cen = np.array(cen[: N // 2])
    ang = rng.uniform(0, 2 * np.pi, N // 2)
    p1 = cen + 0.5 * np.c_[np.cos(ang), np.sin(ang)]
    p2 = cen - 0.5 * np.c_[np.cos(ang), np.sin(ang)]
    pos = np.empty((N, 2))
    pos[0::2], pos[1::2] = p1, p2
    pos -= L * np.floor(pos / L)
    types = np.random.default_rng(seed + 7).permutation(np.repeat(np.arange(K), N // K))  # same in D and E
    n3 = local_count(pos, L, 3.0)[0::2]
    p = np.clip(0.15 + 0.03 * n3, 0.0, 0.95)
    if cond == "D" and scenario == "reach":
        r, _ = nearest_centre(cen, np.array([[v[0], v[1]] for v in vents]), L)
        f = np.where(r < 9.6, 1.0, np.exp(-(r - 9.6) / ell))
        p = np.clip(p - a * f, 0.0, 1.0)
    bonded = rng.random(N // 2) < p
    bonds = -np.ones((N, 4), dtype=np.int32)
    i = np.arange(0, N, 2)[bonded]
    bonds[i, 0] = i + 1
    bonds[i + 1, 0] = i
    rid = f"exp-003-c{seed}-{cond}"
    d = root / rid / "final_state"
    d.mkdir(parents=True, exist_ok=True)
    cfg = {"L": L, "N": N, "vents": [{"x": v[0], "y": v[1], "R": v[2], "T": v[3]} for v in vents],
           "git_commit": "synthetic", "spec_version": "synthetic"}
    (root / rid / "config.json").write_text(json.dumps(cfg))
    counts = np.bincount(types, minlength=K).tolist()
    meta = {"n": N, "l": L, "k": K, "valence": valence, "b": Bt.tolist(), "lam": np.zeros((K, K, K)).tolist(),
            "type_counts": counts}
    (d / "meta.json").write_text(json.dumps(meta))
    pos.astype("<f8").tofile(d / "pos.f64")
    types.astype("<i4").tofile(d / "types.i32")
    bonds.astype("<i4").tofile(d / "bonds.i32")


def selftest(out):
    """Known-answer checks on synthetic data (no real run is read)."""
    seeds = list(range(1, 25))
    ok = True
    report = {}
    for scenario in ("reach", "density"):
        root = out / f"syn-{scenario}" / "runs"
        for s in seeds:
            for cond in ("D", "E"):
                synth_run(root, s, cond, scenario)
        classes_path = out / f"syn-{scenario}" / "classes.json"
        classes_path.write_text(json.dumps({"metrics": {"outcome_labels": {
            str(s): {"D": "gas" if s % 5 == 0 else "clusters"} for s in seeds}}}))
        res = run_analysis(root, seeds, out / f"syn-{scenario}" / "exp", 2000, False, classes_path, quiet=True)
        v = res["variants"][PRIMARY]
        t = res["variants"]["type_only"]
        report[scenario] = {"row": res["decision"]["final_row"], "sat_ell": (v["sat"]["reach"]["ell_lo"], v["sat"]["reach"]["ell_hi"]),
                            "sat_edge_sig": v["sat"]["reach"]["edge"]["significant"],
                            "type_only_core_sig": t["sat"]["a_core"]["significant"],
                            "core_identifiable": res["gates"]["core_identifiable"],
                            "G1": res["gates"]["G1_sham"]["pass"], "G2": res["gates"]["G2_coverage"]}
        if scenario == "reach":
            # injected ℓ = 5σ: 1/e of the edge-bin value at d ≈ 5.5σ → expect ℓ_lo ∈ [2, 7], ℓ_hi ∈ [3.5, 12]
            lo, hi = v["sat"]["reach"]["ell_lo"], v["sat"]["reach"]["ell_hi"]
            ok &= v["sat"]["reach"]["edge"]["significant"] and 2.0 <= lo <= 7.0 and 3.5 <= (hi if hi is not None else 99) <= 12.0
            ok &= not v["meanB"]["reach"]["edge"]["significant"] or v["meanB"]["reach"]["ell_lo"] < ELL_SHORT
            ok &= res["gates"]["G1_sham"]["pass"]
        else:
            # pure density confound: standardised beyond-edge signal absent; the unstandardised comparison sees the vents
            ok &= not v["sat"]["reach"]["edge"]["significant"] and v["sat"]["reach"]["ell_lo"] == 0.0
            ok &= res["decision"]["final_row"] in (2, 8)
            ok &= t["sat"]["a_core"]["significant"]
    print(json.dumps(to_jsonable(report), indent=1))
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["analyze", "selftest"])
    ap.add_argument("--seeds", default="")
    ap.add_argument("--out", default="")
    ap.add_argument("--runs", default=str(RUNS))
    ap.add_argument("--boot", type=int, default=BOOT)
    ap.add_argument("--diagnostics-only", action="store_true")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    if a.cmd == "selftest":
        out = pathlib.Path(a.out) if a.out else pathlib.Path(tempfile.mkdtemp(prefix="exp010a-selftest-"))
        sys.exit(0 if selftest(out) else 1)
    out = pathlib.Path(a.out) if a.out else EXP_DIR
    run_analysis(pathlib.Path(a.runs), parse_seeds(a.seeds), out, a.boot, a.diagnostics_only, EXP003_RESULT, a.quiet)


if __name__ == "__main__":
    main()
