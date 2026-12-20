"""Observation helpers for exp-010a "drive reach" (§11, READ-ONLY on simulation state, project law 6).

Every function takes arrays and returns new arrays; none writes to its inputs
(tests/test_reach.py checks this). Nothing here is imported by the simulation.

- §1.2 torus metric: `torus_delta`, `nearest_centre` (minimum image on a periodic square of side L).
- Local density: `local_count` = number of *other* atoms within `rad` (minimum image), own cell list.
- Per-atom bond state: `atom_observables` (degree, saturation k/v, mean bond energy B of the atom's
  bonds, endergonic fraction of its bonds) from the bond table and the chemistry's §3.3 B table.
- Density standardisation: `standardise` subtracts the reference (equilibrium-twin) mean of an
  observable at the same atom type and the same local-density cell, so that "fewer atoms nearby"
  (thermophoresis, §5.2) is separated from "different chemistry per atom at the same local density".
"""
from __future__ import annotations

import numpy as np
from numba import njit


def torus_delta(a, b, L):
    """§1.2 minimum-image displacement a − b (any broadcastable shapes), each component in [−L/2, L/2]."""
    d = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    return d - L * np.rint(d / L)


def nearest_centre(pos, centres, L):
    """Distance from every point in pos (N, 2) to the nearest of centres (M, 2) on the torus, and its index."""
    pos = np.asarray(pos, dtype=np.float64)
    c = np.asarray(centres, dtype=np.float64).reshape(-1, 2)
    d = torus_delta(pos[:, None, :], c[None, :, :], L)
    r = np.sqrt((d * d).sum(axis=2))
    idx = np.argmin(r, axis=1)
    return r[np.arange(pos.shape[0]), idx], idx


@njit(cache=True)
def _local_count(pos, L, rad):
    n = pos.shape[0]
    nc = max(1, int(np.floor(L / rad)))
    side = L / nc
    cell = np.empty(n, dtype=np.int64)
    for i in range(n):
        cx = int(pos[i, 0] / side) % nc
        cy = int(pos[i, 1] / side) % nc
        cell[i] = cx * nc + cy
    order = np.argsort(cell)
    start = np.full(nc * nc + 1, -1, dtype=np.int64)
    counts = np.zeros(nc * nc, dtype=np.int64)
    for i in range(n):
        counts[cell[i]] += 1
    start[0] = 0
    for c in range(nc * nc):
        start[c + 1] = start[c] + counts[c]
    out = np.zeros(n, dtype=np.int64)
    r2 = rad * rad
    h = 0.5 * L
    span = 1 if nc >= 3 else 0  # with < 3 cells per axis fall back to scanning everything once
    for i in range(n):
        if span == 0:
            for j in range(n):
                if j == i:
                    continue
                dx = pos[j, 0] - pos[i, 0]
                dy = pos[j, 1] - pos[i, 1]
                if dx > h:
                    dx -= L
                elif dx < -h:
                    dx += L
                if dy > h:
                    dy -= L
                elif dy < -h:
                    dy += L
                if dx * dx + dy * dy < r2:
                    out[i] += 1
            continue
        ci = cell[i] // nc
        cj = cell[i] % nc
        for ox in range(-1, 2):
            for oy in range(-1, 2):
                c = ((ci + ox) % nc) * nc + ((cj + oy) % nc)
                for k in range(start[c], start[c + 1]):
                    j = order[k]
                    if j == i:
                        continue
                    dx = pos[j, 0] - pos[i, 0]
                    dy = pos[j, 1] - pos[i, 1]
                    if dx > h:
                        dx -= L
                    elif dx < -h:
                        dx += L
                    if dy > h:
                        dy -= L
                    elif dy < -h:
                        dy += L
                    if dx * dx + dy * dy < r2:
                        out[i] += 1
    return out


def local_count(pos, L, rad):
    """Number of other atoms within distance < rad of each atom (minimum image). Read-only on pos."""
    p = np.array(pos, dtype=np.float64, copy=True)
    p = p - L * np.floor(p / L)
    return _local_count(p, float(L), float(rad))


def atom_observables(types, bonds, valence, Btab):
    """Per-atom bond state. bonds is (N, 4) with −1 for empty slots.

    Returns dict of float64 arrays (NaN where undefined):
      degree  k_i
      sat     k_i / v_{t_i}                       (O1, saturation of valence)
      meanB   mean of B_{t_i t_j} over i's bonds  (O2; NaN if k_i = 0)
      endo    fraction of i's bonds with B > 0    (O3; NaN if k_i = 0)
    """
    types = np.asarray(types)
    bonds = np.asarray(bonds)
    valence = np.asarray(valence)
    B = np.asarray(Btab, dtype=np.float64)
    has = bonds >= 0
    k = has.sum(axis=1).astype(np.float64)
    partner_t = np.where(has, types[np.where(has, bonds, 0)], 0)
    bvals = np.where(has, B[types[:, None], partner_t], 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        meanB = np.where(k > 0, bvals.sum(axis=1) / np.maximum(k, 1), np.nan)
        endo = np.where(k > 0, (has & (bvals > 0)).sum(axis=1) / np.maximum(k, 1), np.nan)
    sat = k / valence[types].astype(np.float64)
    return {"degree": k, "sat": sat, "meanB": meanB, "endo": endo}


def density_edges(n_ref, min_count):
    """Adaptive density cells for one atom type: integer edges e_0 = 0 < e_1 < … < e_m = ∞ such that every
    cell [e_k, e_{k+1}) holds ≥ min_count reference atoms. Walks up from 0; a short last cell is merged
    into the one before. Returns an int64 array of interior edges (may be empty = one cell)."""
    n_ref = np.asarray(n_ref, dtype=np.int64)
    if n_ref.size == 0:
        return np.zeros(0, dtype=np.int64)
    h = np.bincount(n_ref)
    edges = []
    acc = 0
    for v in range(h.size):
        acc += h[v]
        if acc >= min_count:
            edges.append(v + 1)
            acc = 0
    if edges and acc < min_count:
        edges.pop()  # merge the short tail into the previous cell
    if edges and edges[-1] >= h.size:
        edges.pop()
    return np.asarray(edges, dtype=np.int64)


def standardise(obs_ref, t_ref, n_ref, obs, t, n, K, min_count=20):
    """Density-standardised residuals.

    The reference (equilibrium twin) gives g(t, cell) = mean of obs_ref over reference atoms of type t whose
    local count falls in density cell `cell` (cells from `density_edges`, per type, ≥ min_count each).
    Returns (resid, resid_ref, in_support):
      resid      obs − g(t, cell(n)) for the target atoms (NaN where obs is NaN or the type has < 5 reference atoms)
      resid_ref  the same for the reference atoms themselves (in-sample)
      in_support target atom's n lies within [min, max] of the reference counts of its type (no extrapolation)
    Target atoms outside the reference range are assigned to the nearest (end) cell and flagged.
    """
    obs_ref = np.asarray(obs_ref, dtype=np.float64)
    obs = np.asarray(obs, dtype=np.float64)
    t_ref = np.asarray(t_ref)
    t = np.asarray(t)
    n_ref = np.asarray(n_ref, dtype=np.int64)
    n = np.asarray(n, dtype=np.int64)
    resid = np.full(obs.shape, np.nan)
    resid_ref = np.full(obs_ref.shape, np.nan)
    support = np.zeros(obs.shape, dtype=bool)
    ok_ref = ~np.isnan(obs_ref)
    for ty in range(K):
        mr = (t_ref == ty) & ok_ref
        mt = t == ty
        if mr.sum() < 5:
            continue
        edges = density_edges(n_ref[mr], min_count)
        cr = np.searchsorted(edges, n_ref[mr], side="right")
        ncell = edges.size + 1
        s = np.bincount(cr, weights=obs_ref[mr], minlength=ncell)
        c = np.bincount(cr, minlength=ncell)
        g = s / np.maximum(c, 1)
        resid_ref[mr] = obs_ref[mr] - g[cr]
        ct = np.searchsorted(edges, n[mt], side="right")
        resid[mt] = obs[mt] - g[ct]
        lo, hi = n_ref[mr].min(), n_ref[mr].max()
        support[mt] = (n[mt] >= lo) & (n[mt] <= hi)
    return resid, resid_ref, support


def binned_sums(values, rbin, group, nbins, ngroups):
    """Per (group, bin) count, sum and sum of squares of the finite values (NaN ignored). Returns 3 arrays
    of shape (ngroups, nbins)."""
    v = np.asarray(values, dtype=np.float64)
    ok = np.isfinite(v) & (rbin >= 0) & (rbin < nbins)
    idx = group[ok] * nbins + rbin[ok]
    m = ngroups * nbins
    cnt = np.bincount(idx, minlength=m).reshape(ngroups, nbins).astype(np.float64)
    s1 = np.bincount(idx, weights=v[ok], minlength=m).reshape(ngroups, nbins)
    s2 = np.bincount(idx, weights=v[ok] ** 2, minlength=m).reshape(ngroups, nbins)
    return cnt, s1, s2
