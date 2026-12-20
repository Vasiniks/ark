"""§11 Observation. READ-ONLY on simulation state (project law 6, §11.4).

Every function here takes arrays and returns new values; none writes to its
inputs (enforced by tests/test_observe_readonly.py). Detectors build their own
scratch structures (e.g. their own cell list) instead of touching the run's.

§11.1 molecule = connected component of the bond graph; identity = WL hash of
the type-labelled graph, 3 iterations (labels of all iterations 0..3 folded in
sorted order with a splitmix64 mixer). Used only for counting.
"""
from __future__ import annotations

import numpy as np
from numba import njit

from .energy import u_b, u_nb
from .config import P_A, P_KS, P_R0, P_RC, P_RREACT, P_SIGMA
from .world import CellList, is_bonded, min_image, stencil_cell

C1 = np.uint64(0x9E3779B97F4A7C15)
C2 = np.uint64(0xBF58476D1CE4E5B9)
C3 = np.uint64(0x94D049BB133111EB)
S30 = np.uint64(30)
S27 = np.uint64(27)
S31 = np.uint64(31)


@njit(cache=True, inline="always")
def splitmix(x):
    z = x + C1
    z = (z ^ (z >> S30)) * C2
    z = (z ^ (z >> S27)) * C3
    return z ^ (z >> S31)


@njit(cache=True)
def components(bonds):
    """Union-find; returns comp[i] = smallest atom index in i's molecule."""
    N = bonds.shape[0]
    parent = np.arange(N)
    for i in range(N):
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            a = i
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            b = j
            while parent[b] != b:
                parent[b] = parent[parent[b]]
                b = parent[b]
            if a != b:
                if a < b:
                    parent[b] = a
                else:
                    parent[a] = b
    comp = np.empty(N, dtype=np.int64)
    for i in range(N):
        a = i
        while parent[a] != a:
            a = parent[a]
        comp[i] = a
    return comp


@njit(cache=True)
def wl_labels(types, bonds, iters):
    """Per-atom WL labels for iterations 0..iters: array [N, iters+1] uint64."""
    N = types.shape[0]
    lab = np.empty((N, iters + 1), dtype=np.uint64)
    for i in range(N):
        lab[i, 0] = splitmix(np.uint64(types[i]) + np.uint64(1))
    nb = np.empty(4, dtype=np.uint64)
    for it in range(1, iters + 1):
        for i in range(N):
            d = 0
            for s in range(4):
                j = bonds[i, s]
                if j < 0:
                    break
                nb[d] = lab[j, it - 1]
                d += 1
            srt = np.sort(nb[:d])
            h = splitmix(lab[i, it - 1])
            for k in range(d):
                h = splitmix(h ^ srt[k])
            lab[i, it] = h
    return lab


@njit(cache=True)
def molecule_hashes(types, bonds, comp):
    """Returns (roots, sizes, hashes) for every molecule (including monomers)."""
    N = types.shape[0]
    lab = wl_labels(types, bonds, 3)
    order = np.argsort(comp, kind="mergesort")
    roots = []
    sizes = []
    hashes = []
    k = 0
    while k < N:
        r = comp[order[k]]
        e = k
        while e < N and comp[order[e]] == r:
            e += 1
        n = e - k
        flat = np.empty(n * 4, dtype=np.uint64)
        for q in range(n):
            for it in range(4):
                flat[q * 4 + it] = lab[order[k + q], it]
        flat = np.sort(flat)
        h = splitmix(np.uint64(n))
        for q in range(flat.shape[0]):
            h = splitmix(h ^ flat[q])
        roots.append(r)
        sizes.append(n)
        hashes.append(h)
        k = e
    return np.array(roots), np.array(sizes), np.array(hashes, dtype=np.uint64)


@njit(cache=True)
def _max_local_density(pos, L, nc, cell_of, cell_start, cell_atoms, rad):
    N = pos.shape[0]
    r2 = rad * rad
    nvis = 9 if nc >= 3 else 1
    best = 0
    for i in range(N):
        cnt = 0
        for v in range(nvis):
            cc = stencil_cell(cell_of[i], v, nc)
            for k in range(cell_start[cc], cell_start[cc + 1]):
                j = cell_atoms[k]
                if j == i:
                    continue
                dx = min_image(pos[j, 0] - pos[i, 0], L)
                dy = min_image(pos[j, 1] - pos[i, 1], L)
                if dx * dx + dy * dy < r2:
                    cnt += 1
        if cnt > best:
            best = cnt
    return best


def max_local_density(pos: np.ndarray, L: float, rad: float = 1.0, cut: float = 2.0) -> int:
    """§11.2 maximum over atoms of the number of other atoms within `rad` (1σ)."""
    cl = CellList(pos.shape[0], L, max(cut, rad))
    cl.build(pos, L)
    return int(_max_local_density(pos, L, cl.nc, cl.cell_of, cl.cell_start, cl.cell_atoms, rad))


@njit(cache=True)
def _pair_bond_hist(pos, types, bonds, eps, Btab, P, L, nc, cell_of, cell_start, cell_atoms, nbins, width,
                    n_bonded, n_unbonded, p_sum):
    """Accumulate, for pairs with r < r_react where neither atom is bonded to a
    third atom, counts of bonded / unbonded and Σ of the Boltzmann prediction
    1/(1 + exp(U_b(r) − U_nb(r))) per r-bin (kT = 1). Writes only to the
    three output arrays passed in (which belong to the caller, not the state)."""
    N = pos.shape[0]
    rr = P[P_RREACT]
    nvis = 9 if nc >= 3 else 1
    for i in range(N):
        di = 0
        for s in range(4):
            if bonds[i, s] >= 0:
                di += 1
        for v in range(nvis):
            cc = stencil_cell(cell_of[i], v, nc)
            for k in range(cell_start[cc], cell_start[cc + 1]):
                j = cell_atoms[k]
                if j <= i:
                    continue
                dx = min_image(pos[j, 0] - pos[i, 0], L)
                dy = min_image(pos[j, 1] - pos[i, 1], L)
                r = np.sqrt(dx * dx + dy * dy)
                if r >= rr:
                    continue
                dj = 0
                for s in range(4):
                    if bonds[j, s] >= 0:
                        dj += 1
                bij = is_bonded(bonds, i, j)
                # eligible: neither atom bonded to a third atom
                if bij:
                    if di != 1 or dj != 1:
                        continue
                else:
                    if di != 0 or dj != 0:
                        continue
                ti = types[i]
                tj = types[j]
                dU = (u_b(r, Btab[ti, tj], P[P_KS], P[P_R0])[0]
                      - u_nb(r, eps[ti, tj], P[P_A], P[P_RC], P[P_SIGMA])[0])
                b = int(r / width)
                if b >= nbins:
                    b = nbins - 1
                if bij:
                    n_bonded[b] += 1
                else:
                    n_unbonded[b] += 1
                p_sum[b] += 1.0 / (1.0 + np.exp(dU))


def pair_bond_histogram(pos, types, bonds, eps, Btab, P, L, nbins=15, width=0.1):
    """exp-001 check 3 sampler. Returns (n_bonded, n_unbonded, p_sum) per bin."""
    cl = CellList(pos.shape[0], L, 2.0)
    cl.build(pos, L)
    nb = np.zeros(nbins, dtype=np.int64)
    nu = np.zeros(nbins, dtype=np.int64)
    ps = np.zeros(nbins)
    _pair_bond_hist(pos, types, bonds, eps, Btab, P, L, cl.nc, cl.cell_of, cl.cell_start, cl.cell_atoms,
                    nbins, width, nb, nu, ps)
    return nb, nu, ps


def bonds_by_pair(types: np.ndarray, bonds: np.ndarray, K: int) -> np.ndarray:
    """§11.2 bond count by (unordered) type pair, [K, K] upper triangle (a ≤ b)."""
    out = np.zeros((K, K), dtype=np.int64)
    i, s = np.nonzero(bonds >= 0)
    j = bonds[i, s]
    m = i < j
    a = types[i[m]]
    b = types[j[m]]
    lo = np.minimum(a, b)
    hi = np.maximum(a, b)
    np.add.at(out, (lo, hi), 1)
    return out


def summary(pos, types, bonds, L, K) -> dict:
    """§11.2 standard structural observables (read-only).
    SPEC-AMBIGUITY: n_molecules and n_distinct count molecules of size ≥ 2 only
    (free atoms are reported separately as n_free_atoms)."""
    comp = components(bonds)
    roots, sizes, hashes = molecule_hashes(types, bonds, comp)
    mol = sizes >= 2
    hist = np.bincount(sizes)
    return {
        "n_bonds": int((bonds >= 0).sum() // 2),
        "n_molecules": int(mol.sum()),
        "n_distinct": int(len(np.unique(hashes[mol]))) if mol.any() else 0,
        "largest_molecule": int(sizes.max()) if len(sizes) else 0,
        "n_free_atoms": int((sizes == 1).sum()),
        "max_local_density": max_local_density(pos, L),
        "size_hist": hist.tolist(),
        "bonds_by_pair": bonds_by_pair(types, bonds, K),
    }


def event_totals(form_cnt, break_cnt, swap_cnt) -> dict:
    """§11.2 cumulative reaction event counts (summed over bins and types)."""
    return {"form_events": int(form_cnt.sum()), "break_events": int(break_cnt.sum()),
            "swap_events": int(swap_cnt.sum())}


def excited_by_type(types: np.ndarray, e: np.ndarray, K: int) -> np.ndarray:
    """ADR-0022 (v0.3-draft) observable: number of excited atoms (e = 1) per type (read-only)."""
    return np.bincount(np.asarray(types)[np.asarray(e) != 0], minlength=K).astype(np.int64)


def excitation_totals(xflip_cnt, xform_cnt, xbreak_cnt) -> dict:
    """ADR-0022 cumulative §6.7 event counts: flips up/down, coupled Form/Break."""
    return {"flip_up_events": int(xflip_cnt[:, 0].sum()), "flip_down_events": int(xflip_cnt[:, 1].sum()),
            "xform_events": int(xform_cnt.sum()), "xbreak_events": int(xbreak_cnt.sum())}
