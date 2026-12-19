"""exp-007 amphiphile structure observables. READ-ONLY observation (project law 6, §11.4).

Every input is copied and the copies are marked read-only before use. Nothing here is a law:
these are measurements on snapshots of prebuilt linear amphiphiles (Track A, exp-007).

Molecules are given as index arrays: `head`, `mid`, `end` (atom ids of the head H, the middle
tail bead and the end tail bead of every trimer H–T–T). Tail atoms = the `tail_type` atoms.

1. Lumen lining (`lining`) — the head-lined lumen test of exp-007.
   For an enclosed region R of the ADR-0016 detector run with atoms as walls (grid side h), an
   atom FACES R iff the centre of at least one grid cell of R lies within
   d_face = atom_radius + 1.5·h of the atom centre (minimum image). The empty cells nearest a
   wall atom have centres between atom_radius and atom_radius + h·√2 from it, so d_face picks
   up exactly the first layer of atoms around the empty region (the atoms lining it), plus
   any free molecule floating inside R. The head fraction of R = (# H atoms facing R) /
   (# atoms facing R). R is head-lined iff the head fraction ≥ 0.6.

2. Bilayer order (`bilayer_order`), per trimer m:
   n_m = unit(minimg(x_mid − x_end)) (tail axis, pointing to the head side), α_m its angle.
   Neighbours: trimers m' ≠ m with |minimg(x_mid(m') − x_mid(m))| < r_nb (3σ).
   S₂(m) = mean over neighbours of cos(2(α_m − α_m')) (2D nematic, sign-blind).
   Local tail centroid offset d_m = mean of minimg(x_t − x_mid(m)) over tail atoms t of OTHER
   trimers within r_nb of x_mid(m).
   m is bilayer-ordered iff it has ≥ 2 neighbours, S₂(m) ≥ 0.5 and n_m · d_m < 0 (its head
   points away from the local tail density). Bilayer order = ordered trimers / all trimers.

3. Clusters (`clusters`): trimers m, m' are linked iff some tail atom of m and some tail atom
   of m' are closer than r_link (1.5σ, inside the attraction range). Connected components
   with ≥ 3 trimers are clusters (smaller ones are "free"). Each cluster is unwrapped by BFS
   over its links (minimum-image steps between middle beads); it WRAPS if a link closes with
   a displacement that differs from the BFS lift (a non-contractible loop). Shape: gyration
   tensor of its unwrapped atom positions, eigenvalues λ1 ≥ λ2, asphericity
   A = (λ1 − λ2)/(λ1 + λ2). Classes (first that applies):
     closed     some atom of the cluster faces a vesicle region (head-lined lumen) in the
                same snapshot;
     strip      wraps, or A ≥ 0.5;
     micelle    A < 0.5 and ≤ 25 trimers;
     aggregate  A < 0.5 and > 25 trimers.
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

HEAD_FRACTION_MIN = 0.6
R_NB = 3.0
S2_MIN = 0.5
R_LINK = 1.5
MICELLE_MAX = 25
ASPH_STRIP = 0.5


def _ro(a, dtype):
    b = np.array(a, dtype=dtype, copy=True)
    b.setflags(write=False)
    return b


def _mi(d, L):
    return d - L * np.rint(d / L)


# ------------------------------------------------------------------ 1. lumen lining

@njit(cache=True)
def _facing(pos, comp_grid, n, h, L, dface, ncomp):
    N = pos.shape[0]
    out = np.zeros((N, ncomp), dtype=np.uint8)
    m = int(math.ceil(dface / h)) + 1
    d2 = dface * dface
    for i in range(N):
        cx = int(math.floor(pos[i, 0] / h)) % n
        cy = int(math.floor(pos[i, 1] / h)) % n
        for oy in range(-m, m + 1):
            gy = (cy + oy) % n
            for ox in range(-m, m + 1):
                gx = (cx + ox) % n
                q = comp_grid[gy * n + gx]
                if q < 0 or out[i, q]:
                    continue
                dx = (gx + 0.5) * h - pos[i, 0]
                dy = (gy + 0.5) * h - pos[i, 1]
                dx -= L * np.rint(dx / L)
                dy -= L * np.rint(dy / L)
                if dx * dx + dy * dy <= d2:
                    out[i, q] = 1
    return out


def lining(pos, types, det, L, head_type=0, atom_radius=0.5):
    """Facing matrix and head fraction of every compartment of an atoms-as-walls detection.
    Returns (facing uint8[N, m], list of {n_facing, n_facing_head, head_fraction})."""
    pos = np.mod(_ro(pos, np.float64), float(L))
    types = _ro(types, np.int64)
    m = len(det["compartments"])
    n, h = det["params"]["n"], det["params"]["h"]
    if m == 0:
        return np.zeros((pos.shape[0], 0), dtype=np.uint8), []
    cg = _ro(det["_comp_grid"], np.int64)
    fac = _facing(pos, cg, int(n), float(h), float(L), float(atom_radius + 1.5 * h), m)
    out = []
    for q in range(m):
        idx = np.nonzero(fac[:, q])[0]
        nh = int((types[idx] == head_type).sum())
        out.append({"n_facing": int(len(idx)), "n_facing_head": nh,
                    "head_fraction": float(nh / len(idx)) if len(idx) else 0.0})
    return fac, out


def vesicles(pos, types, bonds, L, *, head_type=0, spacing=0.25, min_area=30.0,
             head_fraction_min=HEAD_FRACTION_MIN):
    """ADR-0016 detector with atoms as walls + the head-lined lumen test.

    Returns {"det": detection (all enclosed regions ≥ min_area), "lining": per region,
    "vesicle_idx": indices of head-lined regions, "frame": a detect-like dict holding only the
    vesicles (for compartments.track), "facing": uint8[N, m]}."""
    from .compartments import detect
    det = detect(pos, types, bonds, L, spacing=spacing, min_area=min_area, atoms_block=True,
                 molecules=False)
    fac, lin = lining(pos, types, det, L, head_type)
    for c, l in zip(det["compartments"], lin):
        c.update(l)
    vi = [q for q, l in enumerate(lin) if l["n_facing"] > 0 and l["head_fraction"] >= head_fraction_min]
    grid = np.full_like(det["_comp_grid"], -1)
    for new, old in enumerate(vi):
        grid[det["_comp_grid"] == old] = new
    frame = {"compartments": [det["compartments"][q] for q in vi], "_comp_grid": grid}
    return {"det": det, "lining": lin, "vesicle_idx": vi, "frame": frame, "facing": fac}


# ------------------------------------------------------------------ 2. bilayer order

def bilayer_order(pos, head, mid, end, tail_atoms, L, r_nb=R_NB, s2_min=S2_MIN):
    """Per-trimer bilayer order (module docstring). Returns (fraction ordered, ordered bool[M],
    S2 float[M], n_neighbours int[M])."""
    L = float(L)
    pos = _ro(pos, np.float64)
    head, mid, end = (_ro(a, np.int64) for a in (head, mid, end))
    tail_atoms = _ro(tail_atoms, np.int64)
    M = len(mid)
    xm = pos[mid]
    nvec = _mi(xm - pos[end], L)
    nvec = nvec / np.linalg.norm(nvec, axis=1)[:, None]
    alpha = np.arctan2(nvec[:, 1], nvec[:, 0])
    d = _mi(xm[None, :, :] - xm[:, None, :], L)
    r2 = (d ** 2).sum(-1)
    nb = (r2 < r_nb * r_nb)
    np.fill_diagonal(nb, False)
    nn = nb.sum(1)
    c2 = np.cos(2.0 * (alpha[:, None] - alpha[None, :]))
    S2 = np.where(nn > 0, (c2 * nb).sum(1) / np.maximum(nn, 1), 0.0)
    owner = np.full(pos.shape[0], -1, dtype=np.int64)
    owner[mid] = np.arange(M)
    owner[end] = np.arange(M)
    xt = pos[tail_atoms]
    dt = _mi(xt[None, :, :] - xm[:, None, :], L)                      # [M, n_tail, 2]
    near = ((dt ** 2).sum(-1) < r_nb * r_nb) & (owner[tail_atoms][None, :] != np.arange(M)[:, None])
    cnt = near.sum(1)
    dbar = (dt * near[:, :, None]).sum(1) / np.maximum(cnt, 1)[:, None]
    away = ((nvec * dbar).sum(1) < 0.0) & (cnt > 0)
    ordered = (nn >= 2) & (S2 >= s2_min) & away
    return float(ordered.mean()) if M else 0.0, ordered, S2, nn


# ------------------------------------------------------------------ 3. clusters

def clusters(pos, head, mid, end, L, facing_vesicle=None, r_link=R_LINK, return_labels=False):
    """Trimer clusters and shape classes (module docstring). facing_vesicle: bool[N] (atoms
    facing a vesicle region in this snapshot) or None. Returns a list of clusters
    {n_trimers, wraps, asphericity, cls} (≥ 3 trimers) and the number of free trimers; with
    return_labels also int[M]: the index of each trimer's cluster in that list, −1 if free."""
    L = float(L)
    pos = _ro(pos, np.float64)
    head, mid, end = (_ro(a, np.int64) for a in (head, mid, end))
    M = len(mid)
    tails = np.concatenate([mid, end])
    tmol = np.concatenate([np.arange(M), np.arange(M)])
    d = _mi(pos[tails][None, :, :] - pos[tails][:, None, :], L)
    close = (d ** 2).sum(-1) < r_link * r_link
    ii, jj = np.nonzero(close)
    a, b = tmol[ii], tmol[jj]
    keep = a < b
    links = np.unique(np.stack([a[keep], b[keep]], 1), axis=0) if keep.any() else np.zeros((0, 2), np.int64)
    adj = [[] for _ in range(M)]
    for x, y in links:
        adj[x].append(y)
        adj[y].append(x)
    seen = np.full(M, -1)
    lift = np.zeros((M, 2))
    out = []
    nfree = 0
    labels = np.full(M, -1, dtype=np.int64)
    xm = pos[mid]
    for s in range(M):
        if seen[s] >= 0:
            continue
        comp = [s]
        seen[s] = s
        lift[s] = xm[s]
        wraps = False
        k = 0
        while k < len(comp):
            u = comp[k]
            k += 1
            for v in adj[u]:
                step = _mi(xm[v] - xm[u], L)
                if seen[v] < 0:
                    seen[v] = s
                    lift[v] = lift[u] + step
                    comp.append(v)
                elif np.abs(lift[v] - (lift[u] + step)).max() > 0.5 * L:
                    wraps = True
        if len(comp) < 3:
            nfree += len(comp)
            continue
        cm = np.array(comp)
        labels[cm] = len(out)
        pts = np.concatenate([lift[cm], lift[cm] + _mi(pos[head[cm]] - xm[cm], L),
                              lift[cm] + _mi(pos[end[cm]] - xm[cm], L)])
        g = np.cov(pts.T, bias=True)
        ev = np.sort(np.linalg.eigvalsh(g))[::-1]
        A = float((ev[0] - ev[1]) / (ev[0] + ev[1])) if ev.sum() > 0 else 0.0
        closed = False
        if facing_vesicle is not None:
            closed = bool(facing_vesicle[np.concatenate([head[cm], mid[cm], end[cm]])].any())
        if closed:
            cls = "closed"
        elif wraps or A >= ASPH_STRIP:
            cls = "strip"
        elif len(comp) <= MICELLE_MAX:
            cls = "micelle"
        else:
            cls = "aggregate"
        out.append({"n_trimers": int(len(comp)), "wraps": bool(wraps), "asphericity": A, "cls": cls})
    if return_labels:
        return out, int(nfree), labels
    return out, int(nfree)
