"""§11.3 compartment detector. READ-ONLY observation (project law 6, §11.4).

Spec §11.3: "rasterise bonds as walls on a 0.5σ grid and flood-fill from outside. Enclosed
regions ≥ 20σ² are candidates, tracked by overlap, with interior composition compared to the
exterior." This module implements that, plus the robustness choices below. Every input is
copied and the copies are marked read-only before any kernel sees them (numba then refuses to
compile a write into them), so the detector cannot change simulation state.

Grid
  n = ceil(L / spacing) cells per side, cell side h = L / n ≤ spacing (default 0.5σ), so the
  grid tiles the torus exactly. Cell (ix, iy) is the closed square [ix·h, (ix+1)·h] × [...];
  flat index iy·n + ix.

Walls: conservative ("closed supercover") rasterisation
  Each bond i–j is the segment from x_i to x_i + d_ij (d_ij = minimum-image displacement,
  §1.2). A cell is a wall if its CLOSED square, inflated by 1e-7·h for floating-point safety,
  intersects the segment (bounding-box overlap + separating-axis test on the segment normal).
  The supercover of a segment is a 4-connected chain of cells, and the chains of two bonds
  that share an atom share the cell(s) containing that atom, so a bonded path is a
  4-connected wall chain.

Empty space: 8-connected by default (`connectivity=8`; 4 is available)
  Leak-proof for every angle: the centre-to-centre polyline Γ of a 4-connected wall chain
  lies in the interior of the union of its wall squares, while an 8-connected empty path
  (centre → edge midpoint or corner → centre) lies in the union of empty squares; the two
  can't meet. Γ stays within about one cell of the bond polygon, so a closed bonded loop that
  is contractible on the torus always separates its inside from its outside. This is the
  (4, 8) duality of digital topology. Diagonal bonds can't leak.
  Gap resolution (measured, tests/test_compartments.py): a gap between two unbonded wall
  ends can only be sealed when their cells are 4-adjacent, i.e. for a gap < h·√5 (1.118σ at
  h = 0.5σ). An exactly 1σ gap (one bond missing from a ring) is sealed in about 1.6% of
  orientations at h = 0.5σ and never at h = 0.25σ. With connectivity=4, diagonal wall
  contacts also seal: about 20% of 1σ gaps close at h = 0.5σ (seals up to ~1.4σ), so 4 is
  stricter about walls but worse at seeing gaps. The spec's 0.5σ grid is at its resolution
  limit for 1σ gaps. Callers that care should repeat with spacing=0.25 (the scanner does).
  Walls are 1–2 cells thick, so measured interior areas are smaller than the polygon area
  by about perimeter × h/2. `area` is the empty-cell area actually enclosed (the quantity
  compared with min_area). `area_est` = area + h²/2 per wall cell bordering the region, an
  estimate of the area inside the wall's centre line.

Atoms as walls (optional, `atoms_block`, default False; spec walls are bonds only)
  atoms_block=True ("all") or "bonded" (only atoms with ≥ 1 bond): those atoms additionally
  block the cells whose closed square meets their disk of radius `atom_radius` (default
  0.5σ = hard-core radius), same conservative rule. Then two atoms in
  contact (centre distance ≤ 2·atom_radius) are sealed together, and surface gaps narrower
  than about one cell are often sealed too. This is a "near-closed" indicator, not a
  compartment criterion: it counts regions that would be enclosed if packed atoms counted
  as membrane. Caveat (measured on exp-002/003 final states): at density 0.4 and h = 0.5σ
  the conservative disks block 55–70% of the area, often past the percolation point of the
  empty space; then no empty region wraps (`exterior_percolates` False), the "exterior" is
  merely the largest void and every other void of a foam-like dense phase is counted.
  Results with exterior_percolates False are not evidence of enclosures.

Exterior on a torus
  There is no "outside" on a torus. Empty cells are labelled into connected components by
  BFS with periodic wrap; during the BFS each cell carries an integer lift (how many times
  the path wrapped in x and y). A non-tree edge whose lifts disagree proves the component
  contains a non-contractible loop: the component "wraps". Exterior = the largest component
  ∪ every wrapping component. Every other component is enclosed; enclosed components with
  area ≥ min_area (default 20σ²) are compartments, smaller ones are "pockets".

Atoms and regions
  For each wall source (a bond, or in atoms_block mode also an atom disk) we collect the
  labels of empty cells adjacent (same connectivity) to its wall cells. An atom "touches" the groups adjacent
  to its incident bonds (and its own disk); a free atom in an empty cell touches that
  cell's group. Groups are: exterior (all exterior components merged), each compartment,
  each pocket. Atoms buried in walls touch whatever groups appear in the nearest ring of
  cells (radius ≤ 4) that contains empty cells.
    interior atoms of R = atoms touching only R;
    boundary atoms of R = atoms touching R and at least one other group;
    exterior atoms      = atoms touching only the exterior.
  A dangling chain inside R therefore counts as interior; a ring wall counts as boundary.
  Boundary molecule identity = §11.1 WL hashes (observe.molecule_hashes).

Composition test
  2×K contingency G-test (interior vs exterior counts by type), p from the χ² tail with
  (K_present − 1) degrees of freedom. Unreliable for small interior counts; counts are
  reported alongside.

Tracking
  Compartments in consecutive snapshots are matched when the Jaccard index of their
  interior cell sets is ≥ 0.3 (same grid: L is fixed within a run). Tracks continue through
  one-to-one matches; one-to-many is a split and many-to-one a merge (both start new tracks
  that record their parents); no match is a birth or death. See `track`.
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

from .observe import components, molecule_hashes

DEFAULT_SPACING = 0.5
DEFAULT_MIN_AREA = 20.0
DEFAULT_ATOM_RADIUS = 0.5
DEFAULT_JACCARD = 0.3
DEFAULT_CONNECTIVITY = 8
_EPS_REL = 1e-7


# ---------------------------------------------------------------- read-only inputs

def _ro(a, dtype):
    """A private read-only copy of an input array (law 6: never touch the caller's data)."""
    c = np.array(a, dtype=dtype, copy=True, order="C")
    c.setflags(write=False)
    return c


def bond_list(bonds):
    """Unique bonds (i < j) from an [N, 4] partner table (−1 padded). Asymmetric rows are
    tolerated: a bond listed by either end counts."""
    i, s = np.nonzero(bonds >= 0)
    j = bonds[i, s].astype(np.int64)
    i = i.astype(np.int64)
    a = np.minimum(i, j)
    b = np.maximum(i, j)
    keep = a != b
    key = np.unique(a[keep] * bonds.shape[0] + b[keep])
    return key // bonds.shape[0], key % bonds.shape[0]


# ---------------------------------------------------------------- rasterisation kernels

@njit(cache=True)
def _seg_cells(x0, y0, dx, dy, n, h, eps, out, k, write):
    """Closed-supercover cells of the segment (x0,y0)→(x0+dx,y0+dy). Appends flat indices to
    out[k:] when write is True; returns the new k (count when write is False)."""
    x1 = x0 + dx
    y1 = y0 + dy
    ix0 = int(math.floor((min(x0, x1) - eps) / h))
    ix1 = int(math.floor((max(x0, x1) + eps) / h))
    iy0 = int(math.floor((min(y0, y1) - eps) / h))
    iy1 = int(math.floor((max(y0, y1) + eps) / h))
    nx = -dy
    ny = dx
    for iy in range(iy0, iy1 + 1):
        cy0 = iy * h - eps
        cy1 = (iy + 1) * h + eps
        for ix in range(ix0, ix1 + 1):
            cx0 = ix * h - eps
            cx1 = (ix + 1) * h + eps
            c00 = nx * (cx0 - x0) + ny * (cy0 - y0)
            c10 = nx * (cx1 - x0) + ny * (cy0 - y0)
            c01 = nx * (cx0 - x0) + ny * (cy1 - y0)
            c11 = nx * (cx1 - x0) + ny * (cy1 - y0)
            lo = min(min(c00, c10), min(c01, c11))
            hi = max(max(c00, c10), max(c01, c11))
            if lo > 0.0 or hi < 0.0:
                continue
            if write:
                out[k] = (iy % n) * n + (ix % n)
            k += 1
    return k


@njit(cache=True)
def _disk_cells(x, y, r, n, h, eps, out, k, write):
    """Cells whose closed square meets the closed disk of radius r at (x, y)."""
    ix0 = int(math.floor((x - r - eps) / h))
    ix1 = int(math.floor((x + r + eps) / h))
    iy0 = int(math.floor((y - r - eps) / h))
    iy1 = int(math.floor((y + r + eps) / h))
    rr = (r + eps) * (r + eps)
    for iy in range(iy0, iy1 + 1):
        ddy = max(iy * h - y, 0.0, y - (iy + 1) * h)
        for ix in range(ix0, ix1 + 1):
            ddx = max(ix * h - x, 0.0, x - (ix + 1) * h)
            if ddx * ddx + ddy * ddy > rr:
                continue
            if write:
                out[k] = (iy % n) * n + (ix % n)
            k += 1
    return k


@njit(cache=True)
def _bond_cells(pos, i, j, L, n, h, eps, out, k, write):
    xi = pos[i, 0]
    yi = pos[i, 1]
    dx = pos[j, 0] - xi
    dy = pos[j, 1] - yi
    hL = 0.5 * L
    if dx > hL:                      # §1.2 minimum image, as world.min_image
        dx -= L
    elif dx < -hL:
        dx += L
    if dy > hL:
        dy -= L
    elif dy < -hL:
        dy += L
    return _seg_cells(xi, yi, dx, dy, n, h, eps, out, k, write)


@njit(cache=True)
def _raster(pos, bi, bj, L, n, h, atoms_block, amask, rad):
    """CSR list of wall cells per source. Sources 0..nb-1 are bonds, then (if atoms_block)
    one source per atom (no cells unless amask[atom]). Returns (start[nsrc+1], cells)."""
    nb = bi.shape[0]
    N = pos.shape[0]
    nsrc = nb + (N if atoms_block else 0)
    eps = _EPS_REL * h
    start = np.zeros(nsrc + 1, dtype=np.int64)
    dummy = np.zeros(1, dtype=np.int64)
    for b in range(nb):
        start[b + 1] = _bond_cells(pos, bi[b], bj[b], L, n, h, eps, dummy, 0, False)
    if atoms_block:
        for a in range(N):
            if amask[a]:
                start[nb + a + 1] = _disk_cells(pos[a, 0], pos[a, 1], rad, n, h, eps, dummy, 0, False)
    for s in range(nsrc):
        start[s + 1] += start[s]
    cells = np.empty(start[nsrc], dtype=np.int64)
    for b in range(nb):
        _bond_cells(pos, bi[b], bj[b], L, n, h, eps, cells, start[b], True)
    if atoms_block:
        for a in range(N):
            if amask[a]:
                _disk_cells(pos[a, 0], pos[a, 1], rad, n, h, eps, cells, start[nb + a], True)
    return start, cells


# ---------------------------------------------------------------- torus labelling

_OFF_X = np.array([1, -1, 0, 0, 1, -1, 1, -1], dtype=np.int64)
_OFF_Y = np.array([0, 0, 1, -1, 1, 1, -1, -1], dtype=np.int64)


@njit(cache=True)
def _label_torus(wall, n, conn, offx, offy):
    """conn-connected (4 or 8) components of empty cells on the n×n torus, with lifts.
    Returns (lab[n*n] (−1 = wall), sizes[nl], wraps[nl])."""
    N2 = n * n
    lab = np.full(N2, -1, dtype=np.int32)
    lx = np.zeros(N2, dtype=np.int32)
    ly = np.zeros(N2, dtype=np.int32)
    queue = np.empty(N2, dtype=np.int64)
    sizes = np.zeros(N2, dtype=np.int64)
    wraps = np.zeros(N2, dtype=np.bool_)
    nl = 0
    for s in range(N2):
        if wall[s] or lab[s] >= 0:
            continue
        lab[s] = nl
        lx[s] = 0
        ly[s] = 0
        head = 0
        tail = 1
        queue[0] = s
        w = False
        while head < tail:
            c = queue[head]
            head += 1
            x = c % n
            y = c // n
            for q in range(conn):
                xx = x + offx[q]
                yy = y + offy[q]
                ox = 0
                oy = 0
                if xx == n:
                    xx = 0
                    ox = 1
                elif xx < 0:
                    xx = n - 1
                    ox = -1
                if yy == n:
                    yy = 0
                    oy = 1
                elif yy < 0:
                    yy = n - 1
                    oy = -1
                nb = yy * n + xx
                if wall[nb]:
                    continue
                ex = lx[c] + ox
                ey = ly[c] + oy
                if lab[nb] < 0:
                    lab[nb] = nl
                    lx[nb] = ex
                    ly[nb] = ey
                    queue[tail] = nb
                    tail += 1
                elif lx[nb] != ex or ly[nb] != ey:
                    w = True
        sizes[nl] = tail
        wraps[nl] = w
        nl += 1
    return lab, sizes[:nl].copy(), wraps[:nl].copy()


@njit(cache=True)
def _source_adjacency(start, cells, grp, n, conn, offx, offy):
    """(source, group) pairs: groups of empty cells conn-adjacent to each source's wall
    cells, deduplicated per source."""
    nsrc = start.shape[0] - 1
    ps = np.empty(conn * cells.shape[0] + 1, dtype=np.int64)
    pg = np.empty(conn * cells.shape[0] + 1, dtype=np.int64)
    m = 0
    seen = np.empty(64, dtype=np.int64)
    for s in range(nsrc):
        ns = 0
        for k in range(start[s], start[s + 1]):
            c = cells[k]
            x = c % n
            y = c // n
            for q in range(conn):
                nb = ((y + offy[q] + n) % n) * n + (x + offx[q] + n) % n
                g = grp[nb]
                if g < 0:
                    continue
                dup = False
                for t in range(ns):
                    if seen[t] == g:
                        dup = True
                        break
                if dup:
                    continue
                if ns < 64:
                    seen[ns] = g
                    ns += 1
                ps[m] = s
                pg[m] = g
                m += 1
    return ps[:m].copy(), pg[:m].copy()


@njit(cache=True)
def _ring_groups(atoms, pos, grp, n, h, maxr):
    """For atoms buried in walls: groups present in the nearest square ring (radius 1..maxr
    cells) around the atom's cell that contains empty cells."""
    ps = []
    pg = []
    for t in range(atoms.shape[0]):
        a = atoms[t]
        cx = int(pos[a, 0] / h) % n
        cy = int(pos[a, 1] / h) % n
        for r in range(1, maxr + 1):
            found = False
            for oy in range(-r, r + 1):
                for ox in range(-r, r + 1):
                    if max(abs(ox), abs(oy)) != r:
                        continue
                    g = grp[((cy + oy) % n) * n + (cx + ox) % n]
                    if g >= 0:
                        ps.append(a)
                        pg.append(g)
                        found = True
            if found:
                break
    out_a = np.empty(len(ps), dtype=np.int64)
    out_g = np.empty(len(pg), dtype=np.int64)
    for k in range(len(ps)):
        out_a[k] = ps[k]
        out_g[k] = pg[k]
    return out_a, out_g


# ---------------------------------------------------------------- statistics helpers

def _gammaincc(a: float, x: float) -> float:
    """Regularised upper incomplete gamma Q(a, x) (Numerical Recipes gser/gcf)."""
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(1000):
            ap += 1.0
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-15:
                break
        return max(0.0, 1.0 - s * math.exp(-x + a * math.log(x) - math.lgamma(a)))
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    hh = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        de = d * c
        hh *= de
        if abs(de - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * hh


def chi2_sf(x: float, dof: int) -> float:
    if dof <= 0:
        return 1.0
    return _gammaincc(0.5 * dof, 0.5 * x)


def g_test(inside: np.ndarray, outside: np.ndarray) -> dict:
    """2×K contingency G-test of interior vs exterior type counts."""
    obs = np.vstack([inside, outside]).astype(np.float64)
    keep = obs.sum(axis=0) > 0
    obs = obs[:, keep]
    tot = obs.sum()
    if obs.shape[1] < 2 or obs[0].sum() == 0 or obs[1].sum() == 0:
        return {"G": 0.0, "dof": 0, "p": 1.0}
    exp = np.outer(obs.sum(axis=1), obs.sum(axis=0)) / tot
    m = obs > 0
    G = float(2.0 * np.sum(obs[m] * np.log(obs[m] / exp[m])))
    dof = obs.shape[1] - 1
    return {"G": G, "dof": int(dof), "p": float(chi2_sf(G, dof))}


# ---------------------------------------------------------------- the detector

def grid_size(L: float, spacing: float = DEFAULT_SPACING):
    n = int(math.ceil(L / spacing - 1e-12))
    return n, L / n


def detect(pos, types, bonds, L, *, spacing=DEFAULT_SPACING, min_area=DEFAULT_MIN_AREA,
           atoms_block=False, atom_radius=DEFAULT_ATOM_RADIUS, connectivity=DEFAULT_CONNECTIVITY, K=None,
           molecules=True, keep_grid=True) -> dict:
    """§11.3 compartments of one configuration. Inputs are copied and never written.

    Returns a dict with grid/region statistics and `compartments`: a list of dicts with
    area, centroid, interior and boundary atom ids, compositions and boundary molecules.
    Keys starting with "_" hold numpy arrays (cell lists, label grid) for tracking and are
    dropped by `to_json`.
    """
    L = float(L)
    pos = np.mod(_ro(pos, np.float64), L)        # np.mod returns a new array
    pos.setflags(write=False)
    types = _ro(types, np.int64)
    bonds = _ro(bonds, np.int64)
    N = pos.shape[0]
    K = int(K) if K is not None else (int(types.max()) + 1 if N else 1)
    n, h = grid_size(L, spacing)
    cell_area = h * h

    bi, bj = bond_list(bonds)
    bi.setflags(write=False)
    bj.setflags(write=False)
    conn = int(connectivity)
    if conn not in (4, 8):
        raise ValueError("connectivity must be 4 or 8")
    if atoms_block not in (False, True, "all", "bonded"):
        raise ValueError("atoms_block must be False, True/'all' or 'bonded'")
    ab_mode = "none" if atoms_block is False else ("bonded" if atoms_block == "bonded" else "all")
    amask = (bonds >= 0).any(axis=1) if ab_mode == "bonded" else np.ones(N, dtype=np.bool_)
    start, cells = _raster(pos, bi, bj, L, n, h, ab_mode != "none", amask, float(atom_radius))
    wall = np.zeros(n * n, dtype=np.bool_)
    wall[cells] = True
    lab, sizes, wraps = _label_torus(wall, n, conn, _OFF_X, _OFF_Y)
    nl = len(sizes)

    # exterior = largest ∪ wrapping components
    is_ext = wraps.copy()
    if nl:
        is_ext[int(np.argmax(sizes))] = True
    areas = sizes * cell_area
    enclosed = ~is_ext
    is_comp = enclosed & (areas >= min_area)
    comp_ids = np.nonzero(is_comp)[0]
    order = np.argsort(-sizes[comp_ids], kind="stable")      # biggest first
    comp_ids = comp_ids[order]
    pocket_ids = np.nonzero(enclosed & ~is_comp)[0]

    # groups: 0 = exterior, 1..m = compartments, m+1.. = pockets
    m = len(comp_ids)
    lab2grp = np.zeros(nl, dtype=np.int64)
    lab2grp[comp_ids] = 1 + np.arange(m)
    lab2grp[pocket_ids] = 1 + m + np.arange(len(pocket_ids))
    grp = np.where(lab >= 0, lab2grp[np.maximum(lab, 0)], -1)
    ngrp = 1 + m + len(pocket_ids)

    # atom ↔ group contacts
    ps, pg = _source_adjacency(start, cells, grp, n, conn, _OFF_X, _OFF_Y)
    nb = len(bi)
    isb = ps < nb
    pa = [bi[ps[isb]], bj[ps[isb]], ps[~isb] - nb]
    pgg = [pg[isb], pg[isb], pg[~isb]]
    ac = (np.floor(pos[:, 1] / h).astype(np.int64) % n) * n + (np.floor(pos[:, 0] / h).astype(np.int64) % n)
    own = grp[ac]
    free_in_empty = own >= 0
    pa.append(np.nonzero(free_in_empty)[0])
    pgg.append(own[free_in_empty])
    pa = np.concatenate(pa)
    pgg = np.concatenate(pgg)
    has = np.zeros(N, dtype=bool)
    has[pa] = True
    buried = np.nonzero(~has)[0]
    if len(buried):
        ba, bg = _ring_groups(buried, pos, grp, n, h, 4)
        pa = np.concatenate([pa, ba])
        pgg = np.concatenate([pgg, bg])
    key = np.unique(pa * ngrp + pgg)
    ka = key // ngrp
    kg = key % ngrp
    ntouch = np.bincount(ka, minlength=N)
    single = ntouch[ka] == 1
    unassigned = int((ntouch == 0).sum())

    def counts(ids):
        return np.bincount(types[ids], minlength=K)[:K] if len(ids) else np.zeros(K, dtype=np.int64)

    ext_atoms = ka[single & (kg == 0)]
    ext_counts = counts(ext_atoms)

    # molecule identity (§11.1)
    if molecules and N:
        comp = components(bonds)
        roots, msizes, hashes = molecule_hashes(types, bonds, comp)
        root_size = dict(zip(roots.tolist(), msizes.tolist()))
        root_hash = dict(zip(roots.tolist(), hashes.tolist()))
    degree = (bonds >= 0).sum(axis=1)

    # per-compartment cells
    order_cells = np.argsort(lab, kind="stable")
    lab_sorted = lab[order_cells]
    cstart = np.searchsorted(lab_sorted, np.arange(nl + 1))
    ix = (np.arange(n * n) % n + 0.5) * h
    iy = (np.arange(n * n) // n + 0.5) * h

    comps = []
    comp_grid = np.full(n * n, -1, dtype=np.int32)
    for q, cid in enumerate(comp_ids):
        g = q + 1
        cl = order_cells[cstart[cid]:cstart[cid + 1]]
        comp_grid[cl] = q
        th_x = 2 * np.pi * ix[cl] / L
        th_y = 2 * np.pi * iy[cl] / L
        cxm = (math.atan2(np.sin(th_x).mean(), np.cos(th_x).mean()) / (2 * np.pi) * L) % L
        cym = (math.atan2(np.sin(th_y).mean(), np.cos(th_y).mean()) / (2 * np.pi) * L) % L
        inside = np.sort(ka[single & (kg == g)])
        bnd = np.sort(ka[(~single) & (kg == g)])
        in_counts = counts(inside)
        cx_, cy_ = cl % n, cl // n
        nbr = np.concatenate([((cy_ + oy) % n) * n + (cx_ + ox) % n
                              for ox, oy in zip(_OFF_X[:conn], _OFF_Y[:conn])])
        rim = np.unique(nbr[wall[nbr]])
        rec = {
            "area": float(len(cl) * cell_area),
            "area_est": float((len(cl) + 0.5 * len(rim)) * cell_area),
            "n_cells": int(len(cl)),
            "centroid": [float(cxm), float(cym)],
            "interior_atom_ids": inside.tolist(),
            "boundary_atom_ids": bnd.tolist(),
            "n_interior_atoms": int(len(inside)),
            "n_boundary_atoms": int(len(bnd)),
            "boundary_bonded_fraction": float((degree[bnd] > 0).mean()) if len(bnd) else 0.0,
            "interior_counts": in_counts.tolist(),
            "interior_density": float(len(inside) / (len(cl) * cell_area)),
            "composition_test": g_test(in_counts, ext_counts),
            "_cells": cl,
        }
        if molecules and N and len(bnd):
            r_of = comp[bnd]
            ur, nin = np.unique(r_of, return_counts=True)
            rec["boundary_molecules"] = [
                {"hash": f"{root_hash[int(r)]:016x}", "size": int(root_size[int(r)]), "atoms_on_boundary": int(c)}
                for r, c in sorted(zip(ur.tolist(), nin.tolist()), key=lambda t: -t[1])]
        else:
            rec["boundary_molecules"] = []
        comps.append(rec)

    all_in = np.zeros(K, dtype=np.int64)
    for c in comps:
        all_in += np.asarray(c["interior_counts"])
    ext_area = float(sizes[is_ext].sum() * cell_area) if nl else 0.0
    out = {
        "N": int(N), "L": L, "K": K,
        "params": {"spacing": float(spacing), "h": h, "n": n, "min_area": float(min_area),
                   "connectivity": conn,
                   "atoms_block": ab_mode, "atom_radius": float(atom_radius)},
        "wall_fraction": float(wall.mean()),
        "n_regions": int(nl),
        "n_wrapping": int(wraps.sum()),
        "exterior_percolates": bool(wraps.any()),
        "largest_wraps": bool(wraps[int(np.argmax(sizes))]) if nl else False,
        "exterior_area": ext_area,
        "n_enclosed": int(enclosed.sum()),
        "n_pockets": int(len(pocket_ids)),
        "pocket_area_total": float(sizes[pocket_ids].sum() * cell_area),
        "largest_enclosed_area": float(sizes[enclosed].max() * cell_area) if enclosed.any() else 0.0,
        "n_compartments": int(m),
        "exterior_counts": ext_counts.tolist(),
        "n_exterior_atoms": int(len(ext_atoms)),
        "n_unassigned_atoms": unassigned,
        "pooled_interior_counts": all_in.tolist(),
        "pooled_composition_test": g_test(all_in, ext_counts),
        "compartments": comps,
    }
    if keep_grid:
        out["_comp_grid"] = comp_grid
        out["_label_grid"] = lab.reshape(n, n)
    return out


def detect_both(pos, types, bonds, L, atoms_mode=True, **kw) -> dict:
    """Bond walls only (the §11.3 detector) and bonds + atoms (near-closed indicator;
    atoms_mode = True/"all" or "bonded", passed on as atoms_block).
    `near_closed` counts atoms-as-walls compartments of which less than half the area lies
    inside a bond-wall compartment, i.e. regions that become enclosed only when atoms count
    as walls."""
    kw = dict(kw)
    kw.pop("atoms_block", None)
    rb = detect(pos, types, bonds, L, atoms_block=False, **kw)
    ra = detect(pos, types, bonds, L, atoms_block=atoms_mode, **kw)
    in_bond = rb["_comp_grid"] >= 0
    near = 0
    for c in ra["compartments"]:
        f = float(in_bond[c["_cells"]].mean())
        c["fraction_inside_bond_compartment"] = f
        if f < 0.5:
            near += 1
    return {"bonds": rb, "bonds+atoms": ra, "near_closed": near}


# ---------------------------------------------------------------- tracking over time

def match(prev: dict, cur: dict, jaccard=DEFAULT_JACCARD):
    """Pairs (i, j, J) of compartments of `prev` and `cur` with Jaccard(cells) ≥ jaccard."""
    ma = len(prev["compartments"])
    mb = len(cur["compartments"])
    if ma == 0 or mb == 0:
        return []                   # (results without compartments may drop their grids)
    ga = prev["_comp_grid"]
    gb = cur["_comp_grid"]
    if ga.shape != gb.shape:
        raise ValueError("snapshots on different grids (L changed?)")
    both = (ga >= 0) & (gb >= 0)
    inter = np.bincount(ga[both].astype(np.int64) * mb + gb[both], minlength=ma * mb).reshape(ma, mb)
    na = np.array([c["n_cells"] for c in prev["compartments"]])
    nb = np.array([c["n_cells"] for c in cur["compartments"]])
    J = inter / (na[:, None] + nb[None, :] - inter)
    ii, jj = np.nonzero(J >= jaccard)
    return [(int(i), int(j), float(J[i, j])) for i, j in zip(ii, jj)]


def track(frames, jaccard=DEFAULT_JACCARD) -> dict:
    """Lineage of compartments over a list of (step, detect-result) in time order.

    Returns {"tracks": [...], "events": [...], "matches": [...]}. A track is a maximal chain of
    one-to-one matches. Each track records first/last step, number of snapshots, parent and
    child tracks, how it started ("initial", "birth", "split", "merge", "split+merge") and how
    it ended ("censored" at the last snapshot, "death", "split", "merge"). `lifetime` =
    last_step − first_step; it is censored (a lower bound) when the track starts at the first
    or ends at the last snapshot.
    """
    tracks = []
    events = []
    matches = []
    prev_tid = None
    for f, (step, res) in enumerate(frames):
        m = len(res["compartments"])
        tid = [None] * m
        if f == 0:
            for j in range(m):
                tid[j] = len(tracks)
                tracks.append({"track": tid[j], "first_step": step, "last_step": step, "n_snapshots": 1,
                               "start": "initial", "end": None, "parents": [], "children": [],
                               "areas": [res["compartments"][j]["area"]]})
        else:
            pstep, pres = frames[f - 1]
            pr = match(pres, res, jaccard)
            matches.append({"from_step": pstep, "to_step": step,
                            "pairs": [[i, j, round(J, 4)] for i, j, J in pr]})
            succ = {}
            pred = {}
            for i, j, _ in pr:
                succ.setdefault(i, []).append(j)
                pred.setdefault(j, []).append(i)
            for j in range(m):
                ps = pred.get(j, [])
                if len(ps) == 1 and len(succ[ps[0]]) == 1:
                    t = tracks[prev_tid[ps[0]]]
                    t["last_step"] = step
                    t["n_snapshots"] += 1
                    t["areas"].append(res["compartments"][j]["area"])
                    tid[j] = t["track"]
                    continue
                kinds = []
                if len(ps) >= 2:
                    kinds.append("merge")
                if any(len(succ[p]) >= 2 for p in ps):
                    kinds.append("split")
                start = "+".join(kinds) if kinds else "birth"
                tid[j] = len(tracks)
                parents = sorted({prev_tid[p] for p in ps})
                tracks.append({"track": tid[j], "first_step": step, "last_step": step, "n_snapshots": 1,
                               "start": start, "end": None, "parents": parents, "children": [],
                               "areas": [res["compartments"][j]["area"]]})
                for p in parents:
                    if tid[j] not in tracks[p]["children"]:
                        tracks[p]["children"].append(tid[j])
            for i in range(len(pres["compartments"])):
                s = succ.get(i, [])
                t = tracks[prev_tid[i]]
                if len(s) == 0:
                    t["end"] = "death"
                elif len(s) >= 2:
                    t["end"] = "split"
                    events.append({"type": "split", "from_step": pstep, "to_step": step,
                                   "parent": t["track"], "children": sorted(tid[k] for k in s)})
                elif len(pred[s[0]]) >= 2:
                    t["end"] = "merge"
            for j in range(m):
                ps = pred.get(j, [])
                if len(ps) >= 2:
                    events.append({"type": "merge", "from_step": pstep, "to_step": step,
                                   "parents": sorted({prev_tid[p] for p in ps}), "child": tid[j]})
                elif len(ps) == 0:
                    events.append({"type": "birth", "step": step, "track": tid[j]})
            for i in range(len(pres["compartments"])):
                if not succ.get(i):
                    events.append({"type": "death", "after_step": pstep, "track": prev_tid[i]})
        prev_tid = tid
    for t in tracks:
        if t["end"] is None:
            t["end"] = "censored"
        t["lifetime"] = t["last_step"] - t["first_step"]
        t["censored"] = bool(t["start"] == "initial" or t["end"] == "censored")
    return {"jaccard": jaccard, "tracks": tracks, "events": events, "matches": matches}


# ---------------------------------------------------------------- output

def to_json(obj):
    """Drop private numpy fields (keys starting with '_') and convert numpy scalars."""
    if isinstance(obj, dict):
        return {k: to_json(v) for k, v in obj.items() if not (isinstance(k, str) and k.startswith("_"))}
    if isinstance(obj, (list, tuple)):
        return [to_json(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    return obj
