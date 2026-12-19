"""World state (§1, §2) and the cell list.

State arrays:
  pos    float64[N, 2]  positions in [0, L)² (§1.2 periodic torus)
  types  int32[N]       atom types, never change (§2.2)
  bonds  int32[N, 4]    bond partners, ascending, padded with −1 (max valence 4, §2.3)

Bond rows are kept sorted ascending with −1 padding at the end. This makes
"uniform random bonded partner" (§6.2) canonical: partner = row[floor(u·deg)].

Cell list: square cells of side L/nc with nc = floor(L / cut), cut =
max(r_c, r_react, r_cat). If nc < 3 we fall back to one cell (all-pairs), so the
3×3 stencil never double-counts. Atoms are counting-sorted by cell, ascending
atom index within a cell. Stencil visit order: v = 0..8, (ox, oy) =
(v % 3 − 1, v // 3 − 1).
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

from .rng import PURPOSE_INIT, derive_key, philox_py

MAXV = 4


@njit(cache=True, inline="always")
def wrap(x, L):
    """§5.1 wrap a coordinate into [0, L)."""
    x = x - L * np.floor(x / L)
    if x >= L:
        x -= L
    if x < 0.0:
        x = 0.0
    return x


@njit(cache=True, inline="always")
def min_image(d, L):
    """§1.2 minimum image for a coordinate difference of two points in [0, L)
    (so |d| < L). Shifts by ±L only when |d| > L/2 strictly (identical to
    d − L·rint(d/L) with round-half-even for that input range)."""
    h = 0.5 * L
    if d > h:
        return d - L
    if d < -h:
        return d + L
    return d


@njit(cache=True, inline="always")
def is_bonded(bonds, i, j):
    for s in range(4):
        if bonds[i, s] == j:
            return True
    return False


@njit(cache=True, inline="always")
def degree(bonds, i):
    n = 0
    for s in range(4):
        if bonds[i, s] >= 0:
            n += 1
    return n


@njit(cache=True)
def add_bond_row(bonds, i, j):
    """Insert j into i's sorted row."""
    n = degree(bonds, i)
    k = n
    while k > 0 and bonds[i, k - 1] > j:
        bonds[i, k] = bonds[i, k - 1]
        k -= 1
    bonds[i, k] = j


@njit(cache=True)
def remove_bond_row(bonds, i, j):
    n = degree(bonds, i)
    k = 0
    while k < n and bonds[i, k] != j:
        k += 1
    while k < n - 1:
        bonds[i, k] = bonds[i, k + 1]
        k += 1
    bonds[i, n - 1] = -1


def n_cells_for(L: float, cut: float) -> int:
    nc = int(math.floor(L / cut))
    return nc if nc >= 3 else 1


@njit(cache=True)
def build_cells(pos, L, nc, cell_of, cell_start, cell_atoms, cell_fill):
    """Counting sort of atoms into cells (stable: ascending index within cell)."""
    N = pos.shape[0]
    cs = L / nc
    ncell = nc * nc
    for c in range(ncell + 1):
        cell_start[c] = 0
    for i in range(N):
        cx = int(pos[i, 0] / cs)
        cy = int(pos[i, 1] / cs)
        if cx >= nc:
            cx = nc - 1
        if cy >= nc:
            cy = nc - 1
        c = cy * nc + cx
        cell_of[i] = c
        cell_start[c + 1] += 1
    for c in range(ncell):
        cell_start[c + 1] += cell_start[c]
    for c in range(ncell):
        cell_fill[c] = cell_start[c]
    for i in range(N):
        c = cell_of[i]
        cell_atoms[cell_fill[c]] = i
        cell_fill[c] += 1


@njit(cache=True, inline="always")
def stencil_cell(c, v, nc):
    """v-th cell (0..8) of the 3×3 stencil around cell c; nc==1 -> cell 0."""
    if nc < 3:
        return 0
    cx = c % nc
    cy = c // nc
    ox = v % 3 - 1
    oy = v // 3 - 1
    return ((cy + oy) % nc) * nc + (cx + ox) % nc


@njit(cache=True, inline="always")
def cell_of_point(x, y, L, nc):
    cs = L / nc
    cx = int(x / cs)
    cy = int(y / cs)
    if cx >= nc:
        cx = nc - 1
    if cy >= nc:
        cy = nc - 1
    return cy * nc + cx


class CellList:
    def __init__(self, N: int, L: float, cut: float):
        self.nc = n_cells_for(L, cut)
        ncell = self.nc * self.nc
        self.cell_of = np.zeros(N, dtype=np.int64)
        self.cell_start = np.zeros(ncell + 1, dtype=np.int64)
        self.cell_atoms = np.zeros(N, dtype=np.int64)
        self.cell_fill = np.zeros(ncell, dtype=np.int64)

    def build(self, pos, L):
        build_cells(pos, L, self.nc, self.cell_of, self.cell_start, self.cell_atoms, self.cell_fill)


def initial_state(type_counts, L: float, run_seed: int):
    """Initial positions: jittered square lattice, random site assignment.

    SPEC-AMBIGUITY: the spec does not define the initial state. We use: no
    bonds; m = ceil(sqrt(N)) lattice of spacing a = L/m; site permutation by
    sorting Philox keys (key(run_seed, INIT), counter (0, site, 0, 0)) as
    (w0<<32|w1, site); atom i (types in blocks: first counts[0] atoms are type 0,
    ...) goes to the i-th site of that order, plus jitter (u − 0.5)·0.2a per
    axis from counter (1, i, 0, 0) (u53 of words (0,1) and (2,3)).
    """
    counts = np.asarray(type_counts, dtype=np.int64)
    N = int(counts.sum())
    types = np.repeat(np.arange(len(counts), dtype=np.int32), counts)
    key = derive_key(run_seed, PURPOSE_INIT)
    m = int(math.ceil(math.sqrt(N)))
    a = L / m
    keys = []
    for s in range(m * m):
        w = philox_py([0, s, 0, 0], key)
        keys.append(((w[0] << 32) | w[1], s))
    keys.sort()
    pos = np.zeros((N, 2), dtype=np.float64)
    for i in range(N):
        s = keys[i][1]
        w = philox_py([1, i, 0, 0], key)
        ux = ((w[0] >> 5) * 67108864.0 + (w[1] >> 6)) / 9007199254740992.0
        uy = ((w[2] >> 5) * 67108864.0 + (w[3] >> 6)) / 9007199254740992.0
        x = ((s % m) + 0.5) * a + (ux - 0.5) * 0.2 * a
        y = ((s // m) + 0.5) * a + (uy - 0.5) * 0.2 * a
        pos[i, 0] = x % L
        pos[i, 1] = y % L
    bonds = -np.ones((N, MAXV), dtype=np.int32)
    return pos, types, bonds


def initial_molecules(template_types, n_mol: int, L: float, run_seed: int, bond_length: float = 1.0,
                      min_dist: float = 1.0, max_attempts: int = 100000, fixed=None, exclude=None):
    """Track A initial state of prebuilt linear molecules (exp-007; RunConfig.init kind "linear").

    SPEC-AMBIGUITY (initial states are not in the spec): n_mol copies of a straight chain
    template_types[0]–template_types[1]–…, consecutive atoms bonded at `bond_length` (all bond
    angles π). Atom id = m·len(template) + k (molecule-major). Molecules are placed one after
    another by random sequential addition: attempt a of molecule m draws, with Philox key
    (run_seed, INIT), counter (2, m, a, 0) -> centre (L·u53(w0, w1), L·u53(w2, w3)) and counter
    (3, m, a, 0) -> orientation 2π·u53(w0, w1); the attempt is accepted iff every new atom is at
    minimum-image distance ≥ min_dist from every atom already placed (min_dist = σ: no core
    overlap, U_rep = 0). Raises if a molecule needs more than max_attempts attempts.
    The lattice initial state (groups 0 and 1 of the same stream) is untouched.
    fixed (exp-007b): positions float[k·len(template), 2] of the first k molecules, placed as
    given (no draws, no checks); random molecules m ≥ k use the counters above with their own m.
    exclude (exp-007b): (cx, cy, R) — random atoms must also be at minimum-image distance > R
    from (cx, cy). Both None = the exp-007 behaviour exactly.
    """
    tt = [int(t) for t in template_types]
    nt = len(tt)
    N = n_mol * nt
    key = derive_key(run_seed, PURPOSE_INIT)
    pos = np.zeros((N, 2), dtype=np.float64)
    types = np.tile(np.asarray(tt, dtype=np.int32), n_mol)
    bonds = -np.ones((N, MAXV), dtype=np.int32)
    nc = max(1, int(math.floor(L / min_dist)))
    cs = L / nc
    grid: dict = {}
    off = (np.arange(nt) - 0.5 * (nt - 1)) * bond_length
    md2 = min_dist * min_dist

    def u53(a, b):
        return ((a >> 5) * 67108864.0 + (b >> 6)) / 9007199254740992.0

    def cell(x, y):
        return (int(x / cs) % nc, int(y / cs) % nc)

    nfix = 0 if fixed is None else len(fixed) // len(tt)
    if fixed is not None:
        assert len(fixed) == nfix * len(tt) and nfix <= n_mol
    for m in range(n_mol):
        if m < nfix:
            new = [(float(fixed[m * nt + k][0]) % L, float(fixed[m * nt + k][1]) % L) for k in range(nt)]
            a = 0
        for a in range(0 if m < nfix else max_attempts):
            w = philox_py([2, m, a, 0], key)
            cx, cy = L * u53(w[0], w[1]), L * u53(w[2], w[3])
            w2 = philox_py([3, m, a, 0], key)
            ang = 2.0 * math.pi * u53(w2[0], w2[1])
            c, s = math.cos(ang), math.sin(ang)
            new = [((cx + o * c) % L, (cy + o * s) % L) for o in off]
            ok = True
            if exclude is not None:
                for x, y in new:
                    ex = x - exclude[0]
                    ey = y - exclude[1]
                    ex -= L * round(ex / L)
                    ey -= L * round(ey / L)
                    if ex * ex + ey * ey <= exclude[2] * exclude[2]:
                        ok = False
                        break
            for x, y in (new if ok else ()):
                gx, gy = cell(x, y)
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for j in grid.get(((gx + dx) % nc, (gy + dy) % nc), ()):
                            ddx = x - pos[j, 0]
                            ddy = y - pos[j, 1]
                            ddx -= L * round(ddx / L)
                            ddy -= L * round(ddy / L)
                            if ddx * ddx + ddy * ddy < md2:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if ok:
                break
        else:
            if m >= nfix:
                raise RuntimeError(f"initial_molecules: molecule {m} not placed in {max_attempts} attempts")
        for k, (x, y) in enumerate(new):
            i = m * nt + k
            pos[i, 0] = x if x < L else 0.0
            pos[i, 1] = y if y < L else 0.0
            grid.setdefault(cell(x, y), []).append(i)
        for k in range(nt - 1):
            i = m * nt + k
            bonds[i, list(bonds[i]).index(-1)] = i + 1
            bonds[i + 1, list(bonds[i + 1]).index(-1)] = i
    for i in range(N):                       # rows ascending (−1 padding last)
        row = sorted(int(x) for x in bonds[i] if x >= 0)
        bonds[i, :] = -1
        bonds[i, :len(row)] = row
    return pos, types, bonds


def vesicle_ring(centre, lumen_radius: float = 6.0, spacing: float = 1.0, bond_length: float = 1.0):
    """exp-007b Track A pre-built 2D bilayer ring of H–T–T trimers (template order H, T, T).

    Head centres of the inner leaflet sit at r1 = lumen_radius + σ/2 (the lumen edge is the
    heads' surface), its tails at r1 + 1, r1 + 2 (bond length 1); the outer leaflet's tails at
    r1 + 3, r1 + 4 and its heads at r1 + 5, so tail ends of the two leaflets meet 1σ apart at
    the mid-line r1 + 2.5. Each leaflet has n = floor(2π r_min / spacing) radial trimers at
    angles 2π k / n (inner) and 2π (k + ½) / n (outer), r_min its innermost bead radius
    (inner: r1, outer: r1 + 3), so the tightest row is spaced ≥ `spacing` and no two atoms
    overlap. Returns (positions float[3·(n_in + n_out), 2] inner leaflet first, info dict)."""
    r1 = lumen_radius + 0.5
    rows = []
    n_in = int(math.floor(2 * math.pi * r1 / spacing))
    n_out = int(math.floor(2 * math.pi * (r1 + 3 * bond_length) / spacing))
    for k in range(n_in):
        a = 2 * math.pi * k / n_in
        u = (math.cos(a), math.sin(a))
        for r in (r1, r1 + bond_length, r1 + 2 * bond_length):
            rows.append((centre[0] + r * u[0], centre[1] + r * u[1]))
    for k in range(n_out):
        a = 2 * math.pi * (k + 0.5) / n_out
        u = (math.cos(a), math.sin(a))
        for r in (r1 + 5 * bond_length, r1 + 4 * bond_length, r1 + 3 * bond_length):
            rows.append((centre[0] + r * u[0], centre[1] + r * u[1]))
    info = {"n_inner": n_in, "n_outer": n_out, "n_membrane": n_in + n_out,
            "r_inner_heads": r1, "r_inner_tails": [r1 + bond_length, r1 + 2 * bond_length],
            "r_outer_tails": [r1 + 3 * bond_length, r1 + 4 * bond_length], "r_outer_heads": r1 + 5 * bond_length,
            "spacing_inner_heads": 2 * math.pi * r1 / n_in,
            "spacing_outer_innermost_tail": 2 * math.pi * (r1 + 3 * bond_length) / n_out,
            "spacing_outer_heads": 2 * math.pi * (r1 + 5 * bond_length) / n_out,
            "outer_radius": r1 + 5 * bond_length + 0.5}
    return np.array(rows), info


def initial_rings(n_ring: int, ring_size: int, L: float, run_seed: int, bond_length: float = 1.0,
                  atom_type: int = 0):
    """exp-008 Track A initial state: n_ring closed regular polygons (ring_size atoms, side
    bond_length, so circumradius R = bond_length / (2 sin(π/ring_size))) on a regular grid of
    cols = ceil(√n_ring) × rows = ceil(n_ring / cols) sites, ring r at site (r % cols, r // cols),
    centre ((c + ½)·L/cols, (row + ½)·L/rows). Each ring is rotated by 2π·u53(w0, w1) of Philox
    (run_seed, INIT), counter (4, r, 0, 0). Atom id = r·ring_size + k, bonds k–(k+1 mod n).
    SPEC-AMBIGUITY: initial states are not in the spec."""
    n = int(ring_size)
    N = n_ring * n
    key = derive_key(run_seed, PURPOSE_INIT)
    cols = int(math.ceil(math.sqrt(n_ring)))
    rows = int(math.ceil(n_ring / cols))
    R = bond_length / (2.0 * math.sin(math.pi / n))
    pos = np.zeros((N, 2), dtype=np.float64)
    bonds = -np.ones((N, MAXV), dtype=np.int32)
    for r in range(n_ring):
        cx = ((r % cols) + 0.5) * L / cols
        cy = ((r // cols) + 0.5) * L / rows
        w = philox_py([4, r, 0, 0], key)
        phi = 2.0 * math.pi * (((w[0] >> 5) * 67108864.0 + (w[1] >> 6)) / 9007199254740992.0)
        for k in range(n):
            a = phi + 2.0 * math.pi * k / n
            i = r * n + k
            pos[i, 0] = (cx + R * math.cos(a)) % L
            pos[i, 1] = (cy + R * math.sin(a)) % L
            nb = sorted([r * n + (k - 1) % n, r * n + (k + 1) % n])
            bonds[i, 0], bonds[i, 1] = nb[0], nb[1]
    types = np.full(N, atom_type, dtype=np.int32)
    return pos, types, bonds
