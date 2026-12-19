"""Ring tracker (exp-006). READ-ONLY observation (project law 6, §11.4): every input is copied
and the copies are marked read-only before use.

Rings of one snapshot
  1. The bond graph (atoms = vertices, bonds = edges). Edges are (lo, hi) atom pairs, lo < hi.
  2. Its 2-core (vertices of degree ≤ 1 removed repeatedly): only the 2-core contains cycles.
  3. Biconnected blocks of the 2-core (iterative Tarjan on edges). A minimum cycle basis (MCB)
     of a graph is the union of MCBs of its blocks, so each block is handled on its own.
       * a block with |E| = |V| is a single simple cycle: that cycle is its MCB;
       * otherwise Horton's algorithm: for every block vertex v, a BFS tree T_v (neighbours in
         ascending atom order, so ties are broken deterministically); for every block edge
         (x, y) not in T_v whose tree paths v→x and v→y meet only at v, the candidate cycle
         P(v, x) + (x, y) + P(y, v) of length d(v, x) + d(v, y) + 1. Candidates are sorted by
         (length, v, edge id) and accepted greedily while independent over GF(2) (Gaussian
         elimination on edge bitsets), until the basis has |E| − |V| + 1 cycles. Horton (1987)
         proved this yields a minimum cycle basis.
  4. MCB cycles are isometric (each contains a shortest path between any two of its vertices),
     hence chordless; we verify chordlessness against the full bond graph anyway and drop any
     cycle with a chord (counted in `n_chorded`, expected 0).
  5. Kept: cycles of length ≥ min_len (default 18).
  6. Winding: the sum of minimum-image bond vectors around the cycle is (k_x L, k_y L). Cycles
     with (k_x, k_y) ≠ (0, 0) wrap the torus; they are excluded from `rings` and counted in
     `n_wrapping` (a wrapping cycle encloses nothing).
  7. Interior occupancy: the ring polygon is unwrapped (start atom + cumulative minimum-image
     bond vectors); an atom that is not on the ring counts as inside if some periodic image of
     it lies strictly inside the polygon (even–odd rule; images shifted by −L, 0, +L per axis).

Limits (documented, not fixed):
  * The MCB is unique only up to ties between equal-length cycles. In a block with several
    equal-length alternatives the reported cycle may change when the block changes elsewhere,
    which ends a ring track although no bond of the ring broke. Simple-cycle blocks (an isolated
    ring, or a ring hanging off trees) have no such ambiguity.
  * A large loop that is the GF(2) sum of shorter cycles (e.g. the outer boundary of a ladder or
    of a ring with an internal bridge) is not in the MCB and is not reported.
  * Self-intersecting (crossed-bond) polygons are handled by the even–odd rule.

Ring identity = the exact bond set (frozenset of (lo, hi) pairs). Tracking (`track_rings`): a
ring track continues while the same bond set is present in consecutive snapshots; lifetime =
number of consecutive snapshots × the snapshot interval; tracks present at the last snapshot are
right-censored, tracks present at the first snapshot are left-censored.
"""
from __future__ import annotations

from collections import deque

import numpy as np
from numba import njit

from .world import min_image

DEFAULT_MIN_LEN = 18


def _ro(a, dtype):
    b = np.array(a, dtype=dtype, copy=True)
    b.setflags(write=False)
    return b


def edge_list(bonds):
    """Edges (lo, hi), lo < hi, in ascending (lo, hi) order."""
    i, s = np.nonzero(bonds >= 0)
    j = bonds[i, s]
    m = i < j
    e = np.stack([i[m], j[m]], axis=1).astype(np.int64)
    if len(e):
        e = e[np.lexsort((e[:, 1], e[:, 0]))]
    return e


def _two_core(N, adj):
    deg = np.array([len(a) for a in adj])
    alive = deg >= 2
    q = deque(np.nonzero((deg <= 1) & (deg >= 0))[0].tolist())
    removed = ~alive
    while q:
        v = q.popleft()
        for w in adj[v]:
            if not removed[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    removed[w] = True
                    q.append(w)
    return ~removed


def _blocks(core_vertices, adj, core):
    """Biconnected blocks (lists of edges (lo, hi)) of the subgraph induced on `core`.
    Iterative Tarjan with an edge stack; deterministic (ascending vertex / neighbour order)."""
    disc = {}
    low = {}
    blocks = []
    t = 0
    for root in core_vertices:
        if root in disc:
            continue
        disc[root] = low[root] = t
        t += 1
        estack = []
        stack = [(root, -1, iter([w for w in adj[root] if core[w]]))]
        while stack:
            v, parent, it = stack[-1]
            advanced = False
            for w in it:
                if w == parent:
                    continue
                if w not in disc:
                    disc[w] = low[w] = t
                    t += 1
                    estack.append((v, w))
                    stack.append((w, v, iter([u for u in adj[w] if core[u]])))
                    advanced = True
                    break
                elif disc[w] < disc[v]:
                    estack.append((v, w))
                    if disc[w] < low[v]:
                        low[v] = disc[w]
            if advanced:
                continue
            stack.pop()
            if stack:
                u = stack[-1][0]
                if low[v] < low[u]:
                    low[u] = low[v]
                if low[v] >= disc[u]:
                    blk = []
                    while True:
                        e = estack.pop()
                        blk.append((min(e), max(e)))
                        if e == (u, v):
                            break
                    blocks.append(sorted(set(blk)))
    return blocks


@njit(cache=True)
def _horton_candidates(nv, nbr_start, nbr, eu, ev, dist, parent, branch):
    """BFS from every block vertex; returns candidate (length, v, edge) arrays and fills the
    dist/parent/branch tables (rows = BFS root)."""
    ne = eu.shape[0]
    cl = np.empty(nv * ne, dtype=np.int64)
    cv = np.empty(nv * ne, dtype=np.int64)
    ce = np.empty(nv * ne, dtype=np.int64)
    nc = 0
    queue = np.empty(nv, dtype=np.int64)
    for v in range(nv):
        for u in range(nv):
            dist[v, u] = -1
            parent[v, u] = -1
            branch[v, u] = -1
        dist[v, v] = 0
        branch[v, v] = v
        h = 0
        tl = 0
        queue[tl] = v
        tl += 1
        while h < tl:
            x = queue[h]
            h += 1
            for k in range(nbr_start[x], nbr_start[x + 1]):
                y = nbr[k]
                if dist[v, y] < 0:
                    dist[v, y] = dist[v, x] + 1
                    parent[v, y] = x
                    branch[v, y] = y if x == v else branch[v, x]
                    queue[tl] = y
                    tl += 1
        for e in range(ne):
            x = eu[e]
            y = ev[e]
            if parent[v, x] == y or parent[v, y] == x:
                continue
            if x != v and y != v and branch[v, x] == branch[v, y]:
                continue
            cl[nc] = dist[v, x] + dist[v, y] + 1
            cv[nc] = v
            ce[nc] = e
            nc += 1
    return cl[:nc], cv[:nc], ce[:nc]


def _mcb_block(blk):
    """Minimum cycle basis of one biconnected block; returns cycles as lists of edges (lo, hi)."""
    verts = sorted({a for e in blk for a in e})
    nv = len(verts)
    ne = len(blk)
    if ne == nv:
        return [list(blk)]
    loc = {a: k for k, a in enumerate(verts)}
    eu = np.array([loc[a] for a, b in blk], dtype=np.int64)
    ev = np.array([loc[b] for a, b in blk], dtype=np.int64)
    nb = [[] for _ in range(nv)]
    for k in range(ne):
        nb[eu[k]].append(ev[k])
        nb[ev[k]].append(eu[k])
    nbr_start = np.zeros(nv + 1, dtype=np.int64)
    flat = []
    for k in range(nv):
        s = sorted(nb[k], key=lambda q: verts[q])
        flat += s
        nbr_start[k + 1] = nbr_start[k] + len(s)
    nbr = np.array(flat, dtype=np.int64)
    dist = np.empty((nv, nv), dtype=np.int64)
    parent = np.empty((nv, nv), dtype=np.int64)
    branch = np.empty((nv, nv), dtype=np.int64)
    cl, cv, ce = _horton_candidates(nv, nbr_start, nbr, eu, ev, dist, parent, branch)
    order = np.lexsort((ce, cv, cl))
    eidx = {}
    for k in range(ne):
        eidx[(eu[k], ev[k])] = k
        eidx[(ev[k], eu[k])] = k
    need = ne - nv + 1
    pivots = {}
    basis = []
    seen = set()

    def path_edges(v, x):
        out = []
        while x != v:
            p = parent[v, x]
            out.append(eidx[(p, x)])
            x = p
        return out

    for q in order:
        v, e = int(cv[q]), int(ce[q])
        es = path_edges(v, eu[e]) + path_edges(v, ev[e]) + [e]
        mask = 0
        for k in es:
            mask |= 1 << k
        if mask in seen:
            continue
        seen.add(mask)
        r = mask
        while r:
            hb = r.bit_length() - 1
            if hb in pivots:
                r ^= pivots[hb]
            else:
                pivots[hb] = r
                basis.append(es)
                break
        if len(basis) == need:
            break
    return [[blk[k] for k in es] for es in basis]


def _cycle_order(edges):
    """Vertex sequence of a simple cycle given as a list of edges."""
    nb = {}
    for a, b in edges:
        nb.setdefault(a, []).append(b)
        nb.setdefault(b, []).append(a)
    start = min(nb)
    seq = [start]
    prev, cur = -1, start
    while True:
        a, b = nb[cur]
        nxt = a if a != prev else b
        if len(nb[cur]) != 2:
            raise ValueError("not a simple cycle")
        if nxt == start:
            break
        seq.append(nxt)
        prev, cur = cur, nxt
        if len(seq) > len(edges):
            raise ValueError("not a simple cycle")
    return seq


@njit(cache=True)
def _unwrap(seq, pos, L):
    n = seq.shape[0]
    poly = np.empty((n, 2))
    poly[0, 0] = pos[seq[0], 0]
    poly[0, 1] = pos[seq[0], 1]
    wx = 0.0
    wy = 0.0
    for k in range(n):
        a = seq[k]
        b = seq[(k + 1) % n]
        dx = min_image(pos[b, 0] - pos[a, 0], L)
        dy = min_image(pos[b, 1] - pos[a, 1], L)
        if k + 1 < n:
            poly[k + 1, 0] = poly[k, 0] + dx
            poly[k + 1, 1] = poly[k, 1] + dy
        wx += dx
        wy += dy
    return poly, wx, wy


@njit(cache=True)
def _inside_count(poly, pos, L, on_ring):
    """Atoms (not on the ring) with some periodic image strictly inside the polygon (even–odd)."""
    n = poly.shape[0]
    xmin = poly[:, 0].min()
    xmax = poly[:, 0].max()
    ymin = poly[:, 1].min()
    ymax = poly[:, 1].max()
    cnt = 0
    for i in range(pos.shape[0]):
        if on_ring[i]:
            continue
        hit = False
        for sx in range(-1, 2):
            if hit:
                break
            px = pos[i, 0] + sx * L
            if px <= xmin or px >= xmax:
                continue
            for sy in range(-1, 2):
                py = pos[i, 1] + sy * L
                if py <= ymin or py >= ymax:
                    continue
                c = False
                j = n - 1
                for k in range(n):
                    yi = poly[k, 1]
                    yj = poly[j, 1]
                    if (yi > py) != (yj > py):
                        xc = poly[k, 0] + (py - yi) * (poly[j, 0] - poly[k, 0]) / (yj - yi)
                        if px < xc:
                            c = not c
                    j = k
                if c:
                    hit = True
                    break
        if hit:
            cnt += 1
    return cnt


def find_rings(pos, bonds, L, min_len=DEFAULT_MIN_LEN, occupancy=True):
    """Rings of one snapshot (method in the module docstring). Inputs are never written.

    Returns {"rings": [{"edges": frozenset, "atoms": [...], "length", "n_inside", "area"}],
             "n_wrapping", "n_chorded", "n_mcb_cycles", "mcb_length_hist", "cyclomatic"}."""
    pos = _ro(pos, np.float64)
    bonds = _ro(bonds, np.int64)
    L = float(L)
    N = pos.shape[0]
    E = edge_list(bonds)
    adj = [[] for _ in range(N)]
    for a, b in E:
        adj[a].append(int(b))
        adj[b].append(int(a))
    for a in adj:
        a.sort()
    core = _two_core(N, adj)
    blocks = _blocks([int(v) for v in np.nonzero(core)[0]], adj, core)
    edgeset = {(int(a), int(b)) for a, b in E}
    rings = []
    n_wrap = n_chord = n_cyc = 0
    hist = {}
    cyclo = 0
    for blk in blocks:
        if len(blk) < 3:
            continue
        nvb = len({a for e in blk for a in e})
        cyclo += len(blk) - nvb + 1
        for cyc in _mcb_block(blk):
            n_cyc += 1
            m = len(cyc)
            hist[m] = hist.get(m, 0) + 1
            if m < min_len:
                continue
            seq = _cycle_order(cyc)
            vs = set(seq)
            cset = {(min(a, b), max(a, b)) for a, b in cyc}
            chord = False
            for a in seq:
                for b in adj[a]:
                    if b in vs and (min(a, b), max(a, b)) not in cset:
                        chord = True
                        break
                if chord:
                    break
            if chord:
                n_chord += 1
                continue
            sq = np.array(seq, dtype=np.int64)
            poly, wx, wy = _unwrap(sq, pos, L)
            if abs(wx) > 0.5 * L or abs(wy) > 0.5 * L:
                n_wrap += 1
                continue
            x, y = poly[:, 0], poly[:, 1]
            area = 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))
            rec = {"edges": frozenset(cset), "atoms": seq, "length": m, "area": area}
            if occupancy:
                on = np.zeros(N, dtype=np.bool_)
                on[sq] = True
                rec["n_inside"] = int(_inside_count(poly, pos, L, on))
            rings.append(rec)
    rings.sort(key=lambda r: (r["length"], min(r["edges"])))
    return {"rings": rings, "n_wrapping": n_wrap, "n_chorded": n_chord, "n_mcb_cycles": n_cyc,
            "mcb_length_hist": hist, "cyclomatic": cyclo}


def track_rings(frames, dt_snap=1.0):
    """frames: list of (step, find_rings result) in time order (consecutive snapshots).
    Returns ring tracks: {"edges", "length", "first_step", "last_step", "n_snapshots",
    "lifetime", "censored_end", "censored_start", "n_inside": [...]}."""
    tracks = []
    alive = {}
    for f, (step, res) in enumerate(frames):
        cur = {}
        for r in res["rings"]:
            key = r["edges"]
            if key in alive:
                t = alive[key]
                t["last_step"] = step
                t["n_snapshots"] += 1
            else:
                t = {"edges": key, "length": r["length"], "atoms": r["atoms"], "first_step": step, "last_step": step,
                     "n_snapshots": 1, "censored_start": f == 0, "censored_end": False, "n_inside": [], "area": []}
                tracks.append(t)
            t["n_inside"].append(r.get("n_inside"))
            t["area"].append(r["area"])
            cur[key] = t
        alive = cur
    for t in alive.values():
        t["censored_end"] = True
    for t in tracks:
        t["lifetime"] = t["n_snapshots"] * dt_snap
    return tracks
