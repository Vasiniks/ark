"""ADR-0017 candidate law (PROPOSED, decided by exp-005): bond bending stiffness + soft
non-crossing bond segments. Active only when RunConfig.law_bend_noncross is True; with
the flag off none of these kernels is called and spec v0.2.3 runs bit-identically.

Terms (added to U, §4; forces F = −∇U; both enter every reaction ΔE, §6.5, and the
ledger, §8):

  Bending, for every atom j and every pair of its bonds j–i, j–k (i < k):
      U_bend = κ_{t_j} (1 − cos(ψ_ijk − ψ0_{t_j})),   ψ ∈ [0, π] the angle at j.
    Computed without any inverse trig: with a = x_i − x_j, b = x_k − x_j (minimum image),
    D = a·b, Z = a × b,  cos ψ = D/(|a||b|), sin ψ = |Z|/(|a||b|) (≥ 0), so
      cos(ψ − ψ0) = (cos ψ0 · D + sin ψ0 · |Z|) / (|a||b|).
    (This is cos of ψ = atan2(|Z|, D) exactly.) The gradient is
      ∂g/∂a = (cos ψ0 · b + sin ψ0 · sgn(Z) · (b_y, −b_x)) / (|a||b|) − g a/|a|²
    (and symmetrically for b); it is bounded by ~(1 + |cos ψ0| + sin ψ0)/|a| everywhere,
    so there is no 1/sin ψ singularity at ψ → 0 or π. Because ψ is the UNSIGNED angle,
    U_bend as a function of positions has a ridge (a kink) at ψ = π (and ψ = 0) whenever
    sin ψ0 ≠ 0: the force is bounded but flips direction across a straight configuration.
    At exactly Z = 0 we use sgn(Z) = 0 (the mean of the two one-sided gradients).
    SPEC-AMBIGUITY (ADR-0017): this kink is implied by "ψ is the angle at j"; we keep it.

  Non-crossing, for every pair of bond segments that share no atom:
      U_seg = (A_s/2)(1 − d/σ_s)²  for d < σ_s, else 0,
    d = minimum distance between the segments (minimum image). In 2D, two segments that
    don't properly intersect have their minimum distance at an endpoint of one of them,
    so d = min over the 4 endpoint-to-segment distances (first minimum wins ties); a
    proper intersection (strict orientation tests) gives d = 0. The gradient follows from
    the envelope theorem: for "endpoint P to segment R + u(S − R)" with the closest
    parameter u (clamped to [0, 1]) and n = unit vector from the closest point to P,
      ∂d/∂P = n, ∂d/∂R = −(1 − u) n, ∂d/∂S = −u n, and 0 for the fourth atom.
    For d = 0 (crossed or touching) U = A_s/2 and the force is 0: crossed segments sit
    on a flat plateau 50 kT above uncrossed ones, so crossing is suppressed, not
    forbidden, exactly as ADR-0017 says.

Canonical evaluation order (so that forces, per-atom energy splits, reaction ΔE and the
from-scratch U all use bit-identical numbers for the same term):
  * an angle at j is always evaluated with its arms ordered (i, k), i < k;
  * a bond is (lo, hi) with lo < hi, its segment runs x_lo → x_lo + minimg(x_hi − x_lo);
  * a segment pair is always evaluated with the bond of smaller key lo·N + hi first.
Per-atom energy split (for §8.1 booking): an angle gives U/3 to each of i, j, k; a
segment pair gives U/4 to each of its 4 atoms, so Σ_i E[i] = U.

Neighbour search for segment pairs: bond midpoints in a cell list with cell side ≥
σ_s + ℓ_max (ℓ_max = current longest bond), 3×3 stencil, plus the exact pre-filter
|m1 − m2| < σ_s + (ℓ1 + ℓ2)/2 (two segments farther apart than that cannot be within σ_s).
During a reaction sweep (positions frozen, bonds changing) the terms of one bond are
gathered from the ATOM cell list: every bond with d < σ_s to bond (lo, hi) has an
endpoint within ℓ/2 + σ_s + ℓ_max/2 of the (lo, hi) midpoint; enough rings of atom cells
are visited to cover that radius. Candidate bonds are deduplicated by key and summed in
ascending key order.

Chemistry (ADR-0017, ADR-0004): κ_t ~ U[0, κ_max], ψ0_t ~ U[ψ0_min, ψ0_max], drawn per
type from Philox purpose BEND (id 10) keyed by the chemistry seed, so the v0.2.3 CHEM
draws are untouched (chemistry.Chemistry.bend_params).
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit, prange

from .config import P_AS, P_SIGS
from .world import build_cells, min_image, stencil_cell, wrap


# ------------------------------------------------------------------ elementary terms

@njit(cache=True, inline="always")
def bend_term(ax, ay, bx, by, kap, c0, s0):
    """U = κ(1 − cos(ψ − ψ0)) for arms a, b from the centre atom.
    Returns (U, ∂U/∂a_x, ∂U/∂a_y, ∂U/∂b_x, ∂U/∂b_y) (gradients, not forces: F_i = −∂U/∂a,
    F_k = −∂U/∂b, F_j = ∂U/∂a + ∂U/∂b)."""
    ra2 = ax * ax + ay * ay
    rb2 = bx * bx + by * by
    if kap == 0.0 or ra2 <= 0.0 or rb2 <= 0.0:
        return 0.0, 0.0, 0.0, 0.0, 0.0
    inv = 1.0 / (np.sqrt(ra2) * np.sqrt(rb2))
    D = ax * bx + ay * by
    Z = ax * by - ay * bx
    sz = 0.0
    if Z > 0.0:
        sz = 1.0
    elif Z < 0.0:
        sz = -1.0
    g = (c0 * D + s0 * abs(Z)) * inv
    U = kap * (1.0 - g)
    gax = (c0 * bx + s0 * sz * by) * inv - g * ax / ra2
    gay = (c0 * by - s0 * sz * bx) * inv - g * ay / ra2
    gbx = (c0 * ax - s0 * sz * ay) * inv - g * bx / rb2
    gby = (c0 * ay + s0 * sz * ax) * inv - g * by / rb2
    return U, -kap * gax, -kap * gay, -kap * gbx, -kap * gby


@njit(cache=True)
def angle_at(j, i, k, pos, types, L, kap, bc0, bs0):
    """Bending term at centre j with arms to i and k (call with i < k)."""
    t = types[j]
    ax = min_image(pos[i, 0] - pos[j, 0], L)
    ay = min_image(pos[i, 1] - pos[j, 1], L)
    bx = min_image(pos[k, 0] - pos[j, 0], L)
    by = min_image(pos[k, 1] - pos[j, 1], L)
    return bend_term(ax, ay, bx, by, kap[t], bc0[t], bs0[t])


@njit(cache=True, inline="always")
def _cross(ax, ay, bx, by):
    return ax * by - ay * bx


@njit(cache=True, inline="always")
def _pt_seg(px, py, rx, ry, dx, dy):
    """Closest point of segment r + u·d (u ∈ [0, 1]) to p. Returns (p − closest, u)."""
    dd = dx * dx + dy * dy
    u = 0.0
    if dd > 0.0:
        u = ((px - rx) * dx + (py - ry) * dy) / dd
        if u < 0.0:
            u = 0.0
        elif u > 1.0:
            u = 1.0
    return px - (rx + u * dx), py - (ry + u * dy), u


@njit(cache=True)
def seg_pair(p, q, r, s, pos, L, As, sigs):
    """U_seg of segments p→q and r→s (call with key(p, q) < key(r, s), p < q, r < s).
    Returns (U, d, Fp_x, Fp_y, Fq_x, Fq_y, Fr_x, Fr_y, Fs_x, Fs_y) with F = −∂U/∂x."""
    d1x = min_image(pos[q, 0] - pos[p, 0], L)
    d1y = min_image(pos[q, 1] - pos[p, 1], L)
    ex = min_image(pos[r, 0] - pos[p, 0], L)
    ey = min_image(pos[r, 1] - pos[p, 1], L)
    d2x = min_image(pos[s, 0] - pos[r, 0], L)
    d2y = min_image(pos[s, 1] - pos[r, 1], L)
    fx = ex + d2x            # R1 relative to p
    fy = ey + d2y
    # proper intersection: strict orientation tests
    o1 = _cross(d1x, d1y, ex, ey)
    o2 = _cross(d1x, d1y, fx, fy)
    o3 = _cross(d2x, d2y, -ex, -ey)
    o4 = _cross(d2x, d2y, d1x - ex, d1y - ey)
    if ((o1 > 0.0 and o2 < 0.0) or (o1 < 0.0 and o2 > 0.0)) and \
            ((o3 > 0.0 and o4 < 0.0) or (o3 < 0.0 and o4 > 0.0)):
        return 0.5 * As, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    # 1: P0 (= 0) to segment 2; 2: P1 (= d1) to segment 2; 3: R0 to segment 1; 4: R1 to segment 1
    cx, cy, u = _pt_seg(0.0, 0.0, ex, ey, d2x, d2y)
    best = cx * cx + cy * cy
    case = 1
    bx_, by_, bp = cx, cy, u
    cx, cy, u = _pt_seg(d1x, d1y, ex, ey, d2x, d2y)
    v = cx * cx + cy * cy
    if v < best:
        best, case, bx_, by_, bp = v, 2, cx, cy, u
    cx, cy, u = _pt_seg(ex, ey, 0.0, 0.0, d1x, d1y)
    v = cx * cx + cy * cy
    if v < best:
        best, case, bx_, by_, bp = v, 3, cx, cy, u
    cx, cy, u = _pt_seg(fx, fy, 0.0, 0.0, d1x, d1y)
    v = cx * cx + cy * cy
    if v < best:
        best, case, bx_, by_, bp = v, 4, cx, cy, u
    d = np.sqrt(best)
    if d >= sigs:
        return 0.0, d, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    w = 1.0 - d / sigs
    U = 0.5 * As * w * w
    if d <= 0.0:
        return U, d, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    # F = −dU/dd · ∂d/∂x, −dU/dd = (A_s/σ_s)(1 − d/σ_s) = c
    c = As / sigs * w
    nx = bx_ / d * c
    ny = by_ / d * c
    if case == 1:      # point p vs segment r→s
        return U, d, nx, ny, 0.0, 0.0, -(1.0 - bp) * nx, -(1.0 - bp) * ny, -bp * nx, -bp * ny
    if case == 2:      # point q vs segment r→s
        return U, d, 0.0, 0.0, nx, ny, -(1.0 - bp) * nx, -(1.0 - bp) * ny, -bp * nx, -bp * ny
    if case == 3:      # point r vs segment p→q
        return U, d, -(1.0 - bp) * nx, -(1.0 - bp) * ny, -bp * nx, -bp * ny, nx, ny, 0.0, 0.0
    return U, d, -(1.0 - bp) * nx, -(1.0 - bp) * ny, -bp * nx, -bp * ny, 0.0, 0.0, nx, ny


@njit(cache=True, inline="always")
def seg_mid_len(lo, hi, pos, L):
    """Canonical midpoint (wrapped) and length of bond (lo, hi), lo < hi."""
    dx = min_image(pos[hi, 0] - pos[lo, 0], L)
    dy = min_image(pos[hi, 1] - pos[lo, 1], L)
    return wrap(pos[lo, 0] + 0.5 * dx, L), wrap(pos[lo, 1] + 0.5 * dy, L), np.sqrt(dx * dx + dy * dy)


@njit(cache=True, inline="always")
def _near(m1x, m1y, l1, m2x, m2y, l2, sigs, L):
    """Exact pre-filter: False means the segments are certainly ≥ σ_s apart."""
    dx = min_image(m2x - m1x, L)
    dy = min_image(m2y - m1y, L)
    lim = sigs + 0.5 * (l1 + l2)
    return dx * dx + dy * dy < lim * lim


# ------------------------------------------------------------------ bond table + midpoint cells

@njit(cache=True)
def bond_table(bonds):
    """Bonds (lo, hi) in ascending key order, and slot_bond[i, s] = id of bond (i, bonds[i, s])."""
    N = bonds.shape[0]
    nb = 0
    for i in range(N):
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            if j > i:
                nb += 1
    bi = np.empty(nb, dtype=np.int64)
    bj = np.empty(nb, dtype=np.int64)
    slot = -np.ones((N, 4), dtype=np.int64)
    b = 0
    for i in range(N):
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            if j > i:
                bi[b] = i
                bj[b] = j
                slot[i, s] = b
                b += 1
    for i in range(N):
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            if j < i:
                for s2 in range(4):
                    if bonds[j, s2] == i:
                        slot[i, s] = slot[j, s2]
                        break
    return bi, bj, slot


@njit(cache=True)
def _mid_cells(pos, bi, bj, L, sigs):
    nb = bi.shape[0]
    mids = np.empty((nb, 2))
    lens = np.empty(nb)
    lmax = 0.0
    for b in range(nb):
        mx, my, ln = seg_mid_len(bi[b], bj[b], pos, L)
        mids[b, 0] = mx
        mids[b, 1] = my
        lens[b] = ln
        if ln > lmax:
            lmax = ln
    cut = sigs + lmax
    nc = int(np.floor(L / cut)) if cut > 0.0 else 1
    if nc < 3:
        nc = 1
    cell_of = np.empty(nb, dtype=np.int64)
    cell_start = np.empty(nc * nc + 1, dtype=np.int64)
    cell_ids = np.empty(nb, dtype=np.int64)
    cell_fill = np.empty(nc * nc, dtype=np.int64)
    build_cells(mids, L, nc, cell_of, cell_start, cell_ids, cell_fill)
    return mids, lens, nc, cell_of, cell_start, cell_ids


# ------------------------------------------------------------------ forces (per-atom gather)

@njit(cache=True, parallel=True)
def _seg_per_bond(pos, bi, bj, mids, lens, nc, cell_of, cell_start, cell_ids, L, As, sigs, fb, eb):
    nb = bi.shape[0]
    N = pos.shape[0]
    nvis = 9 if nc >= 3 else 1
    for b1 in prange(nb):
        p = bi[b1]
        q = bj[b1]
        f0 = 0.0
        f1 = 0.0
        f2 = 0.0
        f3 = 0.0
        e = 0.0
        c1 = cell_of[b1]
        for v in range(nvis):
            cc = stencil_cell(c1, v, nc)
            for k in range(cell_start[cc], cell_start[cc + 1]):
                b2 = cell_ids[k]
                if b2 == b1:
                    continue
                r = bi[b2]
                s = bj[b2]
                if r == p or r == q or s == p or s == q:
                    continue
                if not _near(mids[b1, 0], mids[b1, 1], lens[b1], mids[b2, 0], mids[b2, 1], lens[b2], sigs, L):
                    continue
                if b1 < b2:
                    U, d, a0, a1, a2, a3, x0, x1, x2, x3 = seg_pair(p, q, r, s, pos, L, As, sigs)
                else:
                    U, d, x0, x1, x2, x3, a0, a1, a2, a3 = seg_pair(r, s, p, q, pos, L, As, sigs)
                f0 += a0
                f1 += a1
                f2 += a2
                f3 += a3
                e += 0.5 * U
        fb[b1, 0] = f0
        fb[b1, 1] = f1
        fb[b1, 2] = f2
        fb[b1, 3] = f3
        eb[b1] = e


@njit(cache=True, parallel=True)
def _gather(pos, types, bonds, L, kap, bc0, bs0, bi, slot, fb, eb, F, E):
    N = pos.shape[0]
    third = 1.0 / 3.0
    for m in prange(N):
        fx = 0.0
        fy = 0.0
        e = 0.0
        # (1) m is the centre of an angle
        for s1 in range(4):
            i = bonds[m, s1]
            if i < 0:
                break
            for s2 in range(s1 + 1, 4):
                k = bonds[m, s2]
                if k < 0:
                    break
                U, gax, gay, gbx, gby = angle_at(m, i, k, pos, types, L, kap, bc0, bs0)
                fx += gax + gbx
                fy += gay + gby
                e += U * third
        # (2) m is an end of an angle centred at a partner j
        for s1 in range(4):
            j = bonds[m, s1]
            if j < 0:
                break
            for s2 in range(4):
                k = bonds[j, s2]
                if k < 0:
                    break
                if k == m:
                    continue
                if m < k:
                    U, gax, gay, gbx, gby = angle_at(j, m, k, pos, types, L, kap, bc0, bs0)
                    fx -= gax
                    fy -= gay
                else:
                    U, gax, gay, gbx, gby = angle_at(j, k, m, pos, types, L, kap, bc0, bs0)
                    fx -= gbx
                    fy -= gby
                e += U * third
        # (3) segment terms of m's bonds
        for s1 in range(4):
            j = bonds[m, s1]
            if j < 0:
                break
            b = slot[m, s1]
            if bi[b] == m:
                fx += fb[b, 0]
                fy += fb[b, 1]
            else:
                fx += fb[b, 2]
                fy += fb[b, 3]
            e += 0.5 * eb[b]
        F[m, 0] += fx
        F[m, 1] += fy
        E[m] += e


@njit(cache=True)
def extra_forces(pos, types, bonds, L, kap, bc0, bs0, P, F, E):
    """ADD the ADR-0017 forces and per-atom energies to F, E (called after forces_energies)."""
    As = P[P_AS]
    sigs = P[P_SIGS]
    bi, bj, slot = bond_table(bonds)
    nb = bi.shape[0]
    fb = np.zeros((nb, 4))
    eb = np.zeros(nb)
    if nb > 0 and As != 0.0:          # A_s = 0: every segment term is exactly zero (skipped)
        mids, lens, nc, cell_of, cell_start, cell_ids = _mid_cells(pos, bi, bj, L, sigs)
        _seg_per_bond(pos, bi, bj, mids, lens, nc, cell_of, cell_start, cell_ids, L, As, sigs, fb, eb)
    _gather(pos, types, bonds, L, kap, bc0, bs0, bi, slot, fb, eb, F, E)


# ------------------------------------------------------------------ energy from scratch (§8.3)

@njit(cache=True)
def extra_energy(pos, types, bonds, L, kap, bc0, bs0, P):
    """(U_bend, U_seg) recomputed from scratch, sequential and in a fixed order."""
    N = pos.shape[0]
    As = P[P_AS]
    sigs = P[P_SIGS]
    Ub = 0.0
    for j in range(N):
        for s1 in range(4):
            i = bonds[j, s1]
            if i < 0:
                break
            for s2 in range(s1 + 1, 4):
                k = bonds[j, s2]
                if k < 0:
                    break
                Ub += angle_at(j, i, k, pos, types, L, kap, bc0, bs0)[0]
    Us = 0.0
    bi, bj, slot = bond_table(bonds)
    nb = bi.shape[0]
    if nb > 0 and As != 0.0:
        mids, lens, nc, cell_of, cell_start, cell_ids = _mid_cells(pos, bi, bj, L, sigs)
        nvis = 9 if nc >= 3 else 1
        for b1 in range(nb):
            p = bi[b1]
            q = bj[b1]
            for v in range(nvis):
                cc = stencil_cell(cell_of[b1], v, nc)
                for k in range(cell_start[cc], cell_start[cc + 1]):
                    b2 = cell_ids[k]
                    if b2 <= b1:
                        continue
                    r = bi[b2]
                    s = bj[b2]
                    if r == p or r == q or s == p or s == q:
                        continue
                    if not _near(mids[b1, 0], mids[b1, 1], lens[b1], mids[b2, 0], mids[b2, 1], lens[b2], sigs, L):
                        continue
                    Us += seg_pair(p, q, r, s, pos, L, As, sigs)[0]
    return Ub, Us


@njit(cache=True)
def extra_energy_bruteforce(pos, types, bonds, L, kap, bc0, bs0, P):
    """Test reference: all bond pairs O(B²), no cell list, no pre-filter."""
    As = P[P_AS]
    sigs = P[P_SIGS]
    N = pos.shape[0]
    Ub = 0.0
    for j in range(N):
        for s1 in range(4):
            i = bonds[j, s1]
            if i < 0:
                break
            for s2 in range(s1 + 1, 4):
                k = bonds[j, s2]
                if k < 0:
                    break
                Ub += angle_at(j, i, k, pos, types, L, kap, bc0, bs0)[0]
    bi, bj, slot = bond_table(bonds)
    nb = bi.shape[0]
    Us = 0.0
    for b1 in range(nb):
        for b2 in range(b1 + 1, nb):
            p, q, r, s = bi[b1], bj[b1], bi[b2], bj[b2]
            if r == p or r == q or s == p or s == q:
                continue
            Us += seg_pair(p, q, r, s, pos, L, As, sigs)[0]
    return Ub, Us


# ------------------------------------------------------------------ reactions (§6.5)

@njit(cache=True)
def max_bond_length(pos, bonds, L):
    N = pos.shape[0]
    lmax = 0.0
    for i in range(N):
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            if j > i:
                dx = min_image(pos[j, 0] - pos[i, 0], L)
                dy = min_image(pos[j, 1] - pos[i, 1], L)
                r = np.sqrt(dx * dx + dy * dy)
                if r > lmax:
                    lmax = r
    return lmax


@njit(cache=True)
def _apply_angle(j, i, k, sign, U, gax, gay, gbx, gby, F, E):
    """Add sign × (forces, per-atom energy split) of one angle term; g = ∂U/∂(arm)."""
    F[i, 0] -= sign * gax
    F[i, 1] -= sign * gay
    F[k, 0] -= sign * gbx
    F[k, 1] -= sign * gby
    F[j, 0] += sign * (gax + gbx)
    F[j, 1] += sign * (gay + gby)
    t = sign * U / 3.0
    E[i] += t
    E[j] += t
    E[k] += t


@njit(cache=True)
def bond_extra(i, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms, lmax, kbuf,
               sign, F, E):
    """Energy of every ADR-0017 term that involves bond (i, j), as if the bond existed, given
    all OTHER bonds (i–j itself is skipped if present). This is the §6.5 ΔE contribution of
    forming (+) or breaking (−) i–j at frozen positions. With sign = ±1 it also adds
    sign × the forces and per-atom energy split of those terms to F, E (cache patch after an
    accepted reaction); sign = 0 writes nothing.
    nc, cell_start, cell_atoms: the atom cell list of the current positions. lmax: an upper
    bound on the length of every other bond. kbuf: int64 scratch."""
    N = pos.shape[0]
    As = P[P_AS]
    sigs = P[P_SIGS]
    lo = min(i, j)
    hi = max(i, j)
    Utot = 0.0
    # angles centred at lo and at hi that contain the lo–hi arm
    for c in range(2):
        ctr = lo if c == 0 else hi
        oth = hi if c == 0 else lo
        for s in range(4):
            k = bonds[ctr, s]
            if k < 0:
                break
            if k == oth:
                continue
            a = min(oth, k)
            b = max(oth, k)
            U, gax, gay, gbx, gby = angle_at(ctr, a, b, pos, types, L, kap, bc0, bs0)
            Utot += U
            if sign != 0.0:
                _apply_angle(ctr, a, b, sign, U, gax, gay, gbx, gby, F, E)
    # segment pairs with every bond that shares no atom with lo–hi (none when A_s = 0)
    if As == 0.0:
        return Utot
    mx, my, l1 = seg_mid_len(lo, hi, pos, L)
    R = 0.5 * l1 + sigs + 0.5 * lmax + 1e-9
    R2 = R * R
    cs = L / nc
    nr = int(np.ceil(R / cs))
    allc = nc < 3 or 2 * nr + 1 > nc
    nvis = nc * nc if allc else (2 * nr + 1) * (2 * nr + 1)
    cmx = int(mx / cs)
    cmy = int(my / cs)
    if cmx >= nc:
        cmx = nc - 1
    if cmy >= nc:
        cmy = nc - 1
    n = 0
    for v in range(nvis):
        if allc:
            cc = v
        else:
            ox = v % (2 * nr + 1) - nr
            oy = v // (2 * nr + 1) - nr
            cc = ((cmy + oy) % nc) * nc + (cmx + ox) % nc
        for q in range(cell_start[cc], cell_start[cc + 1]):
            a = cell_atoms[q]
            if a == lo or a == hi:
                continue
            dx = min_image(pos[a, 0] - mx, L)
            dy = min_image(pos[a, 1] - my, L)
            if dx * dx + dy * dy > R2:
                continue
            for s in range(4):
                b = bonds[a, s]
                if b < 0:
                    break
                if b == lo or b == hi:
                    continue
                if n >= kbuf.shape[0]:
                    raise RuntimeError("bond_extra: key buffer overflow")
                kbuf[n] = min(a, b) * N + max(a, b)
                n += 1
    if n > 0:
        keys = np.sort(kbuf[:n])
        k_self = lo * N + hi
        last = -1
        for q in range(n):
            key = keys[q]
            if key == last:
                continue
            last = key
            r = key // N
            s = key % N
            m2x, m2y, l2 = seg_mid_len(r, s, pos, L)
            if not _near(mx, my, l1, m2x, m2y, l2, sigs, L):
                continue
            if k_self < key:
                U, d, f0, f1, f2, f3, f4, f5, f6, f7 = seg_pair(lo, hi, r, s, pos, L, As, sigs)
                p0, p1, p2, p3 = lo, hi, r, s
            else:
                U, d, f0, f1, f2, f3, f4, f5, f6, f7 = seg_pair(r, s, lo, hi, pos, L, As, sigs)
                p0, p1, p2, p3 = r, s, lo, hi
            Utot += U
            if sign != 0.0 and U != 0.0:
                F[p0, 0] += sign * f0
                F[p0, 1] += sign * f1
                F[p1, 0] += sign * f2
                F[p1, 1] += sign * f3
                F[p2, 0] += sign * f4
                F[p2, 1] += sign * f5
                F[p3, 0] += sign * f6
                F[p3, 1] += sign * f7
                t = sign * 0.25 * U
                E[p0] += t
                E[p1] += t
                E[p2] += t
                E[p3] += t
    return Utot
