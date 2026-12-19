"""§6 Reactions: Form, Break, Swap with transition-state acceptance and catalysis.

Reactions change bonds only; positions are frozen during a sweep.

Sweep at step s (exact order, for engine reproduction):
 1. Attempting atoms (§6.2 "with probability p_att a visited atom proposes"):
    for b = 0..N−1: (w0..w3) = philox(key(run_seed, REACT), (s, b, 0, 0));
    b attempts iff u53(w0, w1) < p_att.
    SPEC-AMBIGUITY (equivalent in distribution): instead of visiting all atoms in
    random order and then flipping the p_att coin, we flip each atom's coin first
    (it depends only on (s, b)) and then order only the attempting atoms.
 2. Visit order: attempting atoms sorted ascending by
    key64 = philox(key(run_seed, ORDER), (s, b, 0, 0)) as (w0 << 32 | w1), ties by b.
 3. For each attempting b in that order (sequential; each accepted move is applied
    before the next proposal is made):
      u_kind = u53(w2, w3) of the step-1 call;
      (u1, u2) = uniforms2(REACT, (s, b, 1));  u_acc = first of uniforms2(REACT, (s, b, 2)).
      Neighbours of b = atoms j ≠ b with r_bj < r_react, sorted ascending by index.
      u_kind < ½ -> pair move: j = nb[floor(u1·n_b)]; Break if bonded else Form.
      else       -> Swap: a = bonds[b][floor(u1·deg_b)] (row is ascending),
                    c = nb[floor(u2·n_b)].
      Accept iff u_acc < P_acc (§6.4).

Barrier (§6.3): Λ(i, j) = Σ λ_{t_c}(t_i, t_j) over atoms c ∉ {i, j} with
|x_c − m| < r_cat, m = bond midpoint, computed as m = x_lo + ½·minimg(x_hi − x_lo)
with lo < hi (canonical, so forward and reverse use the bit-identical point).
Swap: G‡ = max(0, G0s − (Λ_b(a, b) + Λ_b(b, c))/2), where Λ_b sums over atoms
within r_cat of atom b ("distances measured from atom b").
SPEC-AMBIGUITY: for Swap, Λ(a, b) excludes only a and b (so c may catalyse the
a–b part and a the b–c part), following the literal §6.3 definition of Λ.
Either reading is symmetric under forward/reverse.

Acceptance (§6.4): P = exp(−(max(0, ΔE) + G‡)/T), T at the midpoint (pair) or the
centroid of a, b, c computed relative to b (Swap). ΔE (§6.5) from the changing
pair terms only; booked as heat to the bath class of that point (§8.1).

Summation orders for Λ: 3×3 stencil around the cell of the centre point, in
stencil order, ascending index within a cell.
"""
from __future__ import annotations

import numpy as np
from numba import njit

from .config import P_A, P_G0, P_G0S, P_HOT, P_KS, P_PATT, P_R0, P_RC, P_RCAT, P_RREACT, P_SIGMA, P_T0
from .energy import u_b, u_nb
from .rng import key64, philox4x32_10, u53, uniforms2
from .temperature import temp_and_class
from .world import (add_bond_row, cell_of_point, degree, is_bonded, min_image, remove_bond_row,
                    stencil_cell, wrap)

# indices into the `totals` counter array
T_ATTEMPTS, T_FORM, T_BREAK, T_SWAP, T_PAIR_PROP, T_SWAP_PROP, T_INVALID, T_REJECT = range(8)
N_TOTALS = 8


@njit(cache=True, inline="always")
def kahan_add(Q, Qc, c, x):
    """Compensated (Kahan) accumulation of booked heat into class c (fixed order)."""
    y = x - Qc[c]
    t = Q[c] + y
    Qc[c] = (t - Q[c]) - y
    Q[c] = t


@njit(cache=True)
def gather_neighbors(b, pos, L, nc, cell_of, cell_start, cell_atoms, rreact, buf):
    """Atoms j ≠ b with r_bj < r_react, ascending index. Returns count."""
    n = 0
    xb = pos[b, 0]
    yb = pos[b, 1]
    r2max = rreact * rreact
    nvis = 9 if nc >= 3 else 1
    cb = cell_of[b]
    for v in range(nvis):
        cc = stencil_cell(cb, v, nc)
        for k in range(cell_start[cc], cell_start[cc + 1]):
            j = cell_atoms[k]
            if j == b:
                continue
            dx = min_image(pos[j, 0] - xb, L)
            dy = min_image(pos[j, 1] - yb, L)
            if dx * dx + dy * dy < r2max:
                if n >= buf.shape[0]:
                    raise RuntimeError("neighbour buffer overflow")
                buf[n] = j
                n += 1
    # insertion sort (n is small)
    for p in range(1, n):
        x = buf[p]
        q = p - 1
        while q >= 0 and buf[q] > x:
            buf[q + 1] = buf[q]
            q -= 1
        buf[q + 1] = x
    return n


@njit(cache=True)
def pair_midpoint(i, j, pos, L):
    lo = min(i, j)
    hi = max(i, j)
    dx = min_image(pos[hi, 0] - pos[lo, 0], L)
    dy = min_image(pos[hi, 1] - pos[lo, 1], L)
    return wrap(pos[lo, 0] + 0.5 * dx, L), wrap(pos[lo, 1] + 0.5 * dy, L)


@njit(cache=True)
def catalysis_pair(i, j, pos, types, lam, L, nc, cell_start, cell_atoms, rcat):
    """§6.3 Λ(i, j): catalysts c ∉ {i, j} within r_cat of the bond midpoint."""
    mx, my = pair_midpoint(i, j, pos, L)
    ti = types[i]
    tj = types[j]
    r2max = rcat * rcat
    cm = cell_of_point(mx, my, L, nc)
    nvis = 9 if nc >= 3 else 1
    Lam = 0.0
    for v in range(nvis):
        cc = stencil_cell(cm, v, nc)
        for k in range(cell_start[cc], cell_start[cc + 1]):
            c = cell_atoms[k]
            if c == i or c == j:
                continue
            dx = min_image(pos[c, 0] - mx, L)
            dy = min_image(pos[c, 1] - my, L)
            if dx * dx + dy * dy < r2max:
                Lam += lam[types[c], ti, tj]
    return Lam


@njit(cache=True)
def catalysis_swap(a, b, c, pos, types, lam, L, nc, cell_of, cell_start, cell_atoms, rcat):
    """§6.3 Swap: (Λ_b(a, b) + Λ_b(b, c)) / 2 with distances measured from atom b."""
    xb = pos[b, 0]
    yb = pos[b, 1]
    ta = types[a]
    tb = types[b]
    tc = types[c]
    r2max = rcat * rcat
    cb = cell_of[b]
    nvis = 9 if nc >= 3 else 1
    Lab = 0.0
    Lbc = 0.0
    for v in range(nvis):
        cc = stencil_cell(cb, v, nc)
        for k in range(cell_start[cc], cell_start[cc + 1]):
            d = cell_atoms[k]
            if d == b:
                continue
            dx = min_image(pos[d, 0] - xb, L)
            dy = min_image(pos[d, 1] - yb, L)
            if dx * dx + dy * dy < r2max:
                td = types[d]
                if d != a:
                    Lab += lam[td, ta, tb]
                if d != c:
                    Lbc += lam[td, tb, tc]
    return 0.5 * (Lab + Lbc)


@njit(cache=True, inline="always")
def pair_dist(i, j, pos, L):
    dx = min_image(pos[i, 0] - pos[j, 0], L)
    dy = min_image(pos[i, 1] - pos[j, 1], L)
    return dx, dy, np.sqrt(dx * dx + dy * dy)


@njit(cache=True, inline="always")
def form_delta(r, ta, tb, eps, Btab, P):
    """§6.5 ΔE of Form at distance r: U_b(r) − U_nb(r). Break is the negative."""
    return (u_b(r, Btab[ta, tb], P[P_KS], P[P_R0])[0]
            - u_nb(r, eps[ta, tb], P[P_A], P[P_RC], P[P_SIGMA])[0])


@njit(cache=True)
def swap_delta(a, b, c, pos, types, eps, Btab, P, L):
    """§6.5 ΔE of Swap a–b + c -> a + b–c: break (a, b) and form (b, c)."""
    rab = pair_dist(a, b, pos, L)[2]
    rbc = pair_dist(b, c, pos, L)[2]
    return (-form_delta(rab, types[a], types[b], eps, Btab, P)) + form_delta(rbc, types[b], types[c], eps, Btab, P)


@njit(cache=True, inline="always")
def acceptance(dE, G, T):
    """§6.4 transition-state rule: exp(−[max(E_i, E_f) + G‡ − E_i]/k_B T)."""
    return np.exp(-(max(0.0, dE) + G) / T)


@njit(cache=True)
def patch_pair(i, j, now_bonded, pos, types, eps, Btab, P, L, F, E):
    """After pair (i, j) switched bond state at fixed positions, update the
    cached forces and per-atom energies (exact up to rounding)."""
    dx, dy, r = pair_dist(i, j, pos, L)
    ti = types[i]
    tj = types[j]
    Ub, dUb = u_b(r, Btab[ti, tj], P[P_KS], P[P_R0])
    Un, dUn = u_nb(r, eps[ti, tj], P[P_A], P[P_RC], P[P_SIGMA])
    if now_bonded:
        dE = Ub - Un
        ddU = dUb - dUn
    else:
        dE = Un - Ub
        ddU = dUn - dUb
    if r > 0.0:
        fx = -ddU * dx / r
        fy = -ddU * dy / r
        F[i, 0] += fx
        F[i, 1] += fy
        F[j, 0] -= fx
        F[j, 1] -= fy
    E[i] += 0.5 * dE
    E[j] += 0.5 * dE


@njit(cache=True)
def sweep(step, pos, types, bonds, valence, eps, Btab, lam, P, L, nc, cell_of, cell_start, cell_atoms,
          vents, vent_class, class_T, rk0, rk1, ok0, ok1, F, E, Q, Qc, S_loc, S_c,
          form_cnt, break_cnt, swap_cnt, totals, buf):
    """One §6 reaction sweep at step `step` (see module docstring for the exact order)."""
    N = pos.shape[0]
    p_att = P[P_PATT]
    rreact = P[P_RREACT]
    rcat = P[P_RCAT]
    G0 = P[P_G0]
    G0s = P[P_G0S]
    T0 = P[P_T0]
    hot = P[P_HOT]
    # 1. attempting atoms
    nat = 0
    att = np.empty(N, dtype=np.int64)
    for b in range(N):
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, rk0, rk1)
        if u53(w0, w1) < p_att:
            att[nat] = b
            nat += 1
    att = att[:nat]
    # 2. visit order
    keys = np.empty(nat, dtype=np.uint64)
    for q in range(nat):
        keys[q] = key64(ok0, ok1, step, att[q], 0)
    order = np.argsort(keys, kind="mergesort")
    # 3. proposals, applied sequentially
    for q in range(nat):
        b = att[order[q]]
        totals[T_ATTEMPTS] += 1
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, rk0, rk1)
        u_kind = u53(w2, w3)
        u1, u2 = uniforms2(rk0, rk1, step, b, 1)
        u_acc = uniforms2(rk0, rk1, step, b, 2)[0]
        n = gather_neighbors(b, pos, L, nc, cell_of, cell_start, cell_atoms, rreact, buf)
        tb = types[b]
        if u_kind < 0.5:
            # ---------------- pair move: Form or Break (§6.1)
            totals[T_PAIR_PROP] += 1
            if n == 0:
                totals[T_INVALID] += 1
                continue
            j = buf[int(u1 * n)]
            tj = types[j]
            bonded = is_bonded(bonds, b, j)
            r = pair_dist(b, j, pos, L)[2]
            if bonded:
                dE = -form_delta(r, tb, tj, eps, Btab, P)
            else:
                if degree(bonds, b) >= valence[tb] or degree(bonds, j) >= valence[tj]:
                    totals[T_INVALID] += 1
                    continue
                dE = form_delta(r, tb, tj, eps, Btab, P)
            Lam = catalysis_pair(b, j, pos, types, lam, L, nc, cell_start, cell_atoms, rcat)
            G = max(0.0, G0 - Lam)
            mx, my = pair_midpoint(b, j, pos, L)
            T, cls = temp_and_class(mx, my, vents, vent_class, T0, hot, L)
            if u_acc < acceptance(dE, G, T):
                lo = min(tb, tj)
                hi = max(tb, tj)
                if bonded:
                    remove_bond_row(bonds, b, j)
                    remove_bond_row(bonds, j, b)
                    break_cnt[lo, hi] += 1
                    totals[T_BREAK] += 1
                else:
                    add_bond_row(bonds, b, j)
                    add_bond_row(bonds, j, b)
                    form_cnt[lo, hi] += 1
                    totals[T_FORM] += 1
                patch_pair(b, j, not bonded, pos, types, eps, Btab, P, L, F, E)
                kahan_add(Q, Qc, cls, dE)
                kahan_add(S_loc, S_c, 0, -dE / T)
            else:
                totals[T_REJECT] += 1
        else:
            # ---------------- Swap a–b + c -> a + b–c (§6.1)
            totals[T_SWAP_PROP] += 1
            deg = degree(bonds, b)
            if deg == 0 or n == 0:
                totals[T_INVALID] += 1
                continue
            a = bonds[b, int(u1 * deg)]
            c = buf[int(u2 * n)]
            tc = types[c]
            if c == a or is_bonded(bonds, b, c) or degree(bonds, c) >= valence[tc]:
                totals[T_INVALID] += 1
                continue
            dxa, dya, rab = pair_dist(a, b, pos, L)
            if rab >= rreact:
                totals[T_INVALID] += 1
                continue
            dE = swap_delta(a, b, c, pos, types, eps, Btab, P, L)
            G = max(0.0, G0s - catalysis_swap(a, b, c, pos, types, lam, L, nc, cell_of, cell_start,
                                              cell_atoms, rcat))
            # centroid of a, b, c relative to b
            xb = pos[b, 0]
            yb = pos[b, 1]
            cx = wrap(xb + (min_image(pos[a, 0] - xb, L) + min_image(pos[c, 0] - xb, L)) / 3.0, L)
            cy = wrap(yb + (min_image(pos[a, 1] - yb, L) + min_image(pos[c, 1] - yb, L)) / 3.0, L)
            T, cls = temp_and_class(cx, cy, vents, vent_class, T0, hot, L)
            if u_acc < acceptance(dE, G, T):
                remove_bond_row(bonds, a, b)
                remove_bond_row(bonds, b, a)
                add_bond_row(bonds, b, c)
                add_bond_row(bonds, c, b)
                patch_pair(a, b, False, pos, types, eps, Btab, P, L, F, E)
                patch_pair(b, c, True, pos, types, eps, Btab, P, L, F, E)
                swap_cnt[types[a], tb, tc] += 1
                totals[T_SWAP] += 1
                kahan_add(Q, Qc, cls, dE)
                kahan_add(S_loc, S_c, 0, -dE / T)
            else:
                totals[T_REJECT] += 1
