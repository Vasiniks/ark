"""§6 Reactions (spec v0.2): Form, Break, Swap with transition-state acceptance
and catalysis. Reactions change bonds only; positions are frozen during a sweep.

Sweep at step s (exact order, for engine reproduction). All draws use counter
(s, b, 0, 0) with the key of the named §10.1 purpose (seed = run seed):
 1. Visit order: atoms sorted ascending by word 0 (u32) of ORDER(s, i), ties by
    atom index.
 2. Visited atom b proposes iff u53(w0, w1) of PROPOSE(s, b) < p_att.
    Implementation note (bit-identical result): the coin depends only on (s, b),
    so we flip all coins first and sort only the proposing atoms; the sorted
    subsequence equals the full visit order restricted to proposers.
 3. Kind: pair move iff u53(w0, w1) of KIND(s, b) < ½, else Swap.
    SPEC-AMBIGUITY: §6.2 says "a fair coin (purpose KIND)"; the u53 < ½ reading is ours.
    Picks: idx = (w0 · n) >> 32 with w0 = word 0 of PICK1(s, b) (j, or a from D_b)
    and of PICK2(s, b) (c from N_b). Acceptance: u = u53(w0, w1) of ACCEPT(s, b).
    N_b = atoms j ≠ b with r_bj < r_react (bonded included), ascending index.
    D_b = b's bond row (kept ascending).
    Null rule: empty list or invalid pick -> rejection (no redraw, no fallback).
    Accepted moves are applied immediately (sequential, §10.2).

Barrier (§6.3): Λ(i, j) = Σ λ_{t_c}(t_i, t_j) over atoms c with |x_c − m_ij| < r_cat,
m_ij the minimum-image midpoint, computed canonically as m = x_lo + ½·minimg(x_hi − x_lo)
with lo < hi (forward and reverse use the bit-identical point). Participants are
excluded: {i, j} for Form/Break, {a, b, c} for both halves of a Swap.
Summation order: 3×3 cell stencil around the centre point, stencil order,
ascending index within a cell.

Kinetic lock (spec v0.4-draft §3.7/§6.3, ADR-0023; PROPOSED, active only when the run's
law_kinetic_lock flag is on, otherwise dG ≡ 0 and arm A, which is the v0.3 arithmetic bit for bit):
  Form/Break  G‡ = max(0, G0 + ΔG[t_i, t_j] − Λ_eff(i, j))
  Swap        G‡ = max(0, G0s + max(ΔG[t_a, t_b], ΔG[t_b, t_c]) − (Λ_eff(a, b) + Λ_eff(b, c))/2)
  arm A: Λ_eff = Λ (the §6.3 sum); arm F (P[P_ARMF] = 1; ADR-0025, spec v0.6): Λ_eff = min(Λ, κ0), per Λ term.
ΔG depends only on types, Λ_eff only on positions and types, and the Swap max is over the broken
and the formed pair, which the reverse Swap exchanges: every move and its reverse share G‡.
The §6.7 coupled barrier (excitation.py) is unchanged: it does not read ΔG.

Acceptance (§6.4): P = exp(−(max(0, ΔE) + G‡)/T); T at the pair midpoint or,
for Swap, at the centroid of a, b, c (computed as x_b + (Δ_ba + Δ_bc)/3 with
minimum-image Δ). ΔE (§6.5) from the changing terms only; booked as heat at that
point (§8.2).

ADR-0017 candidate law (only when bn != 0): ΔE additionally contains every bending and
segment term that involves the changing bond(s), bendseg.bond_extra:
  Form  i + j -> i–j : + extra(i, j);   Break: − extra(i, j)
  Swap a–b + c -> a + b–c : − extra(a, b) + extra(b, c | a–b removed)
(extra(i, j) = Σ of the terms of bond i–j given all other bonds, at the frozen positions), so
ΔE = E_f − E_i exactly and the reverse move gets −ΔE from the same numbers (detailed balance
stays exact). After an accepted move the cached F, E are patched by the same terms.

Event logging (§11.2): by move, direction and distance bin (width 0.1σ):
  form_cnt[ta, tb, bin(r_ab)], break_cnt[ta, tb, bin(r_ab)] with ta ≤ tb;
  swap_cnt[t_a, t_b, t_c, bin(r_ab), bin(r_bc)] for a–b + c -> a + b–c
  (broken pair (a, b), formed pair (b, c)); its reverse channel is
  swap_cnt[t_c, t_b, t_a, bin(r_bc), bin(r_ab)].
  SPEC-AMBIGUITY: "r-bin" for Swap read as the pair (bin of broken-bond
  distance, bin of formed-bond distance).
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

from .config import (P_A, P_ARMF, P_G0, P_G0S, P_HOT, P_KAPPA0, P_KS, P_PATT, P_R0, P_RC, P_RCAT, P_RREACT,
                     P_SIGMA, P_T0)
from .bendseg import bond_extra, max_bond_length
from .energy import u_b, u_nb
from .rng import Purpose, derive_key, philox4x32_10, pick_index, u53
from .temperature import temp_and_class
from .world import (add_bond_row, cell_of_point, degree, is_bonded, min_image, remove_bond_row,
                    stencil_cell, wrap)

# indices into the `totals` counter array
T_ATTEMPTS, T_FORM, T_BREAK, T_SWAP, T_PAIR_PROP, T_SWAP_PROP, T_INVALID, T_REJECT = range(8)
N_TOTALS = 8

# rows of the reaction key table
K_ORDER, K_PROPOSE, K_KIND, K_PICK1, K_PICK2, K_ACCEPT = range(6)
_KEY_PURPOSES = (Purpose.ORDER, Purpose.PROPOSE, Purpose.KIND, Purpose.PICK1, Purpose.PICK2, Purpose.ACCEPT)

BIN_WIDTH = 0.1


def reaction_keys(run_seed: int) -> np.ndarray:
    k = np.zeros((6, 2), dtype=np.uint64)
    for row, p in enumerate(_KEY_PURPOSES):
        k[row] = derive_key(run_seed, int(p))
    return k


def n_rbins(r_react: float) -> int:
    return int(np.ceil(r_react / BIN_WIDTH - 1e-9))


@njit(cache=True, inline="always")
def rbin(r, nb):
    b = int(r / 0.1)
    return b if b < nb else nb - 1


@njit(cache=True, inline="always")
def kahan_add(Q, Qc, c, x):
    """Compensated (Kahan) accumulation into Q[c] (fixed order, §8.3)."""
    y = x - Qc[c]
    t = Q[c] + y
    Qc[c] = (t - Q[c]) - y
    Q[c] = t


@njit(cache=True)
def gather_neighbors(b, pos, L, nc, cell_of, cell_start, cell_atoms, rreact, buf):
    """§6.2 N_b (also the §6.7 coupled-move list, ADR-0022 review R3). Writes into buf[:n] and
    returns n = |N_b|.

    Guarantee (tested in test_excitation.py::test_neighbour_list_sorted_by_index_position_only):
    N_b is every atom j ≠ b with minimum-image r_bj < r_react (strict), decided by position only.
    Bonds are not read: bonded partners within r_react are included, a bonded partner stretched
    beyond r_react is not. The list is strictly ascending by atom index, independent of the cell
    traversal order (insertion sort below), so the pick j = N_b[(u32·|N_b|) >> 32] is the same
    for a move and its reverse."""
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
    for p in range(1, n):   # insertion sort (n is small)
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
def catalysis_pair(i, j, pos, types, lam, L, nc, cell_start, cell_atoms, rcat, excl):
    """§6.3 Λ(i, j) about the i–j midpoint; catalysts c ∉ {i, j, excl}."""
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
            if c == i or c == j or c == excl:
                continue
            dx = min_image(pos[c, 0] - mx, L)
            dy = min_image(pos[c, 1] - my, L)
            if dx * dx + dy * dy < r2max:
                Lam += lam[types[c], ti, tj]
    return Lam


@njit(cache=True)
def swap_lambda(a, b, c, pos, types, lam, L, nc, cell_start, cell_atoms, rcat):
    """§6.3 Swap: (Λ(a, b) + Λ(b, c)) / 2, each about its own midpoint, excluding a, b, c."""
    Lab = catalysis_pair(a, b, pos, types, lam, L, nc, cell_start, cell_atoms, rcat, c)
    Lbc = catalysis_pair(b, c, pos, types, lam, L, nc, cell_start, cell_atoms, rcat, a)
    return 0.5 * (Lab + Lbc)


@njit(cache=True)
def pair_barrier(i, j, pos, types, lam, dG, P, L, nc, cell_start, cell_atoms):
    """§6.3 (v0.4-draft, ADR-0023) Form/Break G‡ = max(0, G0 + ΔG_{t_i t_j} − Λ_eff(i, j)).
    With ΔG = 0 and arm A this is max(0, G0 − Λ), the v0.3 barrier, to the bit (G0 + 0.0 == G0)."""
    Lam = catalysis_pair(i, j, pos, types, lam, L, nc, cell_start, cell_atoms, P[P_RCAT], -1)
    if P[P_ARMF] != 0.0:
        Lam = min(Lam, P[P_KAPPA0])       # arm F
    return max(0.0, P[P_G0] + dG[types[i], types[j]] - Lam)


@njit(cache=True)
def swap_barrier(a, b, c, pos, types, lam, dG, P, L, nc, cell_start, cell_atoms):
    """§6.3 (v0.4-draft, ADR-0023) Swap a–b + c -> a + b–c:
    G‡ = max(0, G0s + max(ΔG_ab, ΔG_bc) − (Λ_eff(a, b) + Λ_eff(b, c))/2), each Λ about its own midpoint
    excluding a, b, c (as swap_lambda). Symmetric under the reverse Swap (a <-> c). With ΔG = 0 and arm A
    this is max(0, G0s − swap_lambda(...)), the v0.3 barrier, to the bit."""
    rcat = P[P_RCAT]
    Lab = catalysis_pair(a, b, pos, types, lam, L, nc, cell_start, cell_atoms, rcat, c)
    Lbc = catalysis_pair(b, c, pos, types, lam, L, nc, cell_start, cell_atoms, rcat, a)
    if P[P_ARMF] != 0.0:
        k0 = P[P_KAPPA0]                  # arm F: cap each Λ term
        Lab = min(Lab, k0)
        Lbc = min(Lbc, k0)
    tb = types[b]
    lock = max(dG[types[a], tb], dG[tb, types[c]])
    return max(0.0, P[P_G0S] + lock - 0.5 * (Lab + Lbc))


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
    """§6.5 ΔE of Swap: [U_nb(r_ab) − U_b(r_ab)] + [U_b(r_bc) − U_nb(r_bc)]."""
    rab = pair_dist(a, b, pos, L)[2]
    rbc = pair_dist(b, c, pos, L)[2]
    return (-form_delta(rab, types[a], types[b], eps, Btab, P)) + form_delta(rbc, types[b], types[c], eps, Btab, P)


@njit(cache=True)
def swap_centroid(a, b, c, pos, L):
    xb = pos[b, 0]
    yb = pos[b, 1]
    cx = wrap(xb + (min_image(pos[a, 0] - xb, L) + min_image(pos[c, 0] - xb, L)) / 3.0, L)
    cy = wrap(yb + (min_image(pos[a, 1] - yb, L) + min_image(pos[c, 1] - yb, L)) / 3.0, L)
    return cx, cy


@njit(cache=True, inline="always")
def acceptance(dE, G, T):
    """§6.4: exp(−[max(E_i, E_f) + G‡ − E_i]/k_B T)."""
    return np.exp(-(max(0.0, dE) + G) / T)


@njit(cache=True)
def patch_pair(i, j, now_bonded, pos, types, eps, Btab, P, L, F, E):
    """After pair (i, j) switched bond state at fixed positions, update the cached
    forces and per-atom energies (exact up to rounding)."""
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


@njit(cache=True, parallel=True)
def propose_flags(step, N, k0, k1, p_att, flags):
    """§6.2 p_att coins for all atoms (independent per atom; parallel and exact)."""
    for b in prange(N):
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, k0, k1)
        flags[b] = 1 if u53(w0, w1) < p_att else 0


@njit(cache=True)
def sweep(step, pos, types, bonds, valence, eps, Btab, lam, P, L, nc, cell_of, cell_start, cell_atoms,
          vents, vent_class, keys, F, E, Q, Qc, S, Sc, form_cnt, break_cnt, swap_cnt, totals, buf,
          bn, kap, bc0, bs0, kbuf, dG):
    """One §6 reaction sweep at step `step` (exact order in the module docstring).
    bn != 0 switches on the ADR-0017 candidate terms (κ, cos ψ0, sin ψ0 per type in kap, bc0, bs0).
    dG[K, K] is the ADR-0023 §3.7 lock table (zeros with the law off); P[P_ARMF] selects arm F."""
    N = pos.shape[0]
    p_att = P[P_PATT]
    rreact = P[P_RREACT]
    T0 = P[P_T0]
    hot = P[P_HOT]
    nb = form_cnt.shape[2]
    lmax = 0.0
    if bn:
        # bound on every bond length during this sweep (new bonds are shorter than r_react)
        lmax = max(max_bond_length(pos, bonds, L), rreact)
    # 1-2. proposers and their visit order
    flags = np.empty(N, dtype=np.uint8)
    propose_flags(step, N, keys[K_PROPOSE, 0], keys[K_PROPOSE, 1], p_att, flags)
    nat = 0
    att = np.empty(N, dtype=np.int64)
    for b in range(N):
        if flags[b]:
            att[nat] = b
            nat += 1
    att = att[:nat]
    okey = np.empty(nat, dtype=np.uint64)
    for q in range(nat):
        okey[q] = philox4x32_10(step, att[q], 0, 0, keys[K_ORDER, 0], keys[K_ORDER, 1])[0]
    order = np.argsort(okey, kind="mergesort")   # stable -> ties by atom index
    # 3. proposals, applied sequentially
    for q in range(nat):
        b = att[order[q]]
        totals[T_ATTEMPTS] += 1
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, keys[K_KIND, 0], keys[K_KIND, 1])
        pair_move = u53(w0, w1) < 0.5
        p1 = philox4x32_10(step, b, 0, 0, keys[K_PICK1, 0], keys[K_PICK1, 1])[0]
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, keys[K_ACCEPT, 0], keys[K_ACCEPT, 1])
        u_acc = u53(w0, w1)
        n = gather_neighbors(b, pos, L, nc, cell_of, cell_start, cell_atoms, rreact, buf)
        tb = types[b]
        if pair_move:
            # ---------------- Form / Break (§6.1)
            totals[T_PAIR_PROP] += 1
            if n == 0:
                totals[T_INVALID] += 1
                continue
            j = buf[pick_index(p1, n)]
            tj = types[j]
            bonded = is_bonded(bonds, b, j)
            r = pair_dist(b, j, pos, L)[2]
            if bonded:
                dE = -form_delta(r, tb, tj, eps, Btab, P)
                if bn:
                    dE -= bond_extra(b, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                                     lmax, kbuf, 0.0, F, E)
            else:
                if degree(bonds, b) >= valence[tb] or degree(bonds, j) >= valence[tj]:
                    totals[T_INVALID] += 1
                    continue
                dE = form_delta(r, tb, tj, eps, Btab, P)
                if bn:
                    dE += bond_extra(b, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                                     lmax, kbuf, 0.0, F, E)
            G = pair_barrier(b, j, pos, types, lam, dG, P, L, nc, cell_start, cell_atoms)    # §6.3 (v0.4-draft)
            mx, my = pair_midpoint(b, j, pos, L)
            T, cls = temp_and_class(mx, my, vents, vent_class, T0, hot, L)
            if u_acc < acceptance(dE, G, T):
                lo = min(tb, tj)
                hi = max(tb, tj)
                rb = rbin(r, nb)
                if bonded:
                    remove_bond_row(bonds, b, j)
                    remove_bond_row(bonds, j, b)
                    break_cnt[lo, hi, rb] += 1
                    totals[T_BREAK] += 1
                else:
                    add_bond_row(bonds, b, j)
                    add_bond_row(bonds, j, b)
                    form_cnt[lo, hi, rb] += 1
                    totals[T_FORM] += 1
                patch_pair(b, j, not bonded, pos, types, eps, Btab, P, L, F, E)
                if bn:
                    bond_extra(b, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                               lmax, kbuf, -1.0 if bonded else 1.0, F, E)
                kahan_add(Q, Qc, cls, dE)                 # §8.2
                kahan_add(S, Sc, 0, -dE / T)              # §8.4
            else:
                totals[T_REJECT] += 1
        else:
            # ---------------- Swap a–b + c -> a + b–c (§6.1)
            totals[T_SWAP_PROP] += 1
            deg = degree(bonds, b)
            if deg == 0 or n == 0:
                totals[T_INVALID] += 1
                continue
            p2 = philox4x32_10(step, b, 0, 0, keys[K_PICK2, 0], keys[K_PICK2, 1])[0]
            a = bonds[b, pick_index(p1, deg)]
            c = buf[pick_index(p2, n)]
            tc = types[c]
            if c == a or is_bonded(bonds, b, c) or degree(bonds, c) >= valence[tc]:
                totals[T_INVALID] += 1
                continue
            rab = pair_dist(a, b, pos, L)[2]
            if rab >= rreact:
                totals[T_INVALID] += 1
                continue
            rbc = pair_dist(b, c, pos, L)[2]
            dE = swap_delta(a, b, c, pos, types, eps, Btab, P, L)
            if bn:
                dE -= bond_extra(a, b, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                                 lmax, kbuf, 0.0, F, E)
                remove_bond_row(bonds, a, b)          # temporarily: extra(b, c) without a–b
                remove_bond_row(bonds, b, a)
                dE += bond_extra(b, c, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                                 lmax, kbuf, 0.0, F, E)
                add_bond_row(bonds, a, b)             # restores the identical sorted rows
                add_bond_row(bonds, b, a)
            G = swap_barrier(a, b, c, pos, types, lam, dG, P, L, nc, cell_start, cell_atoms)  # §6.3 (v0.4-draft)
            cx, cy = swap_centroid(a, b, c, pos, L)
            T, cls = temp_and_class(cx, cy, vents, vent_class, T0, hot, L)
            if u_acc < acceptance(dE, G, T):
                if bn:
                    bond_extra(a, b, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                               lmax, kbuf, -1.0, F, E)
                remove_bond_row(bonds, a, b)
                remove_bond_row(bonds, b, a)
                add_bond_row(bonds, b, c)
                add_bond_row(bonds, c, b)
                patch_pair(a, b, False, pos, types, eps, Btab, P, L, F, E)
                patch_pair(b, c, True, pos, types, eps, Btab, P, L, F, E)
                if bn:
                    bond_extra(b, c, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                               lmax, kbuf, 1.0, F, E)
                swap_cnt[types[a], tb, tc, rbin(rab, nb), rbin(rbc, nb)] += 1
                totals[T_SWAP] += 1
                kahan_add(Q, Qc, cls, dE)
                kahan_add(S, Sc, 0, -dE / T)
            else:
                totals[T_REJECT] += 1
