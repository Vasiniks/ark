"""§6.7 Excitation channel (spec v0.3-draft, ADR-0022; PROPOSED law, off by default).

Every atom carries e_i ∈ {0, 1} (§2.5; all ground initially; e never enters forces, §4.3).
Type t has excitation energy E*_t (§3.6). Total energy (§4.4): U_total = U + Σ_i e_i E*_{t_i}.

Channel at step s, run after the §6.2 sweep (exact order, for engine reproduction). All draws use
counter (s, b, 0, 0) with the key of the named §10.1 purpose (seed = run seed):
 1. Visit order: atoms sorted ascending by word 0 of XORDER(s, i), ties by atom index.
 2. Visited atom b attempts iff u53(w0, w1) of XPROPOSE(s, b) < p_x (p_x = k_att·Δt).
    As in §6.2 only the attempting atoms are sorted (bit-identical to the full order restricted).
 3. Kind: Flip iff u53(w0, w1) of XKIND(s, b) < ½, else Coupled.
    SPEC-AMBIGUITY: ADR-0022 says "a fair coin (purpose XKIND)"; which side is Flip is ours.
 4. Flip: e_b -> 1 − e_b, ΔE = ±E*_{t_b}; G‡ = G_x (NOT lowered by catalysis); T = T(x_b).
    Heat booked at T(x_b), bath class of x_b (§8.2 addition).
    §6.7 v0.5-draft light (ADR-0024; P[P_TL] = T_L > 0): the Flip is accepted at the uniform T_L instead
    of T(x_b) and its heat is booked to the light line, Q[last] (Simulation appends it after the bath
    classes); Σ_env gains −ΔE/T_L. Order, coin, rate and draws are unchanged. P[P_TL] = 0: v0.4 exactly.
 5. Coupled: N_b = atoms j ≠ b with r_bj < r_react, by position only, bonded included, ascending
    index (the §6.2 list, review R3); j = N_b[(w0 · |N_b|) >> 32] with w0 = word 0 of XPICK(s, b).
      - b–j not bonded and e_b = 1: Form b–j and e_b -> 0. Requires both below valence
        (r_bj < r_react holds by N_b). ΔE = ΔE_Form(§6.5) − E*_{t_b}.
      - b–j bonded and e_b = 0: Break b–j and e_b -> 1. ΔE = ΔE_Break(§6.5) + E*_{t_b}.
      - otherwise, or N_b empty: rejection (null rule; no redraw, no fallback).
    G‡ = max(0, G_x − Λ̂(b, j)), Λ̂ = MAX over single catalysts c ∉ {b, j} within r_cat of the
    canonical b–j midpoint of λ_{t_c}(t_b, t_j) (review R1: max, not the §6.3 sum).
    T = T(midpoint); heat booked there.
 6. Acceptance (§6.4): u = u53(w0, w1) of XACCEPT(s, b); accept iff u < exp(−(max(0, ΔE) + G‡)/T).
    Accepted moves apply immediately (sequential reference, §10.2).
Only b changes internal state and positions are frozen, so every move and its reverse are proposed
with the same probability from b's visit: detailed balance on U_total is exact at uniform T.

ADR-0017 candidate terms (bn != 0): the coupled bond change includes bendseg.bond_extra exactly as
the §6.2 Form/Break does.

Event logging (observation only):
  xflip_cnt[t_b, 0] excitations (up), xflip_cnt[t_b, 1] decays (down);
  xform_cnt[t_b, t_j, bin(r)] coupled Forms, b = the carrier that was excited;
  xbreak_cnt[t_b, t_j, bin(r)] coupled Breaks, b = the atom that became excited.
  (not symmetrised in the type pair: the first index is always the state-changing atom)
"""
from __future__ import annotations

import numpy as np
from numba import njit

from .bendseg import bond_extra, max_bond_length
from .config import P_GX, P_HOT, P_PX, P_RCAT, P_RREACT, P_T0, P_TL
from .reactions import (acceptance, form_delta, gather_neighbors, kahan_add, pair_dist, pair_midpoint,
                        patch_pair, propose_flags, rbin)
from .rng import Purpose, derive_key, philox4x32_10, pick_index, u53
from .temperature import temp_and_class
from .world import add_bond_row, cell_of_point, degree, is_bonded, min_image, remove_bond_row, stencil_cell

# indices into the `xtotals` counter array
(X_ATTEMPTS, X_FLIP_PROP, X_COUP_PROP, X_INVALID, X_REJECT,
 X_FLIP_UP, X_FLIP_DOWN, X_CFORM, X_CBREAK) = range(9)
N_XTOTALS = 9

# rows of the excitation key table
KX_ORDER, KX_PROPOSE, KX_KIND, KX_PICK, KX_ACCEPT = range(5)
_XKEY_PURPOSES = (Purpose.XORDER, Purpose.XPROPOSE, Purpose.XKIND, Purpose.XPICK, Purpose.XACCEPT)


def excitation_keys(run_seed: int) -> np.ndarray:
    k = np.zeros((5, 2), dtype=np.uint64)
    for row, p in enumerate(_XKEY_PURPOSES):
        k[row] = derive_key(run_seed, int(p))
    return k


@njit(cache=True)
def catalysis_max(i, j, pos, types, lam, L, nc, cell_start, cell_atoms, rcat):
    """§6.7 Λ̂(i, j) = max over single catalysts c ∉ {i, j} within r_cat of the canonical i–j
    midpoint of λ_{t_c}(t_i, t_j) (ADR-0022 review R1). 0 if there is none (λ ≥ 0)."""
    mx, my = pair_midpoint(i, j, pos, L)
    ti = types[i]
    tj = types[j]
    r2max = rcat * rcat
    cm = cell_of_point(mx, my, L, nc)
    nvis = 9 if nc >= 3 else 1
    Lmax = 0.0
    for v in range(nvis):
        cc = stencil_cell(cm, v, nc)
        for k in range(cell_start[cc], cell_start[cc + 1]):
            c = cell_atoms[k]
            if c == i or c == j:
                continue
            dx = min_image(pos[c, 0] - mx, L)
            dy = min_image(pos[c, 1] - my, L)
            if dx * dx + dy * dy < r2max:
                lv = lam[types[c], ti, tj]
                if lv > Lmax:
                    Lmax = lv
    return Lmax


@njit(cache=True)
def excited_energy(types, e, Estar):
    """§4.4 Σ_i e_i E*_{t_i} (sequential, index order)."""
    s = 0.0
    for i in range(types.shape[0]):
        if e[i]:
            s += Estar[types[i]]
    return s


@njit(cache=True)
def excite_sweep(step, pos, types, bonds, e, Estar, valence, eps, Btab, lam, P, L, nc, cell_of, cell_start,
                 cell_atoms, vents, vent_class, xkeys, F, E, Q, Qc, S, Sc, xflip_cnt, xform_cnt, xbreak_cnt,
                 xtotals, buf, bn, kap, bc0, bs0, kbuf):
    """One §6.7 excitation-channel pass at step `step` (exact order in the module docstring).
    A no-op when p_x = 0 (§6.8 nesting)."""
    p_x = P[P_PX]
    if p_x <= 0.0:
        return
    N = pos.shape[0]
    rreact = P[P_RREACT]
    rcat = P[P_RCAT]
    Gx = P[P_GX]
    T0 = P[P_T0]
    hot = P[P_HOT]
    TL = P[P_TL]                                          # §6.7 v0.5 light: T_L, 0 = off
    nb = xform_cnt.shape[2]
    lmax = 0.0
    if bn:
        lmax = max(max_bond_length(pos, bonds, L), rreact)
    # 1-2. attempting atoms and their visit order
    flags = np.empty(N, dtype=np.uint8)
    propose_flags(step, N, xkeys[KX_PROPOSE, 0], xkeys[KX_PROPOSE, 1], p_x, flags)
    nat = 0
    att = np.empty(N, dtype=np.int64)
    for b in range(N):
        if flags[b]:
            att[nat] = b
            nat += 1
    att = att[:nat]
    okey = np.empty(nat, dtype=np.uint64)
    for q in range(nat):
        okey[q] = philox4x32_10(step, att[q], 0, 0, xkeys[KX_ORDER, 0], xkeys[KX_ORDER, 1])[0]
    order = np.argsort(okey, kind="mergesort")   # stable -> ties by atom index
    for q in range(nat):
        b = att[order[q]]
        xtotals[X_ATTEMPTS] += 1
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, xkeys[KX_KIND, 0], xkeys[KX_KIND, 1])
        flip = u53(w0, w1) < 0.5
        w0, w1, w2, w3 = philox4x32_10(step, b, 0, 0, xkeys[KX_ACCEPT, 0], xkeys[KX_ACCEPT, 1])
        u_acc = u53(w0, w1)
        tb = types[b]
        if flip:
            # ---------------- Flip (§6.7): uncatalysed barrier G_x, T at x_b (light on: T_L, light line)
            xtotals[X_FLIP_PROP] += 1
            up = e[b] == 0
            dE = Estar[tb] if up else -Estar[tb]
            if TL > 0.0:                                  # §6.7 v0.5 light (ADR-0024)
                T = TL
                cls = Q.shape[0] - 1
            else:
                T, cls = temp_and_class(pos[b, 0], pos[b, 1], vents, vent_class, T0, hot, L)
            if u_acc < acceptance(dE, Gx, T):
                e[b] = 1 if up else 0
                if up:
                    xflip_cnt[tb, 0] += 1
                    xtotals[X_FLIP_UP] += 1
                else:
                    xflip_cnt[tb, 1] += 1
                    xtotals[X_FLIP_DOWN] += 1
                kahan_add(Q, Qc, cls, dE)                 # §8.2 at T(x_b), or the light line at T_L
                kahan_add(S, Sc, 0, -dE / T)              # §8.4 (light: −Q_L/T_L)
            else:
                xtotals[X_REJECT] += 1
            continue
        # ---------------- Coupled (§6.7)
        xtotals[X_COUP_PROP] += 1
        n = gather_neighbors(b, pos, L, nc, cell_of, cell_start, cell_atoms, rreact, buf)
        if n == 0:
            xtotals[X_INVALID] += 1
            continue
        p1 = philox4x32_10(step, b, 0, 0, xkeys[KX_PICK, 0], xkeys[KX_PICK, 1])[0]
        j = buf[pick_index(p1, n)]
        tj = types[j]
        bonded = is_bonded(bonds, b, j)
        if bonded:
            if e[b] != 0:
                xtotals[X_INVALID] += 1                   # null rule
                continue
        else:
            if e[b] == 0:
                xtotals[X_INVALID] += 1                   # null rule
                continue
            if degree(bonds, b) >= valence[tb] or degree(bonds, j) >= valence[tj]:
                xtotals[X_INVALID] += 1
                continue
        r = pair_dist(b, j, pos, L)[2]
        # Coupled ΔE = ΔE_Form/Break of the b–j bond ∓ E*_{t_b}. When the ADR-0017 candidate law is
        # on (bn != 0), the bond part includes bendseg.bond_extra (the bending and non-crossing terms
        # of b–j), exactly as the §6.2 Form/Break does, so ΔE stays U_total(after) − U_total(before).
        # (docs/reviews/2026-12-20-adr-0022-oracle.md, R1)
        if bonded:
            dE = -form_delta(r, tb, tj, eps, Btab, P)
            if bn:
                dE -= bond_extra(b, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                                 lmax, kbuf, 0.0, F, E)
            dE += Estar[tb]                               # b is excited by the Break
        else:
            dE = form_delta(r, tb, tj, eps, Btab, P)
            if bn:
                dE += bond_extra(b, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                                 lmax, kbuf, 0.0, F, E)
            dE -= Estar[tb]                               # b's E* is paid into the Form
        G = max(0.0, Gx - catalysis_max(b, j, pos, types, lam, L, nc, cell_start, cell_atoms, rcat))
        mx, my = pair_midpoint(b, j, pos, L)
        T, cls = temp_and_class(mx, my, vents, vent_class, T0, hot, L)
        if u_acc < acceptance(dE, G, T):
            rb = rbin(r, nb)
            if bonded:
                remove_bond_row(bonds, b, j)
                remove_bond_row(bonds, j, b)
                e[b] = 1
                xbreak_cnt[tb, tj, rb] += 1
                xtotals[X_CBREAK] += 1
            else:
                add_bond_row(bonds, b, j)
                add_bond_row(bonds, j, b)
                e[b] = 0
                xform_cnt[tb, tj, rb] += 1
                xtotals[X_CFORM] += 1
            patch_pair(b, j, not bonded, pos, types, eps, Btab, P, L, F, E)
            if bn:
                bond_extra(b, j, pos, types, bonds, L, kap, bc0, bs0, P, nc, cell_start, cell_atoms,
                           lmax, kbuf, -1.0 if bonded else 1.0, F, E)
            kahan_add(Q, Qc, cls, dE)                     # §8.2 at T(midpoint)
            kahan_add(S, Sc, 0, -dE / T)                  # §8.4
        else:
            xtotals[X_REJECT] += 1
