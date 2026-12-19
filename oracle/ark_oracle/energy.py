"""§4 Energy and forces.

U = Σ_{non-bonded pairs} U_nb + Σ_{bonds} U_b
  §4.1 U_nb(r) = U_rep + U_con
       U_rep = A_r((σ/r)^6 − 1)² for r < σ, else 0   (v0.2 core; A_r = P[P_A])
       U_con = −ε_ab φ(r); φ = 1 (r ≤ σ), (1 − ((r − σ)/(r_c − σ))²)² (σ < r < r_c), 0 beyond
  §4.2 U_b(r) = B_ab + (k_s/2)(r − r0)²   (bonded pairs have no U_nb)
  §4.3 F = −∇U.

`forces_energies` is a per-atom gather (prange over atoms; each atom sums its own
pair terms in a fixed order: 3×3 stencil cells in order, ascending index within
cell, then bond partners in row order). It returns F[i] and the per-atom energy
E[i] = ½ Σ_j U_pair(i, j) (each pair term split equally between its atoms,
§8.1), so Σ_i E[i] = U. Deterministic for any thread count.
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

from .config import P_A, P_KS, P_R0, P_RC, P_SIGMA
from .world import is_bonded, min_image, stencil_cell


@njit(cache=True, inline="always")
def u_nb(r, eps_ab, A, rc, sigma):
    """§4.1: returns (U_nb, dU_nb/dr). Core diverges at r -> 0 (v0.2)."""
    U = 0.0
    dU = 0.0
    if r < sigma:
        s2 = (sigma / r) * (sigma / r)
        s6 = s2 * s2 * s2
        t = s6 - 1.0
        U = A * t * t - eps_ab
        dU = A * 2.0 * t * (-6.0 * s6 / r)
    elif r < rc:
        q = (r - sigma) / (rc - sigma)
        g = 1.0 - q * q
        U = -eps_ab * g * g
        dU = -eps_ab * 2.0 * g * (-2.0 * q) / (rc - sigma)
    return U, dU


@njit(cache=True, inline="always")
def u_b(r, B_ab, ks, r0):
    """§4.2: returns (U_b, dU_b/dr)."""
    d = r - r0
    return B_ab + 0.5 * ks * d * d, ks * d


@njit(cache=True, inline="always")
def pair_energy(r, bonded, ta, tb, eps, Btab, P):
    """Energy of pair (a, b) in the given bond state (§4.1/§4.2)."""
    if bonded:
        return u_b(r, Btab[ta, tb], P[P_KS], P[P_R0])[0]
    return u_nb(r, eps[ta, tb], P[P_A], P[P_RC], P[P_SIGMA])[0]


@njit(cache=True, inline="always")
def pair_denergy(r, bonded, ta, tb, eps, Btab, P):
    if bonded:
        return u_b(r, Btab[ta, tb], P[P_KS], P[P_R0])[1]
    return u_nb(r, eps[ta, tb], P[P_A], P[P_RC], P[P_SIGMA])[1]


@njit(cache=True, parallel=True)
def forces_energies(pos, types, bonds, L, nc, cell_of, cell_start, cell_atoms, eps, Btab, P, F, E):
    """Per-atom gather of forces F[i] and half-energies E[i] (§4, §8.1)."""
    N = pos.shape[0]
    A = P[P_A]
    rc = P[P_RC]
    rc2 = rc * rc
    sigma = P[P_SIGMA]
    ks = P[P_KS]
    r0 = P[P_R0]
    nvis = 9 if nc >= 3 else 1
    for i in prange(N):
        xi = pos[i, 0]
        yi = pos[i, 1]
        ti = types[i]
        fx = 0.0
        fy = 0.0
        e = 0.0
        ci = cell_of[i]
        for v in range(nvis):
            cc = stencil_cell(ci, v, nc)
            for k in range(cell_start[cc], cell_start[cc + 1]):
                j = cell_atoms[k]
                if j == i:
                    continue
                dx = min_image(xi - pos[j, 0], L)
                dy = min_image(yi - pos[j, 1], L)
                r2 = dx * dx + dy * dy
                if r2 >= rc2:
                    continue
                if is_bonded(bonds, i, j):
                    continue
                r = np.sqrt(r2)
                U, dU = u_nb(r, eps[ti, types[j]], A, rc, sigma)
                e += 0.5 * U
                if r > 0.0:
                    fx -= dU * dx / r
                    fy -= dU * dy / r
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            dx = min_image(xi - pos[j, 0], L)
            dy = min_image(yi - pos[j, 1], L)
            r = np.sqrt(dx * dx + dy * dy)
            U, dU = u_b(r, Btab[ti, types[j]], ks, r0)
            e += 0.5 * U
            if r > 0.0:
                fx -= dU * dx / r
                fy -= dU * dy / r
        F[i, 0] = fx
        F[i, 1] = fy
        E[i] = e


@njit(cache=True)
def total_energy(pos, types, bonds, L, nc, cell_of, cell_start, cell_atoms, eps, Btab, P):
    """§8.2 U recomputed from scratch: explicit sum over pairs i < j (sequential,
    fixed order), independent of the per-atom split used for booking."""
    N = pos.shape[0]
    A = P[P_A]
    rc = P[P_RC]
    rc2 = rc * rc
    sigma = P[P_SIGMA]
    ks = P[P_KS]
    r0 = P[P_R0]
    nvis = 9 if nc >= 3 else 1
    Unb = 0.0
    Ub = 0.0
    for i in range(N):
        xi = pos[i, 0]
        yi = pos[i, 1]
        ci = cell_of[i]
        for v in range(nvis):
            cc = stencil_cell(ci, v, nc)
            for k in range(cell_start[cc], cell_start[cc + 1]):
                j = cell_atoms[k]
                if j <= i:
                    continue
                dx = min_image(xi - pos[j, 0], L)
                dy = min_image(yi - pos[j, 1], L)
                r2 = dx * dx + dy * dy
                if r2 >= rc2 or is_bonded(bonds, i, j):
                    continue
                Unb += u_nb(np.sqrt(r2), eps[types[i], types[j]], A, rc, sigma)[0]
        for s in range(4):
            j = bonds[i, s]
            if j < 0:
                break
            if j <= i:
                continue
            dx = min_image(xi - pos[j, 0], L)
            dy = min_image(yi - pos[j, 1], L)
            Ub += u_b(np.sqrt(dx * dx + dy * dy), Btab[types[i], types[j]], ks, r0)[0]
    return Unb + Ub
