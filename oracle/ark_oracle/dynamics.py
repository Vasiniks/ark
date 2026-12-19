"""§5 Motion: overdamped Langevin, Euler–Maruyama, Itô.

x_i <- x_i + μ F_i Δt + sqrt(2 μ k_B T(x_i) Δt) ξ_i,  ξ_i ~ N(0, I₂)
ξ_i = normals2(key(run_seed, MOVE), counter (step, i, 0, 0)) -> (ξx, ξy).
T is evaluated at the pre-move position (Itô). §5.1 positions wrap.

§5.2/§8.1 heat booking of a move step: the per-atom energy change
ΔE_i = E_i(new) − E_i(old) (E_i = ½ Σ_j U_pair, i.e. each pair term's change is
split equally between its two atoms) is booked to the bath class of atom i's
position *before* the move (the same point whose T drove the noise).
SPEC-AMBIGUITY: §8.1 says "booked at that atom's position" without saying
before or after the move; we use before (Itô-consistent).
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

from .config import P_DT, P_HOT, P_MU, P_T0
from .rng import normals2
from .temperature import temp_and_class
from .world import wrap


@njit(cache=True, parallel=True)
def move(pos, F, step, k0, k1, vents, vent_class, P, L, pos_new, T_old, cls_old):
    N = pos.shape[0]
    dt = P[P_DT]
    mu = P[P_MU]
    T0 = P[P_T0]
    hot = P[P_HOT]
    for i in prange(N):
        x = pos[i, 0]
        y = pos[i, 1]
        T, c = temp_and_class(x, y, vents, vent_class, T0, hot, L)
        T_old[i] = T
        cls_old[i] = c
        zx, zy = normals2(k0, k1, step, i, 0)
        amp = np.sqrt(2.0 * mu * T * dt)
        pos_new[i, 0] = wrap(x + mu * F[i, 0] * dt + amp * zx, L)
        pos_new[i, 1] = wrap(y + mu * F[i, 1] * dt + amp * zy, L)
