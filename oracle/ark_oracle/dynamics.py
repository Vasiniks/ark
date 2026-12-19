"""§5 Motion: overdamped Langevin (v0.2.2: Leimkuhler–Matthews, ADR-0012).

LM (default, integrator = "lm"):
  x_i <- x_i + μ F_i Δt + sqrt(2 μ k_B T(x_i) Δt) (ξ_i^(n) + ξ_i^(n+1)) / 2
Euler–Maruyama (integrator = "euler", kept for comparison only; v0.2.1 §5):
  x_i <- x_i + μ F_i Δt + sqrt(2 μ k_B T(x_i) Δt) ξ_i^(n)

ξ_i^(k) = normals2(key(run_seed, MOVE), counter (k, i, 0, 0)) -> (ξx, ξy)
(Box–Muller on the four words of one counter, §10.1). Step n uses counters n and
n+1. The next step's noise is regenerated from its counter, never carried as
hidden state, so determinism, chunking, thread count and checkpoint/resume are
unaffected. T is evaluated at the pre-move position for both noise terms
(ADR-0012 convention; exact at uniform T). §5.1 positions wrap.

This kernel also records T(x_i) and the display bath class at the pre-move
position, which is where §8.1 books the atom's Sekimoto heat (see simulation.py).
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

from .config import P_DT, P_HOT, P_MU, P_T0
from .rng import normals2
from .temperature import temp_and_class
from .world import wrap

INTEGRATOR_EULER = 0
INTEGRATOR_LM = 1
INTEGRATORS = {"euler": INTEGRATOR_EULER, "lm": INTEGRATOR_LM}


def integrator_id(name: str) -> int:
    try:
        return INTEGRATORS[name]
    except KeyError:
        raise ValueError(f"unknown integrator {name!r}; expected one of {sorted(INTEGRATORS)}") from None


@njit(cache=True, parallel=True)
def move(pos, F, step, k0, k1, vents, vent_class, P, L, pos_new, T_old, cls_old, integrator):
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
        if integrator == INTEGRATOR_LM:
            wx, wy = normals2(k0, k1, step + 1, i, 0)
            zx = 0.5 * (zx + wx)
            zy = 0.5 * (zy + wy)
        amp = np.sqrt(2.0 * mu * T * dt)
        pos_new[i, 0] = wrap(x + mu * F[i, 0] * dt + amp * zx, L)
        pos_new[i, 1] = wrap(y + mu * F[i, 1] * dt + amp * zy, L)
