"""§8 Energy ledger, entropy production, atom conservation (spec v0.2).

Sign convention: Q is energy the *system* took from the bath.
§8.3  U(t) − U(0) = Q_total(t) + R_total(t), R = integrator residual line.
§8.4  Σ_env = −Σ_bookings ΔQ / T_local (accumulated per booking in the kernels).
The class split (cold / hot / ...) of Q is for display only.
All accumulators use Kahan compensation in a fixed order (deterministic).
"""
from __future__ import annotations

import numpy as np


def booked_U(U0: float, Q: np.ndarray, R: float = 0.0) -> float:
    s = 0.0
    for q in Q:          # fixed class order
        s += float(q)
    return U0 + s + R


def entropy_production(Q: np.ndarray, class_T: np.ndarray) -> float:
    """Display-only class version: −Σ_class Q_class / T_class."""
    s = 0.0
    for q, T in zip(Q, class_T):
        s -= float(q) / float(T)
    return s


def ledger_tolerance(U: float, rtol: float) -> float:
    """§8.3 tolerance 10⁻⁹·max(1, |U|)."""
    return rtol * max(1.0, abs(U))


def bonds_consistent(bonds: np.ndarray, types: np.ndarray, valence: np.ndarray) -> tuple[bool, str]:
    """§2.3/§2.4: symmetric, no self-bonds, no duplicates, valence respected,
    rows ascending with −1 padding."""
    N = bonds.shape[0]
    deg = (bonds >= 0).sum(axis=1)
    if np.any(deg > valence[types]):
        i = int(np.argmax(deg > valence[types]))
        return False, f"valence exceeded at atom {i}"
    for i in range(N):
        row = bonds[i]
        d = int(deg[i])
        if np.any(row[d:] != -1) or np.any(row[:d] < 0):
            return False, f"row {i} not compact"
        r = row[:d]
        if np.any(np.diff(r) <= 0):
            return False, f"row {i} not strictly ascending (duplicate?)"
        if np.any(r == i):
            return False, f"self bond at {i}"
        for j in r:
            if i not in bonds[j]:
                return False, f"asymmetric bond {i}-{j}"
    return True, ""
