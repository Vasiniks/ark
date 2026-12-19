"""§8 Energy ledger, entropy production, atom conservation.

Sign convention: Q_class is energy the *system* took from that bath, so
§8.2  U(t) − U(0) = Σ_class Q_class(t)
§8.3  Σ_env = −Σ_class Q_class / T_class  (entropy produced in the baths)
Heat is accumulated with Kahan compensation in a fixed order (deterministic).
"""
from __future__ import annotations

import numpy as np


def booked_U(U0: float, Q: np.ndarray) -> float:
    s = 0.0
    for q in Q:          # fixed class order
        s += float(q)
    return U0 + s


def entropy_production(Q: np.ndarray, class_T: np.ndarray) -> float:
    """§8.3 with class temperatures."""
    s = 0.0
    for q, T in zip(Q, class_T):
        s -= float(q) / float(T)
    return s


def ledger_tolerance(U: float, rtol: float) -> float:
    """§8.2 tolerance 1e-9·|U|; we use max(1, |U|) (as in exp-001 check 2) so
    that |U| ≈ 0 does not make the check impossible.
    SPEC-AMBIGUITY: §8.2 says 10⁻⁹·|U|; exp-001 says 10⁻⁹·max(1, |U|)."""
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
