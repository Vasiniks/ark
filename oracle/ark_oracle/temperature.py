"""§7 Temperature landscape and §8.1 bath classes.

vents: float64 array [nv, 4] with rows (cx, cy, R, T_v).
T(x) = T0 + Σ_v (T_v − T0) s(|x − c_v| / R_v)   (§7.1, minimum-image distance)
s(q) = 1 for q ≤ 0.8, 0 for q ≥ 1.2, cubic Hermite in between:
       t = (q − 0.8)/0.4,  s = 1 − (3t² − 2t³).

Bath classes (§8.1): class 0 = "cold" (background T0). Each distinct vent
temperature gets its own class (1, 2, ...), with class temperature T_v.
A point belongs to class 0 if |T(x) − T0| ≤ hot_threshold, otherwise to the
class of the vent with the largest |(T_v − T0) s_v(x)| (lowest vent index on ties).

SPEC-AMBIGUITY (§8.1): the spec says "hot when T > T0 + 0.05"; we use |T − T0|
so that a vent colder than T0 also gets its own class. Identical for hot vents.
SPEC-AMBIGUITY (§8.3): points in the smoothstep ramp have T between T0 and T_v,
but the class temperature is T_v. We report the spec's Σ_env = −Σ Q_c / T_c
(class temperatures) and additionally an exact local version −Σ ΔE / T(x)
booked per event ("entropy_prod_local"). They coincide at uniform T.
"""
from __future__ import annotations

import numpy as np
from numba import njit


def vents_array(vents: list) -> np.ndarray:
    if not vents:
        return np.zeros((0, 4), dtype=np.float64)
    return np.array([[v["x"], v["y"], v["R"], v["T"]] for v in vents], dtype=np.float64)


def bath_classes(vents: np.ndarray, T0: float):
    """Return (vent_class int64[nv], class_T float64[nc], class_names list)."""
    temps = []
    vc = np.zeros(len(vents), dtype=np.int64)
    for i, v in enumerate(vents):
        Tv = float(v[3])
        match = [j for j, t in enumerate(temps) if abs(t - Tv) < 1e-12]
        if match:
            vc[i] = match[0] + 1
        else:
            temps.append(Tv)
            vc[i] = len(temps)
    class_T = np.array([T0] + temps, dtype=np.float64)
    if len(temps) == 1:
        names = ["cold", "hot"]
    else:
        names = ["cold"] + [f"T{t:g}" for t in temps]
    return vc, class_T, names


@njit(cache=True, inline="always")
def smoothstep(q):
    if q <= 0.8:
        return 1.0
    if q >= 1.2:
        return 0.0
    t = (q - 0.8) / 0.4
    return 1.0 - (3.0 * t * t - 2.0 * t * t * t)


@njit(cache=True)
def temp_and_class(x, y, vents, vent_class, T0, hot_thr, L):
    """§7.1 local temperature and §8.1 bath class at (x, y)."""
    T = T0
    best = 0.0
    bestv = -1
    for v in range(vents.shape[0]):
        dx = x - vents[v, 0]
        dy = y - vents[v, 1]
        dx -= L * np.rint(dx / L)
        dy -= L * np.rint(dy / L)
        q = np.sqrt(dx * dx + dy * dy) / vents[v, 2]
        c = (vents[v, 3] - T0) * smoothstep(q)
        T += c
        if abs(c) > best:
            best = abs(c)
            bestv = v
    cls = 0
    if abs(T - T0) > hot_thr and bestv >= 0:
        cls = vent_class[bestv]
    return T, cls


def temperature_field(vents, T0, L, n=200):
    """T on an n×n grid (for rendering/diagnostics only)."""
    vc = np.zeros(len(vents), dtype=np.int64)
    out = np.zeros((n, n))
    for iy in range(n):
        for ix in range(n):
            out[iy, ix] = temp_and_class((ix + 0.5) * L / n, (iy + 0.5) * L / n, vents, vc, T0, 0.05, L)[0]
    return out
