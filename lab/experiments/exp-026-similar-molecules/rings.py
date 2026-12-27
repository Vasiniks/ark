"""Added after the result, deciding nothing: why are 1095's lit molecules a little smaller (exp-020) and more alike (exp-026) than the same bonds
placed at random? Test of one idea: stored bonds close rings inside a molecule more often than randomly placed ones, so they link fewer molecules.

Every stored bond (6-6) of the lit world is put elsewhere at random (exp-027's control). Rings = bonds - atoms + molecules.
  PYTHONUTF8=1 oracle/.venv/Scripts/python.exe lab/experiments/exp-026-similar-molecules/rings.py      (about half a minute)"""
import json
import sys
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import bigworld as B  # noqa: E402
import exp019 as X  # noqa: E402
import exp026 as F  # noqa: E402
import exp027 as C  # noqa: E402

w = B.World("025", 1095, "lit", 31)
val = np.array(json.loads((w.start / "meta.json").read_text())["valence"])
K, k66 = len(val), 6 * len(val) + 6


def facts(pos, b, ty):
    size, nb, _, _, mol = B.molecules(pos, b, ty, w.L)
    i, j = X.edges(b)
    s = (ty[i] == 6) & (ty[j] == 6)
    deg = np.bincount(np.concatenate([i[s], j[s]]), minlength=len(ty))[ty == 6]            # stored bonds per atom of type 6
    d = pos[i[s]] - pos[j[s]]
    d -= w.L * np.round(d / w.L)
    return {"rings": int(nb.sum() - size.sum() + len(size)), "rings with 3 atoms or more, molecules": int((nb >= size).sum()), "size": float((nb * size).sum() / nb.sum()),
            "stored": int(s.sum()), "type 6 atoms with 0,1,2,3 stored": np.round(np.bincount(deg, minlength=4)[:4] / len(deg), 4).tolist(),
            "mean length": float(np.hypot(*d.T).mean())}


for t in (1800, 2400, 3000):
    pos, b, ty = F.state(w, t)
    n = C.bond_counts(ty, b, K)
    take = np.zeros_like(n)
    take[k66] = n[k66]
    rng = np.random.default_rng([26, t])
    less, _ = C.control(pos, b, ty, val, w.L, n - take, rng)
    back, short = C.control(pos, less, ty, val, w.L, n, rng)
    print(t, "without", facts(pos, less, ty))
    print(t, "real   ", facts(pos, b, ty))
    print(t, "random ", facts(pos, back, ty), f"no place {short:.1%}", flush=True)
