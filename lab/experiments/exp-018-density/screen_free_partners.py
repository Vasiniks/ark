"""Exploratory, CPU only, no new runs: how often do the two atoms of a stored pair meet with free valence?

For every exp-003 chemistry with a storage-capable pair, the start state gives
  meet = (p_a + p_b) * f_a * f_b * 1e4 for a != b, and p_a * f_a^2 * 1e4 for a == b (corrected 2026-12-21: same-type pairs
  were counted twice),  f = atoms of the type below full valence / N,  p = excited fraction under light.
It is compared with the stored stock S = F9 - F0 where cap + light has been run (exp-015, seed 1).
"""
import json, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "engine" / "tools"))
import exp015 as X  # noqa: E402
M = X.M
known = {}
for c, v in json.load(open(ROOT / "lab/experiments/exp-015-catalysis-cap/result.json"))["summary"].items():
    b = v["far_primary_bonds"]; known[(int(c), tuple(sorted(v["pair"])))] = b["F9"] - b["F0"]
rows = []
for s in range(1001, 1121):
    if not M.exp003_has(s):
        continue
    t = M.chem_tables(s)
    sp = M.storage_pairs(t)
    if not sp:
        continue
    d = ROOT / f"runs/exp-003-c{s}-D/final_state"
    ty = np.fromfile(d / "types.i32", dtype=np.int32); N = len(ty)
    deg = (np.fromfile(d / "bonds.i32", dtype=np.int32).reshape(N, -1) >= 0).sum(1)
    val, E = np.asarray(t["valence"]), np.asarray(t["Estar"], float)
    free = deg < val[ty]
    f = np.array([np.count_nonzero(free & (ty == k)) for k in range(len(val))]) / N
    p = 1 / (1 + np.exp(E / 3.0))
    bonds = np.fromfile(d / "bonds.i32", dtype=np.int32).reshape(N, -1)
    i, j = np.repeat(np.arange(N), bonds.shape[1]), bonds.ravel()
    ti, tj = ty[i[j > i]], ty[j[j > i]]

    def start(a, b):
        """Stored-pair bonds already in the start state, per 1e4 atoms."""
        return int(np.count_nonzero(((ti == a) & (tj == b)) | ((ti == b) & (tj == a)))) * 1e4 / N

    def ceiling(a, b):
        """Most stored-pair bonds that valence and type counts allow, per 1e4 atoms."""
        na, nb = (np.count_nonzero(ty == k) * int(val[k]) for k in (a, b))
        return (na / 2 if a == b else min(na, nb)) * 1e4 / N
    for q in sp:
        a, b = q["a"], q["b"]
        rows.append({"seed": s, "pair": (a, b), "meet": float((p[a] + (p[b] if a != b else 0.0)) * f[a] * f[b] * 1e4), "f_a": f[a], "f_b": f[b],
                     "val": (int(val[a]), int(val[b])), "start": start(a, b), "ceiling": ceiling(a, b),
                     "B": q["B"], "lam_self": X.lam_self(t, a, b), "S": known.get((s, tuple(sorted((a, b)))))})
rows.sort(key=lambda r: -r["meet"])
print(len({r["seed"] for r in rows}), "chemistries,", len(rows), "storage-capable pairs")
for i, r in enumerate(rows):
    if i < 14 or r["S"] is not None:
        print(f"{i+1:3d}  {r['seed']} {r['pair']}  meet {r['meet']:6.2f}  free {r['f_a']:.3f} {r['f_b']:.3f}  B {r['B']:.2f}"
              f"  self-cat {r['lam_self']:.2f}  valence {r['val']}  at start {r['start']:.0f}  ceiling {r['ceiling']:.0f}  stock {'' if r['S'] is None else round(r['S'], 1)}")
k = [r for r in rows if r["S"] is not None]
x, y = np.array([r["meet"] for r in k]), np.array([r["S"] for r in k])
rk = lambda v: np.argsort(np.argsort(v)).astype(float)
print("rank correlation of meet with stock, n =", len(k), ":", round(float(np.corrcoef(rk(x), rk(y))[0, 1]), 2))
