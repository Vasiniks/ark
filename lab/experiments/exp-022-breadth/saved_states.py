"""Zero-run look (exploratory) for the breadth screen: size, kinds and repeats of molecules in every saved final state.

exp-003: 120 drawn chemistries, vents on (D) and off (E), spec v0.2.3, 700 τ. Also every saved v0.6 world (F9, 3000 τ).
  $PY lab/experiments/exp-022-breadth/saved_states.py
"""
import json
import pathlib
import re
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[3]
sys.path[:0] = [str(REPO / "engine/tools"), str(REPO / "oracle"), str(REPO / "lab/experiments/exp-019-free-partners")]
from exp021 import molecules  # noqa: E402


def look(d):
    ty = np.fromfile(d / "types.i32", "<i4")
    b = np.fromfile(d / "bonds.i32", "<i4").reshape(len(ty), -1)
    size, h = molecules(None, b, ty)
    out = {"mean": len(ty) / len(size), "largest": int(size.max()), "kinds": len(np.unique(h))}
    for least in (4, 6, 8, 12):
        k = np.unique(h[size >= least], return_counts=True)[1]
        n = int(k.sum())
        out[f"n{least}"], out[f"pairs{least}"] = n, int((k * (k - 1)).sum() // 2)
        out[f"rep{least}"] = float((k * (k - 1)).sum() / (n * (n - 1))) if n > 1 else 0.0
        out[f"top{least}"] = int(k.max()) if n else 0
    return out


res = {}
for d in sorted((REPO / "runs").iterdir()):
    if re.fullmatch(r"exp-003-c\d{4}-[DE]", d.name) or re.fullmatch(r"exp-01[589]-c\d{4}.*F[09](s2)?", d.name):
        if (d / "final_state/bonds.i32").exists():
            res[d.name] = look(d / "final_state")
(pathlib.Path(__file__).parent / "saved_states.json").write_text(json.dumps(res, indent=0))
cols = ("mean", "largest", "kinds", "n4", "rep4", "top4", "n8", "rep8", "top8", "n12", "top12")
print(len(res), "states\n" + f"{'':24s}" + "".join(f"{c:>9s}" for c in cols))
line = lambda k: f"{k:24s}" + "".join(f"{res[k][c]:9.4g}" for c in cols)
D = [k for k in res if k.endswith("-D")]
print("exp-003 vents on, highest repeats (>= 8 atoms, at least 30 such molecules)")
for k in sorted((k for k in D if res[k]["n8"] >= 30), key=lambda k: -res[k]["rep8"])[:12]:
    print(line(k)); print(line(k[:-1] + "E"))
print("v0.6 worlds, 3000 τ")
for k in res:
    if not k.startswith("exp-003"):
        print(line(k))
