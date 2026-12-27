"""exp-025, looked at afterwards (decides nothing): how unevenly are ALL atoms spread, lit against dark, over the run?
Same bands and the same spectrum as the planned tests; 1 would be random points. Writes atoms.json.
Run: PYTHONUTF8=1 oracle/.venv/Scripts/python.exe engine/tools/exp025_atoms.py      (under a minute)"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import bigworld as B  # noqa: E402

TIMES = (100, 500, 1000, 2000, 3000)                                           # τ after the switch
JOBS = [(c, a) for c in (1095, 1007, 1115, 1016) for a in B.ARMS]


def one(job):
    c, a = job
    w, out = B.World("025", c, a, 31), []
    for t in TIMES:
        pos = np.fromfile(w.piece((t - 1) // 500) / f"snapshots/pos_{B.START + t * 1000}.f32", "<f4").astype(float).reshape(-1, 2)
        out.append(B.spectrum(pos, w.L, w.tiles))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex:
        res = {f"{c}-{a}": r for (c, a), r in zip(JOBS, ex.map(one, JOBS))}
    print("power of the atom density per band (over 160, 80-160, 40-80 σ) at τ", TIMES)
    for k, r in res.items():
        print(k, " | ".join(" ".join(f"{x:.1f}" for x in q) for q in r))
    (R / "lab/experiments/exp-025-larger-worlds/atoms.json").write_text(json.dumps({"times": TIMES, "bands": ["160-inf", "80-160", "40-80"], "power": res}, indent=1, default=float))
