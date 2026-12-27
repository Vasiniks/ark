"""exp-025, reported beside the verdict (nothing here decides).
1. The 10^4-atom worlds of exp-023 (lit, same machine), measured with exp-025's own code over the same span, against the 10^6-atom worlds.
2. How weak a density wave each pattern test could still have passed. Written after the result.
Run: PYTHONUTF8=1 oracle/.venv/Scripts/python.exe engine/tools/exp025_compare.py      (about 20 s; writes compare.json)"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import bigworld as B  # noqa: E402

LAB = R / "lab/experiments/exp-025-larger-worlds"
SMALL = [(c, s) for c in (1095, 1115) for s in (11, 12, 13)]


def small(job):
    c, s = job
    d, w = R / f"runs/exp-023/exp-023-c{c}-lit-s{s}", B.World("025", c, "lit", s, tiles=1)
    ty, pairs = np.fromfile(d / "final_state/types.i32", "<i4"), B.storage_pairs(c)
    rows = [B.snapshot(d, B.START + t * 1000, w, ty, pairs) for t in range(B.WINDOW + 100, 3001, 100)]
    return {n: float(np.mean([r[n] for r in rows])) for n in ("size", "large", "stored", "bonds", "largest", "repeats")}


def weakest(tests, c, waves):
    """A single wave of relative amplitude A among n points adds n A²/4 to its own mode; the band's mean has to reach the bar."""
    rows = [r for k in range(6) for r in json.loads((R / f"runs/exp-025/series/exp-025-c{c}-lit-s31-p{k:02d}.json").read_text()) if r["t"] > B.WINDOW]
    out = {}
    for f, n in (("s_large", "large"), ("s_stored", "stored")):
        lit, dark = (np.array([q[a] for q in tests[f"{c}-s31"][f]]) for a in ("lit", "dark"))
        bar = np.maximum(B.LIT_WAVE, dark * np.maximum(B.RATIO, np.exp(B.Z_WAVE * np.sqrt(2 / waves))))
        out[f] = np.sqrt(4 * (bar - lit) * np.mean([r[f + "_null"] for r in rows], 0) * waves / np.mean([r[n] for r in rows])).round(3).tolist()
    return out


if __name__ == "__main__":
    big = json.loads((LAB / "result.json").read_text())
    with ProcessPoolExecutor(3) as ex:
        got = dict(zip(SMALL, ex.map(small, SMALL)))
    res = {"small_vs_big": {}, "weakest_wave": {}}
    for c in (1095, 1115):
        for n in ("size", "large", "stored", "bonds", "largest", "repeats"):
            v = np.array([got[c, s][n] for s in (11, 12, 13)])
            b = big["worlds"][f"{c}-lit-s31"][n] / (100 if n in ("large", "stored", "bonds") else 1)      # counts per 10^4 atoms
            res["small_vs_big"][f"{c} {n}"] = {"small": v.tolist(), "big": b, "difference": float(b / v.mean() - 1) if v.mean() else None}
            print(c, f"{n:8s} small {np.round(v, 5)}  big {b:.5g}", f"  {b / v.mean() - 1:+.1%}" if v.mean() else "")
    waves = B.n_waves(B.World("025", 1095, "lit", 31).L, 10)
    for c in (1095, 1007, 1115, 1016):
        res["weakest_wave"][c] = weakest(big["tests"], c, waves)
        print(c, "weakest single wave that passes, relative amplitude per band:", res["weakest_wave"][c])
    (LAB / "compare.json").write_text(json.dumps(res, indent=1))
