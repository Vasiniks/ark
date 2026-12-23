"""Exploratory: how repeats move over time and between seeds in saved v0.6 worlds, to choose run length and thresholds.

  $PY lab/experiments/exp-022-breadth/noise.py
"""
import concurrent.futures as cf
import pathlib
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[3]
sys.path[:0] = [str(REPO / "engine/tools"), str(REPO / "oracle"), str(REPO / "lab/experiments/exp-019-free-partners")]
import exp021 as E  # noqa: E402

RUNS = ["exp-015-c1016-F9", "exp-015-c1016-F9s2", "exp-015-c1016-F0", "exp-015-c1016-F0s2", "exp-015-c1062-F9", "exp-015-c1062-F0",
        "exp-018-c1016-d02-F9", "exp-018-c1016-d02-F0", "exp-019-c1095-F9", "exp-015-c1043-F9"]


def series(name):
    import swap_null as Q
    ctx, out = Q.X.Z.RunCtx(REPO / "runs" / name), []
    steps = sorted({int(f.stem.split("_")[1]) for f in (REPO / "runs" / name / "snapshots").glob("pos_*.f32")})
    for st in steps:
        size, h = E.molecules(None, ctx.load(st)[1], ctx.types)
        out.append((st / 1000 - 700, E.repeats(size, h), (size >= 8).sum()))
    return name, np.array(out)


if __name__ == "__main__":
    print("repeats (>= 8 atoms) x 1000; late = 100 τ blocks after 1500 τ")
    with cf.ProcessPoolExecutor(3) as ex:
        for name, a in ex.map(series, RUNS):
            t, r = a[:, 0], 1000 * a[:, 1]
            m = lambda lo, hi: np.nanmean(r[(t > lo) & (t <= hi)]) if ((t > lo) & (t <= hi)).any() else np.nan
            b = np.array([m(x, x + 100) for x in range(1500, 3000, 100)])
            x = b - b.mean()
            print(f"{name:22s} by 500 τ:", " ".join(f"{m(k, k + 500):6.2f}" for k in range(0, 3000, 500)),
                  f"  n {a[:, 2].mean():4.0f}  late sd/mean {b.std(ddof=1) / b.mean():.2f}  r1 {(x[1:] * x[:-1]).sum() / (x * x).sum():+.2f}")
