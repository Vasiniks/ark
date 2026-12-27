"""exp-025, added after the result: is any molecule copied in ONE place?
The planned rule leaves out each of 25 regions in turn, so it cannot pass when all copies sit in one region. This looks for single spots.

Large molecules of the far zone, as in the plan. For every kind: k = its pairs closer than 20 σ, m = the number expected if the kinds were dealt
out at random; score = k ln(k/m) - (k - m) for k > m. The world's score is the highest of all kinds. The same is done per region (all kinds
together). Chance: the kinds are dealt out again 200 times over the same places. Planted: n neighbours are given one rare kind.
Run: PYTHONUTF8=1 oracle/.venv/Scripts/python.exe engine/tools/exp025_spots.py      (about a minute; writes spots.json)"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import bigworld as B  # noqa: E402

TIMES, DEALS, PLANT = (1000, 1500, 2000, 2500, 3000), 200, (3, 4, 5, 6, 8, 12)
JOBS = [(c, a, t) for c in (1095, 1007, 1016) for a in B.ARMS for t in TIMES]    # 1115 has almost no large molecules


def score(k, m):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(k > m, k * np.log(np.where(k > 0, k, 1) / m) - (k - m), 0.0)


def best(K, p, q, reg, nreg):
    """Highest score of any kind (and its pairs, its number in the world), and of any region."""
    n = np.bincount(K)
    same = K[p] == K[q]
    k = np.bincount(K[p[same]], minlength=len(n))
    rate = len(p) / (len(K) * (len(K) - 1) / 2)
    s = score(k, np.maximum(n * (n - 1) / 2 * rate, 1e-12))
    kr = np.bincount(reg[same], minlength=len(nreg))
    r = score(kr, nreg * (n * (n - 1.0)).sum() / (len(K) * (len(K) - 1.0)))
    i = int(s.argmax())
    return float(s[i]), float(r.max()), int(k[i]), int(n[i])


def one(job):
    import exp019 as X
    c, a, t = job
    w = B.World("025", c, a, 31)
    d, step = w.piece((t - 1) // 500), B.START + t * 1000
    ty = np.fromfile(d / "final_state/types.i32", "<i4")
    pos = np.fromfile(d / f"snapshots/pos_{step}.f32", "<f4").astype(float).reshape(-1, 2)
    b = np.fromfile(d / f"snapshots/bonds_{step}.i32", "<i4").reshape(-1, 4).astype(np.int64)
    size, _, h, cen, _ = B.molecules(pos, b, ty, w.L)
    k = 2 * w.tiles
    v = (cen * k / w.L) % 1.0 - 0.5
    use = (size >= B.LEAST) & (np.hypot(v[:, 0], v[:, 1]) * w.L / k >= B.R_FAR)
    C, K = cen[use], np.unique(h[use], return_inverse=True)[1].ravel()
    p, q = X.close_pairs(C, w.L, B.NEAR)
    reg = np.floor(C[p] / w.L * B.REGIONS).astype(int) % B.REGIONS
    reg = reg[:, 0] * B.REGIONS + reg[:, 1]
    nreg = np.bincount(reg, minlength=B.REGIONS ** 2)
    rng = np.random.default_rng([c, a == "lit", t])
    seen = best(K, p, q, reg, nreg)
    deal = np.array([best(rng.permutation(K), p, q, reg, nreg)[:2] for _ in range(DEALS)])
    bar = np.quantile(deal, 0.99, 0)
    found = {}
    for n in PLANT:                                                            # one rare kind given to n molecules around a random one
        hit = 0
        for _ in range(20):
            o = rng.integers(len(C))
            off = C - C[o]
            off -= w.L * np.round(off / w.L)
            K2 = rng.permutation(K)
            K2[np.argsort((off ** 2).sum(1))[:n]] = K.max() + 1
            hit += int(best(K2, p, q, reg, nreg)[0] > bar[0])
        found[n] = hit
    return {"kind": seen[0], "kind_chance99": float(bar[0]), "p_kind": float((1 + (deal[:, 0] >= seen[0]).sum()) / (DEALS + 1)), "pairs": seen[2], "in_world": seen[3],
            "region": seen[1], "region_chance99": float(bar[1]), "p_region": float((1 + (deal[:, 1] >= seen[1]).sum()) / (DEALS + 1)), "planted_found_of_20": found}


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as ex:
        res = {f"{c}-{a}-{t}": r for (c, a, t), r in zip(JOBS, ex.map(one, JOBS))}
    for k, r in res.items():
        print(f"{k:14s} best kind {r['kind']:7.1f} (99% of deals below {r['kind_chance99']:5.1f}, p {r['p_kind']:.3f}; {r['pairs']} pairs, {r['in_world']} in the world)"
              f"  best region {r['region']:6.1f} ({r['region_chance99']:4.1f}, p {r['p_region']:.3f})  planted found: {r['planted_found_of_20']}")
    (R / "lab/experiments/exp-025-larger-worlds/spots.json").write_text(json.dumps(res, indent=1))
