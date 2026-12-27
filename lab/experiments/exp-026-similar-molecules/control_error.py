"""Added after the result, deciding nothing: how far off is the random-placement control itself, in chemistry 1095?

Bonds are taken out of a world at random and the same number is put back at random. If the control were perfect, relatives would stay the same.
 A. dark world: for every bond type, as many bonds as energy changed (at most 60% of the type)
 B. lit world: every stored bond (pair 6-6) is taken out and put back elsewhere. This asks the real question on lit's own positions.
  PYTHONUTF8=1 oracle/.venv/Scripts/python.exe lab/experiments/exp-026-similar-molecules/control_error.py      (about half a minute)"""
import json
import sys
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import bigworld as B  # noqa: E402
import exp026 as F  # noqa: E402
import exp027 as C  # noqa: E402
import similar as S  # noqa: E402

lit, dark = (B.World("025", 1095, a, 31) for a in B.ARMS)
val, T = np.array(json.loads((lit.start / "meta.json").read_text())["valence"]), 2400
K = len(val)


def family(w, pos, b, ty):
    s, f, *_ = F.large(w, pos, b, ty)
    return S.family_share(s, f, np.random.default_rng(1)), len(s) - 1


def out_and_back(w, pos, b, ty, take, rng):
    n = C.bond_counts(ty, b, K)
    less, _ = C.control(pos, b, ty, val, w.L, n - take, rng)
    back, short = C.control(pos, less, ty, val, w.L, n, rng)
    return back, short


S.family_share = lambda s, f, rng: float(S.pairs_alike(s, f, *S.random_pairs(len(s) - 1, 4_000_000, rng), S.LIKE).mean())
rng, L, D = np.random.default_rng(26), F.state(lit, T), F.state(dark, T)
cl, cd = (C.bond_counts(q[2], q[1], K) for q in (L, D))
stored = np.zeros_like(cl)
stored[6 * K + 6] = cl[6 * K + 6]
for name, w, q, take in (("A dark, as many of each type as energy changed", dark, D, np.minimum(np.abs(cl - cd), (0.6 * cd).astype(np.int64))),
                         ("B lit, all stored bonds put elsewhere", lit, L, stored)):
    pos, b, ty = q
    back, short = out_and_back(w, pos, b, ty, take, rng)
    (x, n), (y, m) = family(w, pos, b, ty), family(w, pos, back, ty)
    print(f"{name}: {take.sum()} bonds moved ({short:.1%} found no place); relatives {x:.5f} before, {y:.5f} after, before / after {x / y:.3f}; large {n} / {m}")
print("bond types changed most by energy:", [(int(k // K), int(k % K), int(cd[k]), int(cl[k])) for k in np.argsort(-np.abs(cl - cd))[:6]])
