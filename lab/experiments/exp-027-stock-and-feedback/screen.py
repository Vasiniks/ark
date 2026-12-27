"""Draws chemistries 2001-12000 and lists those with many free partners AND a storage bond that its own atoms catalyse.  No simulation.

storage pair: exp-013's rule. Self-catalysed: exp-015's, λ_self >= 1.5. Free partners: exp-019's `meet`, but the free share of each type comes
from a mean-field balance of bonds instead of a start state (checked against exp-019's six measured values: within 10%).
  PYTHONUTF8=1 oracle/.venv/Scripts/python.exe lab/experiments/exp-027-stock-and-feedback/screen.py      (10 s; writes screen.json)"""
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import exp013 as M  # noqa: E402
import exp015 as E  # noqa: E402

SEEDS, MEET, RHO, KV = range(2001, 12001), 300, 0.4, 2.5                      # KV: area of the bond well in σ²
KNOWN = {1115: 1583, 1103: 856, 1041: 462, 1102: 445, 1095: 206, 1094: 169}   # exp-019's table


def free(t):
    f, v = np.array(t["fractions"]), np.array(t["valence"], float)
    k, F = KV * np.exp(-np.array(t["B"])), f * v * RHO
    for _ in range(4000):
        F = 0.5 * F + 0.5 * f * v * RHO / (1 + k @ F)
    return 1 - (1 - F / (f * v * RHO)) ** v


def one(s):
    t, out = M.chem_tables(s), []
    prs = M.storage_pairs(t)
    fr = free(t) if prs else None
    for p in prs:
        a, b = p["a"], p["b"]
        x, (pa, pb) = np.array(t["fractions"]) * fr, (1 / (1 + math.exp(t["Estar"][k] / 3)) for k in (a, b))
        out.append({"pair": [a, b], "meet": 1e4 * float(pa * x[a] ** 2 if a == b else (pa + pb) * x[a] * x[b]), "lam_self": float(E.lam_self(t, a, b)),
                    "B": p["B"], "valence": [t["valence"][a], t["valence"][b]], "share": [t["fractions"][a], t["fractions"][b]]})
    return s, out


if __name__ == "__main__":
    for c, want in KNOWN.items():
        got = max(p["meet"] for p in one(c)[1])
        assert abs(got / want - 1) < 0.1, (c, got, want)
    with ProcessPoolExecutor(6) as ex:
        res = {s: r for s, r in ex.map(one, SEEDS, chunksize=100) if r}
    both = {s: [p for p in r if p["lam_self"] >= 1.5 and p["meet"] >= MEET] for s, r in res.items()}
    both = {s: r for s, r in both.items() if r}
    n = {"drawn": len(SEEDS), "can_store": len(res), "self_catalysed": sum(any(p["lam_self"] >= 1.5 for p in r) for r in res.values()),
         "many_free_partners": sum(any(p["meet"] >= MEET for p in r) for r in res.values()), "both": len(both)}
    print(n)
    Path(__file__).with_name("screen.json").write_text(json.dumps({**n, "chemistries": both}, indent=1))
