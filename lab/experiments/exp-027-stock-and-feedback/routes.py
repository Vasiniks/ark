"""Added after the result, deciding nothing: by which routes is the stored bond made and lost, and which of them does self-help speed up?
Event counts per type pair from final_state/events.json (whole world, vents included, all 2000 τ), saved snapshots for the mean number of bonds.
Check: made minus lost must equal the change in the number of these bonds, exactly.
  PYTHONUTF8=1 oracle/.venv/Scripts/python.exe lab/experiments/exp-027-stock-and-feedback/routes.py [--write]"""
import json
import sys
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(R / "engine/tools"), str(R / "oracle")]
import bigworld as B  # noqa: E402

ARMS, OUT = ("lit", "nohelp", "dark"), Path(__file__).parent


def bonds(f, ty, pair):
    b = np.fromfile(f, "<i4").reshape(-1, 4)
    i, k = np.nonzero(b >= 0)
    x, y = ty[i], ty[b[i, k]]
    return int(((np.minimum(x, y) == min(pair)) & (np.maximum(x, y) == max(pair))).sum() // 2)


def world(c, a):
    w, (p, q) = B.World("027a", c, a, 41), sorted(B.SELF_PAIR[c])
    d = w.piece(0)
    e, ty = json.loads((d / "final_state/events.json").read_text()), np.fromfile(d / "final_state/types.i32", "<i4")
    K, n, x = e["K"], e["nbins"], e["excitation"]
    pair = lambda v: np.array(v).reshape(K, K, n).sum(2)
    F, Br, XF, XB = pair(e["form_cnt"]), pair(e["break_cnt"]), pair(x["xform_cnt"]), pair(x["xbreak_cnt"])
    S = np.array(e["swap_cnt"]).reshape(K, K, K, n * n).sum(3)                  # [a][b][c]: a-b lost, b-c gained
    both = lambda M: int(M[p, q] + (M[q, p] if p != q else 0))
    lost = S.sum(2)                                                             # [a][b]
    gain = S.sum(0)                                                             # [b][c]
    keep = int(sum(S[a, b, a] for a, b in {(p, q), (q, p)}))                    # pair swapped for the same pair: no change
    r = {"load": both(XF), "unload": both(XB), "form": int(F[p, q]), "break": int(Br[p, q]), "swap_in": both(gain) - keep, "swap_out": both(lost) - keep}
    first, last = bonds(w.start / "bonds.i32", ty, (p, q)), bonds(d / "final_state/bonds.i32", ty, (p, q))
    r["closes"] = r["load"] + r["form"] + r["swap_in"] - r["unload"] - r["break"] - r["swap_out"] == last - first
    r["mean_bonds"] = float(np.mean([bonds(d / f"snapshots/bonds_{B.START + t * 1000}.i32", ty, (p, q)) for t in range(100, 2001, 100)]))
    return r


res = {str(c): {a: world(c, a) for a in ARMS} for c in B.SCREEN if all(B.ok(B.World("027a", c, a, 41).piece(0)) for a in ARMS)}
used = list(json.loads((OUT / "result-a.json").read_text())["gain"]["each"])
print("books close exactly in", sum(r["closes"] for v in res.values() for r in v.values()), "of", 3 * len(res), "worlds")
med = lambda f: (lambda q: f"{np.median(q):.2f} (middle half {np.quantile(q, .25):.2f} to {np.quantile(q, .75):.2f})")([f(res[c]) for c in used])
for a in ("lit", "nohelp"):
    out = lambda v: max(v[a]["unload"] + v[a]["break"] + v[a]["swap_out"], 1)
    made = lambda v: max(v[a]["load"] + v[a]["form"] + v[a]["swap_in"], 1)
    print(f"{a}: share of losses by swap {med(lambda v: v[a]['swap_out'] / out(v))}, by plain break {med(lambda v: v[a]['break'] / out(v))}, by unloading {med(lambda v: v[a]['unload'] / out(v))}")
    print(f"{a}: share of gains by loading {med(lambda v: v[a]['load'] / made(v))}, by swap {med(lambda v: v[a]['swap_in'] / made(v))}, by plain forming {med(lambda v: v[a]['form'] / made(v))}")
rate = lambda v, a, k: v[a][k] / max(v[a]["mean_bonds"], 1)
print("with / without self-help: loading events", med(lambda v: v["lit"]["load"] / max(v["nohelp"]["load"], 1)))
for k, t in (("unload", "unloading"), ("break", "plain break"), ("swap_out", "swap")):
    print(f"with / without self-help: loss per bond by {t}", med(lambda v: rate(v, "lit", k) / max(rate(v, "nohelp", k), 1e-9)))
if "--write" in sys.argv:
    (OUT / "routes.json").write_text(json.dumps(res, indent=1))
