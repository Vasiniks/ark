"""Added after the result, deciding nothing: does the gain from self-help last, or is it left over from filling at different speeds?
Reads result-a.json only (stock above dark, one value per 100 τ). Ratio = stock in lit / stock with no self-help.
  python -I -X utf8 lab/experiments/exp-027-stock-and-feedback/fade.py"""
import json
import random
import statistics as S
from pathlib import Path

ch = json.loads((Path(__file__).parent / "result-a.json").read_text())
used = list(ch["gain"]["each"])
C = {c: {a: ch["chemistries"][c]["stock"][a]["course"] for a in ("lit", "nohelp")} for c in used}
rng = random.Random(27)


def mean(c, a, i, j):
    return max(S.fmean(C[c][a][i:j]), 1.0)


def median_ci(q):
    b = sorted(S.median(rng.choices(q, k=len(q))) for _ in range(5000))
    return f"{S.median(q):.2f} [{b[125]:.2f}, {b[4874]:.2f}]"


print("chemistries", len(used))
for i, j in ((0, 5), (5, 10), (10, 15), (15, 20), (18, 20)):
    q = [mean(c, "lit", i, j) / mean(c, "nohelp", i, j) for c in used]
    print(f"{100 * i:5d} to {100 * j:4d} τ: ratio {median_ci(q)}, above 1 in {sum(x > 1 for x in q)}, 1.25 or more in {sum(x >= 1.25 for x in q)}")
for a in ("lit", "nohelp"):
    q = [mean(c, a, 15, 20) / mean(c, a, 10, 15) for c in used]
    print(f"growth of the stock from 1000-1500 to 1500-2000 τ, {a}: {median_ci(q)}, more than 5% in {sum(x > 1.05 for x in q)}, more than 10% in {sum(x > 1.10 for x in q)}")
fall = [mean(c, "lit", 15, 20) / mean(c, "nohelp", 15, 20) - mean(c, "lit", 10, 15) / mean(c, "nohelp", 10, 15) for c in used]
print(f"ratio lower in the last 500 τ than in the 500 before: {sum(x < 0 for x in fall)} of {len(fall)}")
