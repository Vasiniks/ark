import sys, json, numpy as np
from pathlib import Path
R = Path(sys.argv[1]); sys.path[:0] = [str(R/"engine/tools"), str(R/"oracle")]
import bigworld as B
rng = np.random.default_rng(5)
for c in (1095, 1007, 1016):
    S = {a: [r for r in B.series(B.World("025", c, a, 31), range(6)) if r["t"] > 1500] for a in ("lit","dark")}
    base = B.compare_copies(S["lit"], S["dark"])
    want = np.mean([sum(r["near_all"])*r["repeats_far"] for r in S["lit"]])
    se = abs(np.log(base["ratio"])/base["z"]) if base["z"] else np.nan
    line = [f"{c}: expected by chance {want:.1f} pairs per snapshot, found {base['same_pairs_per_snapshot']:.1f}, error of ln(ratio) {se:.3f}"]
    # plant extra copies, spread over the world like the chance pairs or gathered in one of the 25 regions, and rerun the committed rule
    for f in (2, 2.5, 3, 4, 6):
        for how in ("spread", "one place"):
            n = 0
            for t in range(40):
                L = []
                spot = rng.integers(25)
                extra = rng.poisson(max(f*want - base["same_pairs_per_snapshot"], 0))    # the same extra pairs stay for all snapshots
                put = np.bincount(rng.integers(0, 25, extra) if how == "spread" else np.full(extra, spot), minlength=25)
                for r in S["lit"]:
                    q = dict(r); q["near_same"] = (np.array(r["near_same"]) + put).tolist(); L.append(q)
                n += B.compare_copies(L, S["dark"])["pass"]
            line.append(f"  {f}x {how}: {n}/40")
    print("\n".join(line))
