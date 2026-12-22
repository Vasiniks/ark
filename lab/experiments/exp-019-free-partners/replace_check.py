"""Is the 1095 left-over a flaw of the swap null? (exploratory, zero runs, after the exp-019 result)

In each arm on its own: take out every far storage-pair bond and put the same number back at random, by the rule of the
swap null. Same snapshot before and after, so there is little noise. Growth = O2 with the bonds / O2 without them - 1.
If random placement overshoots in F0 as well, per bond, the null misplaces bonds and the left-over is no evidence of order.

usage: replace_check.py CHEM RUN_PREFIX [SEED_SUFFIX]
"""
import sys

import numpy as np

import swap_null as Q

X = Q.X


def main(chem, prefix, suffix=""):
    ci, tp = X.W.ci_full(chem), X.TP_MAIN
    K, val = len(ci["Estar"]), np.asarray(ci["valence"])
    times = np.array([t for t in tp.coarse_times() if t > tp.late[0]])
    rng = np.random.default_rng(chem)
    for a in X.ARMS:
        c = X.Z.RunCtx(X.RUNS / f"{prefix}-{a}{suffix}")
        rows, nb, miss = [], 0, 0
        for t in times:
            p, b = c.load(X.START_STEP + X.E.tstep(t))
            i, j = X.edges(b)
            lo, hi = np.minimum(c.types[i], c.types[j]), np.maximum(c.types[i], c.types[j])
            st = np.zeros(len(i), bool)
            for q in ci["pairs"]:
                st |= (lo == q[0]) & (hi == q[1])
            st &= Q.far_bonds(p, i, j, c)
            bare = Q.table(i[~st], j[~st], len(c.types), b.shape[1])
            want = {tuple(q): int((st & (lo == q[0]) & (hi == q[1])).sum()) for q in ci["pairs"]}
            put, left = Q.add(rng, p, i[~st], j[~st], c, val, dict(want))
            rows.append((Q.o2(p, bare, c), Q.o2(p, b, c), Q.o2(p, Q.table(*put, len(c.types), b.shape[1]), c)))
            nb, miss = nb + st.sum(), miss + left
        o = np.array(rows)
        bl = [X.M.block_mean(times, o[:, k], tp) for k in range(3)]
        r = X.M.ar1_sample(bl[1] - bl[2])
        base = bl[0].mean()
        print(f"{prefix}-{a}{suffix}: {nb / len(times):6.0f} far storage bonds, no place {miss / max(nb, 1):.1%} | growth: real "
              f"{bl[1].mean() / base - 1:+.2%}, random {bl[2].mean() / base - 1:+.2%} | real - random "
              f"{r['mean'] / base:+.2%} ± {r['se'] / base:.2%} (z {r['z']:.1f}) | per 100 bonds {r['mean'] / base / (nb / len(times)) * 100:+.3%}")


if __name__ == "__main__":
    main(int(sys.argv[1]), *sys.argv[2:])
