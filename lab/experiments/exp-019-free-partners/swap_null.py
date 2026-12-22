"""Is a molecule-size change more than bookkeeping? The swap null (exp-018 A3, exp-019 A2).

Start from each late F0 snapshot. Give it F9's mean number of bonds of every type pair (far zone), by removing bonds
at random and by adding bonds between random close pairs with free valence. Nothing else is moved. Then measure
molecule size (O2) as in the tools, with and without the storage-pair bonds. If F9 looks like this null, the lock only
changed how many bonds of each type there are; it did not arrange them.

usage: swap_null.py CHEM RUN_PREFIX [SEED_SUFFIX]      e.g. 1007 exp-018-c1007-d02 s2
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / "engine" / "tools"))
import exp019 as X  # noqa: E402

REACH, DRAWS = 1.5, 4        # new bonds join atoms closer than 1.5 σ; random draws per snapshot


def counts(pos, b, ty, ctx, K):
    far = X.Z.is_far(X.Z.vent_d(pos, ctx.L, ctx.vc))
    i, j = X.edges(b)
    M = np.zeros((K, K))
    for p, q in ((i, j), (j, i)):
        m = far[p]
        np.add.at(M, (np.minimum(ty[p[m]], ty[q[m]]), np.maximum(ty[p[m]], ty[q[m]])), 0.5)
    return M / far.sum()


def o2(pos, b, ctx):
    return X.C12.o2_snapshot(pos, b, ctx.L, ctx.vc)["far"]["bond_weighted"]


def table(i, j, N, width):
    out, n = np.full((N, width), -1, np.int64), np.zeros(N, int)
    for a, c in zip(i, j):
        out[a, n[a]], out[c, n[c]] = c, a
        n[a] += 1
        n[c] += 1
    return out


def swap(rng, pos, b, ty, val, ratio, L):
    i, j = X.edges(b)
    lo, hi = np.minimum(ty[i], ty[j]), np.maximum(ty[i], ty[j])
    keep = rng.random(len(i)) < np.minimum(ratio[lo, hi], 1)
    want = {}
    for p, q in zip(*np.nonzero(np.triu(ratio > 1))):
        n = int(((lo == p) & (hi == q)).sum())
        want[(p, q)] = int(round(n * (ratio[p, q] - 1)))
    i, j = i[keep], j[keep]
    free = val[ty] - np.bincount(i, minlength=len(ty)) - np.bincount(j, minlength=len(ty))
    have = set(zip(np.minimum(i, j).tolist(), np.maximum(i, j).tolist()))
    a, c = X.close_pairs(pos, L, REACH)
    m = a < c
    a, c = a[m], c[m]
    o = rng.permutation(len(a))
    new, short = [], 0
    ask = sum(want.values())
    for x, y in zip(a[o].tolist(), c[o].tolist()):
        k = (min(ty[x], ty[y]), max(ty[x], ty[y]))
        if want.get(k, 0) > 0 and free[x] > 0 and free[y] > 0 and (x, y) not in have:
            new.append((x, y))
            want[k] -= 1
            free[x] -= 1
            free[y] -= 1
    short = sum(want.values())
    if new:
        n = np.array(new)
        i, j = np.concatenate([i, n[:, 0]]), np.concatenate([j, n[:, 1]])
    return table(i, j, len(ty), b.shape[1]), short, ask


def main(chem, prefix, suffix=""):
    ci = X.W.ci_full(chem)
    K, val = len(ci["Estar"]), np.asarray(ci["valence"])
    times = [t for t in X.TP_MAIN.coarse_times() if t > X.TP_MAIN.late[0]]
    ctx = {a: X.Z.RunCtx(X.RUNS / f"{prefix}-{a}{suffix}") for a in X.ARMS}
    fr = {a: [ctx[a].load(X.START_STEP + X.E.tstep(t)) for t in times] for a in X.ARMS}
    M = {a: np.mean([counts(p, b, ctx[a].types, ctx[a], K) for p, b in fr[a]], 0) for a in X.ARMS}
    ratio = np.where(M["F0"] > 0, M["F9"] / np.maximum(M["F0"], 1e-12), 1.0)
    rng, c0 = np.random.default_rng(chem), ctx["F0"]
    ex = lambda b, ty: X.without_pairs(b, ty, ci["pairs"])  # noqa: E731
    res = {a: np.array([[o2(p, b, ctx[a]), o2(p, ex(b, ctx[a].types), ctx[a])] for p, b in fr[a]]) for a in X.ARMS}
    null, short, ask = [], 0, 0
    for p, b in fr["F0"][::5]:
        for _ in range(DRAWS):
            s, sh, ak = swap(rng, p, b, c0.types, val, ratio, c0.L)
            null.append([o2(p, s, c0), o2(p, ex(s, c0.types), c0)])
            short, ask = short + sh, ask + ak
    null = np.array(null)
    f0s = res["F0"][::5].mean(0)
    print(f"{prefix}{suffix}: bonds that found no place: {short}/{ask}")
    for k, name in enumerate(("with", "without")):
        f9, f0 = res["F9"][:, k], res["F0"][:, k]
        blocks = [x.reshape(15, -1).mean(1) for x in (f9[: len(f9) // 15 * 15], f0[: len(f0) // 15 * 15])]
        se = float(np.sqrt(sum(x.var(ddof=1) / 15 for x in blocks)))
        print(f"  O2 {name:8s} F0 {f0.mean():7.3f}  F9 {f9.mean():7.3f}  change {f9.mean() / f0.mean() - 1:+7.1%} "
              f"(± {se / f0.mean():.1%}, blocks taken as independent)  swap null {null[:, k].mean() / f0s[k] - 1:+7.1%}")


if __name__ == "__main__":
    main(int(sys.argv[1]), *sys.argv[2:])
