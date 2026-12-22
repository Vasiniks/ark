"""Is a molecule-size change more than bookkeeping? The swap null (exp-018 A3, exp-019 A2).

Take every late F0 snapshot. In the far zone, give it F9's mean number of bonds of every type pair: remove bonds at
random, and add bonds between random close pairs with free valence. Nothing moves. Then measure molecule size (O2) as
the tools do, with and without the storage-pair bonds. If F9 equals this null, the lock only changed how many bonds of
each type there are; it did not arrange them.

usage: swap_null.py CHEM RUN_PREFIX [SEED_SUFFIX]      e.g. 1007 exp-018-c1007-d02 s2
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / "engine" / "tools"))
import exp019 as X  # noqa: E402

REACH = (1.5, 3.0)          # new bonds join atoms closer than 1.5 σ; those that find no place, closer than 3 σ
DELTA, Z_MIN = X.ORG_DELTA, X.ORG_Z


def far_bonds(pos, i, j, ctx):
    return X.Z.is_far(X.Z.vent_d(X.Z.midpoints(pos, i, j, ctx.L), ctx.L, ctx.vc))


def counts(pos, b, ctx, K):
    """Far bonds per far atom for every type pair (midpoint rule, as the stock)."""
    i, j = X.edges(b)
    m = far_bonds(pos, i, j, ctx)
    ti, tj = ctx.types[i[m]], ctx.types[j[m]]
    M = np.zeros((K, K))
    np.add.at(M, (np.minimum(ti, tj), np.maximum(ti, tj)), 1)
    return M / X.Z.is_far(X.Z.vent_d(pos, ctx.L, ctx.vc)).sum()


def o2(pos, b, ctx):
    return X.C12.o2_snapshot(pos, b, ctx.L, ctx.vc)["far"]["bond_weighted"]


def table(i, j, N, width):
    out, n = np.full((N, width), -1, np.int64), np.zeros(N, int)
    for a, c in zip(i, j):
        out[a, n[a]], out[c, n[c]] = c, a        # raises if an atom had more bonds than the table is wide
        n[a] += 1
        n[c] += 1
    return out


def add(rng, pos, i, j, ctx, val, want):
    """Bonds i, j plus want[(p, q)] random far bonds of each type pair. Returns the bonds and how many found no place."""
    ty = ctx.types
    free = val[ty] - np.bincount(i, minlength=len(ty)) - np.bincount(j, minlength=len(ty))
    have, new = set(zip(i.tolist(), j.tolist())), []
    for r in REACH:
        if sum(want.values()) == 0:
            break
        a, c = X.close_pairs(pos, ctx.L, r)
        a, c = np.minimum(a, c), np.maximum(a, c)
        m = (a < c) & (free[a] > 0) & (free[c] > 0)
        a, c = a[m], c[m]
        m = far_bonds(pos, a, c, ctx)
        a, c = a[m], c[m]
        o = rng.permutation(len(a))
        for x, y in zip(a[o].tolist(), c[o].tolist()):
            k = (min(ty[x], ty[y]), max(ty[x], ty[y]))
            if want.get(k, 0) > 0 and free[x] > 0 and free[y] > 0 and (x, y) not in have:
                have.add((x, y))
                new.append((x, y))
                want[k] -= 1
                free[x] -= 1
                free[y] -= 1
    if new:
        n = np.array(new)
        i, j = np.concatenate([i, n[:, 0]]), np.concatenate([j, n[:, 1]])
    return (i, j), sum(want.values())


def swap(rng, pos, b, ctx, val, ratio):
    ty = ctx.types
    i, j = X.edges(b)
    lo, hi = np.minimum(ty[i], ty[j]), np.maximum(ty[i], ty[j])
    far = far_bonds(pos, i, j, ctx)
    want = {(p, q): int(round(((lo == p) & (hi == q) & far).sum() * (ratio[p, q] - 1)))
            for p, q in zip(*np.nonzero(np.triu(ratio > 1)))}
    ask = sum(want.values())
    keep = ~far | (rng.random(len(i)) < np.minimum(ratio[lo, hi], 1))
    i, j = i[keep], j[keep]
    (i, j), short = add(rng, pos, i, j, ctx, val, want)
    return table(i, j, len(ty), b.shape[1]), short, ask


def main(chem, prefix, suffix=""):
    ci, tp = X.W.ci_full(chem), X.TP_MAIN
    K, val = len(ci["Estar"]), np.asarray(ci["valence"])
    times = np.array([t for t in tp.coarse_times() if t > tp.late[0]])
    ctx = {a: X.Z.RunCtx(X.RUNS / f"{prefix}-{a}{suffix}") for a in X.ARMS}
    fr = {a: [ctx[a].load(X.START_STEP + X.E.tstep(t)) for t in times] for a in X.ARMS}
    M = {a: np.mean([counts(p, b, ctx[a], K) for p, b in fr[a]], 0) for a in X.ARMS}
    ratio = np.where(M["F0"] > 0, M["F9"] / np.maximum(M["F0"], 1e-12), 1.0)
    rng = np.random.default_rng(chem)

    def both(p, b, c):
        return o2(p, b, c), o2(p, X.without_pairs(b, c.types, ci["pairs"]), c)

    p, b = fr["F0"][0]                                   # check: with nothing to swap, the null is F0 itself
    same = swap(rng, p, b, ctx["F0"], val, np.ones((K, K)))[0]
    assert np.allclose(both(p, same, ctx["F0"]), both(p, b, ctx["F0"]))

    s = {a: np.array([both(p, b, ctx[a]) for p, b in fr[a]]) for a in X.ARMS}
    null, short, ask = [], 0, 0
    for p, b in fr["F0"]:
        n, sh, ak = swap(rng, p, b, ctx["F0"], val, ratio)
        null.append(both(p, n, ctx["F0"]))
        short, ask = short + sh, ask + ak
    s["null"] = np.array(null)
    print(f"{prefix}{suffix}: bonds that found no place {short}/{ask}")
    passed, out = [], {}
    for k, name in enumerate(("with", "without")):
        bl = {a: X.M.block_mean(times, v[:, k], tp) for a, v in s.items()}
        base = bl["F0"].mean()
        r, w = X.M.ar1_sample(bl["F9"] - bl["null"]), X.M.ar1_sample(bl["F9"] - bl["F0"])
        out[name] = {"F9": w["mean"] / base, "null": bl["null"].mean() / base - 1, "left": r["mean"] / base,
                     "se": r["se"] / base, "z": r["z"], "n_eff": r["n_eff"]}
        passed.append(int(np.sign(r["mean"])) if abs(r["mean"]) >= DELTA * abs(base) and abs(r["z"]) >= Z_MIN else 0)
        print(f"  O2 {name:8s} F9 {w['mean'] / base:+7.1%} (z {w['z']:.1f})   null {bl['null'].mean() / base - 1:+7.1%}   "
              f"left over {r['mean'] / base:+6.1%} ± {r['se'] / base:.1%} (z {r['z']:.1f})")
    out["beyond_null"] = bool(passed[0] and passed[0] == passed[1])
    print("  beyond the null:", "yes" if out["beyond_null"] else "no")
    return out


if __name__ == "__main__":
    main(int(sys.argv[1]), *sys.argv[2:])
