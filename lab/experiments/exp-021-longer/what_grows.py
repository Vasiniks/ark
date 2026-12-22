"""Exploratory: what are the large molecules made of, and do they last? (exp-021)

Per world and per 1000 τ: mean size over all molecules, atoms in molecules of >= 20 / >= 40, type make-up of those atoms against
the world's, bonds per atom in them (1 - 1/n = tree), share of bonds that are storage bonds, and how much of a large molecule is
still together 100 and 1000 τ later (share of its atom pairs that are in one molecule again).
  $PY lab/experiments/exp-021-longer/what_grows.py [chem ...]
"""
import sys
import pathlib

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "engine/tools"))
import exp021 as E  # noqa: E402
import swap_null as Q  # noqa: E402


def labels(b):
    comp = np.arange(len(b))
    i, k = np.nonzero(b >= 0)
    j = b[i, k]
    while True:
        new = comp.copy()
        np.minimum.at(new, i, comp[j])
        new = new[new]
        if np.array_equal(new, comp):
            return comp
        comp = new


def together(c0, c1, big):
    """Share of atom pairs inside large molecules at time 0 that are in one molecule at time 1."""
    a = np.nonzero(big[c0])[0]
    n0 = np.unique(c0[a], return_counts=True)[1]
    n01 = np.unique(np.stack([c0[a], c1[a]]), axis=1, return_counts=True)[1]
    return (n01 * (n01 - 1)).sum() / (n0 * (n0 - 1)).sum()


def world(c, s, arm):
    ci = Q.X.W.ci_full(c)
    pairs = {tuple(p) for p in ci["pairs"]}
    print(f"\n{c} {arm} seed {s}   storage pairs {sorted(pairs)}")
    print("   end τ   mean  in>=20  in>=40  bonds/atom  storage   kept100  kept1000   type share in >=20 / in world")
    for seg in E.SEGMENTS:
        if not E.done(c, s, arm, seg):
            break
        ctx = Q.X.Z.RunCtx(E.RUNS / E.rid(c, s, arm, seg))
        ty, nt = ctx.types, ctx.types.max() + 1
        first = E.START + (seg - 1) * E.SEG_STEPS
        for k in range(10):
            rows, mix = [], np.zeros(nt)
            for st in range(first + k * 1_000_000 + 100_000, first + (k + 1) * 1_000_000 + 1, 100_000):
                b = ctx.load(st)[1]
                comp = labels(b)
                n = np.bincount(comp, minlength=len(ty))
                big = n >= 20
                inb = big[comp]
                i, j = Q.X.edges(b)
                e = inb[i]
                st_pair = np.array([(min(x, y), max(x, y)) in pairs for x, y in zip(ty[i[e]], ty[j[e]])])
                kept = [together(comp, labels(ctx.load(st + d)[1]), big) if st + d <= first + E.SEG_STEPS and inb.any()
                        else np.nan for d in (100_000, 1_000_000)]
                rows.append((len(ty) / (n > 0).sum(), inb.mean(), (n >= 40)[comp].mean(), e.sum() / max(inb.sum(), 1),
                             st_pair.mean() if len(st_pair) else np.nan, *kept))
                mix += np.bincount(ty[inb], minlength=nt)
            r = [np.nan if np.isnan(x).all() else np.nanmean(x) for x in np.array(rows).T]
            print(f"  {3000 + (seg - 1) * 10_000 + (k + 1) * 1000:6d} {r[0]:6.3f} {r[1]:7.3f} {r[2]:7.3f} {r[3]:9.3f} {r[4]:10.3f} {r[5]:9.3f}"
                  f" {r[6]:9.3f}   " + " ".join(f"{x:.2f}/{y:.2f}" for x, y in zip(mix / mix.sum(), np.bincount(ty) / len(ty))), flush=True)


for c in [int(x) for x in sys.argv[1:]] or (1095, 1007):
    for s in (1, 2):
        for arm in E.ARMS:
            world(c, s, arm)
