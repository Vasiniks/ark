"""exp-027: chemistries with a large stock and a storage bond that its own atoms catalyse (lab/experiments/exp-027-stock-and-feedback/README.md).
Runs: bigworld.py --exp 027a | 027b. This file only measures.

  PY=oracle/.venv/Scripts/python.exe   (PYTHONUTF8=1)
  $PY engine/tools/exp027.py selftest
  $PY engine/tools/exp027.py stage-a [--jobs 4]      stock, gain, size, copies, relatives, patches; names the chemistries for stage b"""
import argparse
import concurrent.futures as cf
import json
import os
import sys

os.environ.setdefault("NUMBA_NUM_THREADS", "2")
import numpy as np

import bigworld as B
import exp019 as X
import exp021 as P
import exp026 as F
import similar as S

OUT = P.REPO / "lab/experiments/exp-027-stock-and-feedback"
REACH, SHORT, R_PATCH = (1.5, 3.0), 0.10, X.R_NEIGH                             # exp-019's reaches; "short" control; 2 σ


# ------------------------------------------------------------------------------------------------ the same bonds at random
def bond_counts(ty, b, K):
    i, j = X.edges(b)
    lo, hi = np.minimum(ty[i], ty[j]), np.maximum(ty[i], ty[j])
    return np.bincount(lo * K + hi, minlength=K * K)


def table(i, j, n):
    """Bond table (n, 4) from bond lists; fails if an atom has more than four."""
    a, c = np.concatenate([i, j]), np.concatenate([j, i])
    o = np.argsort(a, kind="stable")
    a, c = a[o], c[o]
    slot = np.arange(len(a)) - np.searchsorted(a, a)
    out = np.full((n, 4), -1, np.int64)
    assert slot.max(initial=0) < 4
    out[a, slot] = c
    return out


def control(pos, b, ty, val, L, want, rng):
    """This world with `want` bonds of every type pair (flat K x K, low type first): surplus removed at random, missing ones added at random
    between free atoms closer than 1.5 σ, then 3 σ. Returns the bond table and the share of added bonds that found no place."""
    K, n = len(val), len(ty)
    i, j = X.edges(b)
    kind = np.minimum(ty[i], ty[j]) * K + np.maximum(ty[i], ty[j])
    left = want - np.bincount(kind, minlength=K * K)
    r = rng.random(len(i))
    o = np.lexsort((r, kind))
    rank = np.empty(len(i), np.int64)
    rank[o] = np.arange(len(i)) - np.searchsorted(kind[o], kind[o])
    keep = rank >= np.maximum(-left, 0)[kind]
    i, j = i[keep], j[keep]
    left = np.maximum(left, 0)
    ask = int(left.sum())
    free = val[ty] - np.bincount(i, minlength=n) - np.bincount(j, minlength=n)
    have = set((np.minimum(i, j) * n + np.maximum(i, j)).tolist())
    new = []
    for reach in REACH:
        if not left.any():
            break
        p, q = X.close_pairs(pos, L, reach)
        p, q = np.minimum(p, q), np.maximum(p, q)
        k = np.minimum(ty[p], ty[q]) * K + np.maximum(ty[p], ty[q])
        m = (p != q) & (free[p] > 0) & (free[q] > 0) & (left[k] > 0)
        p, q, k = p[m], q[m], k[m]
        for x in rng.permutation(len(p)).tolist():
            u, v, w = p[x], q[x], k[x]
            if left[w] > 0 and free[u] > 0 and free[v] > 0 and int(u * n + v) not in have:
                have.add(int(u * n + v))
                new.append((u, v))
                left[w] -= 1
                free[u] -= 1
                free[v] -= 1
    if new:
        new = np.array(new)
        i, j = np.concatenate([i, new[:, 0]]), np.concatenate([j, new[:, 1]])
    return table(i, j, n), left.sum() / max(ask, 1)


# ------------------------------------------------------------------------------------------------------------- one snapshot
def vent_far(w, c):
    k = 2 * w.tiles
    v = (c * k / w.L) % 1.0 - 0.5
    return np.hypot(v[:, 0], v[:, 1]) * w.L / k >= B.R_FAR


def stored(w, pos, b, ty, pair):
    """Bonds of the pair: their atoms, midpoints, and which are far."""
    i, j = X.edges(b)
    m = (np.minimum(ty[i], ty[j]) == min(pair)) & (np.maximum(ty[i], ty[j]) == max(pair))
    i, j = i[m], j[m]
    half = pos[j] - pos[i]
    mid = (pos[i] + 0.5 * (half - w.L * np.round(half / w.L))) % w.L
    return i, j, mid, vent_far(w, mid)


def patches(w, pos, b, ty, pair, mol):
    """Neighbouring far stored bonds of different molecules, and the number expected if as many bonds sat on random far atoms of the scarcer type
    (the exact mean of exp-019's random draws)."""
    i, _, mid, far = stored(w, pos, b, ty, pair)
    mid, m = mid[far], mol[i[far]]
    p, q = X.close_pairs(mid, w.L, R_PATCH)
    n = np.bincount(ty, minlength=max(pair) + 1)
    at = np.flatnonzero(ty == min(pair, key=lambda t: (n[t], t)))
    at = at[vent_far(w, pos[at])]
    r, s = X.close_pairs(pos[at], w.L, R_PATCH)
    k, N = len(mid), len(at)
    return np.count_nonzero(m[p] != m[q]), np.count_nonzero(mol[at[r]] != mol[at[s]]) * k * (k - 1) / max(N * (N - 1), 1)


def look(w, pos, b, ty, pair, rng):
    """Sums of one snapshot; copies and relatives as (pairs that match, all pairs)."""
    size, nb, h, cen, mol = B.molecules(pos, b, ty, w.L)
    use = np.flatnonzero(size >= B.LEAST)
    cnt, n = np.unique(h[use], return_counts=True)[1], len(use)
    s, f = S.fragments(ty, b, mol, use)
    T = S.tally(s, f, np.zeros(n, int), rng)
    o, e = patches(w, pos, b, ty, pair, mol)
    all_pairs = n * (n - 1) / 2
    return {"size_num": float((nb * size).sum()), "size_den": float(nb.sum()), "large": n, "largest": int(size.max()),
            "copies": float((cnt * (cnt - 1)).sum() / 2), "relatives": float(T[0].sum() / max(T[1].sum(), 1) * all_pairs), "pairs": all_pairs,
            "patch_seen": o, "patch_chance": e, "stock": 1e4 * float(stored(w, pos, b, ty, pair)[3].sum()) / float(vent_far(w, pos).sum())}


# ------------------------------------------------------------------------------------------------------------- one chemistry
LEN_A, LATE_A, BLOCK, SNAP_A = 2000, 1000, 100, 25
RATIOS = {"size": ("size_num", "size_den"), "copies": ("copies", "pairs"), "relatives": ("relatives", "pairs"), "patches": ("patch_seen", "patch_chance")}
MARKS = {"size": (0.0, None, 1.15), "copies": (0.005, 2.0, 2.0), "relatives": (0.02, 1.5, 1.5), "patches": (1.5, None, 1.5)}  # least lit, x dark, x control
FEW_PAIRS, ENOUGH, LEAST_LARGE, Z_PASS = 3, 10, 30, 5.0


def blocks(rows, name):
    a, c = RATIOS[name]
    x = np.array([[r[a], r[c]] for r in rows]).reshape(10, -1, 2).sum(1)
    return x[:, 0] / np.maximum(x[:, 1], 1e-9)


def verdict(name, lit, dark, ctrl, short):
    """Pass or not, by the README's table. The z of size and patches is taken against the control only where the table asks for it."""
    least, xd, xc = MARKS[name]
    val = {k: blocks(v, name) for k, v in (("lit", lit), ("dark", dark), ("control", ctrl))}
    m = {k: float(v.mean()) for k, v in val.items()}
    out = {**m, "judged": not (name in ("copies", "relatives") and np.mean([r["large"] for r in lit]) < LEAST_LARGE)}
    ok = out["judged"] and not short and m["lit"] >= least
    for ref, x, rows in (("dark", xd, dark), ("control", xc, ctrl)):
        se = np.sqrt(val["lit"].var(ddof=1) / 10 + val[ref].var(ddof=1) / 10)
        z = float((m["lit"] - m[ref]) / se) if se else 0.0
        out[f"z_{ref}"] = z
        if x is None:
            ok = ok and z >= Z_PASS
            continue
        few = name in ("copies", "relatives") and np.mean([r[name] for r in rows]) < FEW_PAIRS
        ok = ok and z >= Z_PASS and (np.mean([r[name] for r in lit]) >= ENOUGH if few else m["lit"] >= x * m[ref])
    return {**out, "pass": bool(ok)}


def read(w, t):
    d, step = w.piece((t - 1) // B.EXPS[w.exp]["piece"]), B.START + t * 1000
    pos = np.fromfile(d / f"snapshots/pos_{step}.f32", "<f4").astype(float).reshape(-1, 2)
    return pos, np.fromfile(d / f"snapshots/bonds_{step}.i32", "<i4").reshape(-1, 4).astype(np.int64), np.fromfile(d / "final_state/types.i32", "<i4")


def half_time(t, s, final):
    """First time at which the stock (mean of three snapshots) reaches half of its final value."""
    x = np.convolve(s, np.ones(3) / 3, "valid")
    k = np.flatnonzero(x >= final / 2)
    return float(t[1:-1][k[0]]) if len(k) else float("nan")


def chemistry_a(c):
    W, pair = {a: B.World("027a", c, a, 41) for a in ("lit", "dark", "nohelp")}, B.SELF_PAIR[c]
    val = np.array(json.loads((W["lit"].start / "meta.json").read_text())["valence"])
    T = np.arange(SNAP_A, LEN_A + 1, SNAP_A)
    rows, counts = {a: [] for a in W}, {a: [] for a in W}
    for a, w in W.items():
        for t in T:
            pos, b, ty = read(w, t)
            rows[a].append(look(w, pos, b, ty, pair, np.random.default_rng([c, t])))
            counts[a].append(bond_counts(ty, b, len(val)))
    late = T > LEN_A - LATE_A
    want, ctrl, short = np.rint(np.mean(np.array(counts["lit"])[late], 0)).astype(np.int64), [], []
    for t in T[late]:
        pos, b, ty = read(W["dark"], t)
        # lit's change is added to this very snapshot, so the dark world's own scatter stays
        now = bond_counts(ty, b, len(val)) + want - np.rint(np.mean(np.array(counts["dark"])[late], 0)).astype(np.int64)
        b2, sh = control(pos, b, ty, val, W["dark"].L, np.maximum(now, 0), np.random.default_rng([c, t, 27]))
        ctrl.append(look(W["dark"], pos, b2, ty, pair, np.random.default_rng([c, t])))
        short.append(sh)
    L = {a: [r for r, k in zip(v, late) if k] for a, v in rows.items()}
    short = float(np.mean(short))
    st = {a: np.array([r["stock"] for r in v]) for a, v in rows.items()}
    out = {"pair": pair, "control_short": short, "tests": {n: verdict(n, L["lit"], L["dark"], ctrl, short > SHORT) for n in MARKS}, "stock": {}}
    for a in ("lit", "nohelp"):
        s = st[a] - st["dark"]
        final = float(s[late].mean())
        out["stock"][a] = {"S": final, "last500_over_late": float(s[-20:].mean() / final) if final else 0.0, "half_time": half_time(T, s, final),
                           "course": [round(float(x), 1) for x in s.reshape(-1, 4).mean(1)]}
    e = [r for r, t in zip(rows["lit"], T) if t <= 500]
    out["patches_first_500"] = float(sum(r["patch_seen"] for r in e) / max(sum(r["patch_chance"] for r in e), 1e-9))
    out["world"] = {a: {k: float(np.mean([r[k] for r in v])) for k in ("large", "largest", "stock")} for a, v in {**L, "control": ctrl}.items()}
    return c, out


# -------------------------------------------------------------------------------------------------------------- self-test
def cmd_selftest():
    """The control on common 700 τ states, and the measures against older code and against planted cases."""
    for exp, c, seed in (("024", 1007, 21), ("025", 1095, 31)):
        w, rng = B.World(exp, c, "lit", seed), np.random.default_rng(c)
        pos, b, ty = F.state(w, None)
        val = np.array(json.loads((w.start / "meta.json").read_text())["valence"])
        now = bond_counts(ty, b, len(val))
        same, sh = control(pos, b, ty, val, w.L, now, rng)
        assert np.array_equal(np.sort(same, 1), np.sort(b, 1)) and sh == 0, "nothing to change must change nothing"
        want = now.copy()
        want[np.argmax(now)] = int(0.7 * now.max())
        less, _ = control(pos, b, ty, val, w.L, want, rng)
        back, sh = control(pos, less, ty, val, w.L, now, rng)
        assert np.array_equal(bond_counts(ty, less, len(val)), want) and (sh > 0 or np.array_equal(bond_counts(ty, back, len(val)), now))
        i, k = np.nonzero(back >= 0)
        assert (back[back[i, k]] == i[:, None]).any(1).all() and ((back >= 0).sum(1) <= val[ty]).all(), "bond table"
        size = [(lambda q: float((q[0] * q[1]).sum() / q[1].sum()))(B.molecules(pos, x, ty, w.L)[:2]) for x in (b, less, back)]
        print(f"exp-{exp} {c}: size at start {size[0]:.1f}, 30% of the commonest bond taken out {size[1]:.1f}, put back at random {size[2]:.1f} (no place for {sh:.1%})")
    # patches: against exp-019's C, on a chemistry with a stock (last snapshot of exp-023b's first engine world)
    d = P.RUNS / "exp-023b/engine-s201"
    m = json.loads((d / "final_state/meta.json").read_text())
    st = max(int(f.stem[4:]) for f in (d / "snapshots").glob("pos_*.f32"))
    pos, b = np.fromfile(d / f"snapshots/pos_{st}.f32", "<f4").astype(float).reshape(-1, 2), np.fromfile(d / f"snapshots/bonds_{st}.i32", "<i4").reshape(-1, 4).astype(np.int64)
    ty, w = np.fromfile(d / "final_state/types.i32", "<i4"), B.World("027a", 1095, "lit", 201)
    assert m["l"] == w.L
    mol = B.molecules(pos, b, ty, w.L)[4]
    o, e = patches(w, pos, b, ty, (6, 6), mol)
    old = X.patch_ratio([(pos, b)], ty, w.L, [[v["x"], v["y"]] for v in m["vents_cfg"]], (6, 6), 6, n_null=400, n_boot=10)
    print(f"patches {o / e:.3f}, exp-019's code {old['C']:.3f} ({o} against {old['neighbour_pairs_observed'][1]:.0f} neighbours)")
    assert o == old["neighbour_pairs_observed"][1] and abs(e / old["neighbour_pairs_random"][1] - 1) < 0.02
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("selftest", "stage-a", "stage-b"))
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    sys.exit(0 if {"selftest": cmd_selftest}[a.cmd]() else 1)
