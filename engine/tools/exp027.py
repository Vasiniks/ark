"""exp-027: chemistries with a large stock and a storage bond that its own atoms catalyse (lab/experiments/exp-027-stock-and-feedback/README.md).
Runs: bigworld.py --exp 027a | 027b. This file only measures.

  PY=oracle/.venv/Scripts/python.exe   (PYTHONUTF8=1)
  $PY engine/tools/exp027.py selftest
  $PY engine/tools/exp027.py stage-a [--jobs 4]              stock, gain, size, copies, relatives, patches; names the chemistries for stage b
  $PY engine/tools/exp027.py stage-b --chems C,C,... [--jobs 3]   the same in the larger worlds, with neighbours, patterns and spots; names the row"""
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


# ------------------------------------------------------------------------------------------------------- stage a, all together
USED, BIG, B_MAX = 100, 300, 4


def gain(ch):
    """Question 1: stock with self-help over stock without, median over chemistries, 95% bootstrap interval."""
    use = {c: r["stock"] for c, r in ch.items() if max(r["stock"]["lit"]["S"], r["stock"]["nohelp"]["S"]) >= USED}
    out = {"used": len(use), "outcome": "unclear"}
    if len(use) < 5:
        return out
    q = np.array([max(s["lit"]["S"], 1.0) / max(s["nohelp"]["S"], 1.0) for s in use.values()])
    rng = np.random.default_rng(27)
    lo, hi = np.quantile(np.median(q[rng.integers(len(q), size=(10_000, len(q)))], 1), (0.025, 0.975))
    ht = np.array([[s["lit"]["half_time"], s["nohelp"]["half_time"]] for s in use.values()])
    rising = [c for c, s in use.items() if max(s["lit"]["last500_over_late"], s["nohelp"]["last500_over_late"]) > 1.10]
    return {**out, "median": float(np.median(q)), "ci95": [float(lo), float(hi)], "each": dict(zip(use, q.tolist())), "half_time_lit": float(np.nanmedian(ht[:, 0])),
            "half_time_nohelp": float(np.nanmedian(ht[:, 1])), "faster_with_help": float(np.mean(ht[:, 0] < ht[:, 1])), "still_rising": rising,
            "unsettled": len(rising) > len(use) / 4, "outcome": "no gain" if hi < 1.1 else "gain" if lo > 1.1 else "unclear"}


IN_CAP = 24                                                                     # chemistries complete, in seed order, when the ten GPU hours were used up


def cmd_stage_a(jobs):
    chems = [c for c in B.SCREEN if all(B.ok(B.World("027a", c, a, 41).piece(0)) for a in ("lit", "dark", "nohelp"))]
    res = {"created": P.now(), "git": P.git(), "missing": [c for c in B.SCREEN if c not in chems], "chemistries": {}}
    with cf.ProcessPoolExecutor(jobs) as ex:
        for c, r in ex.map(chemistry_a, chems):
            res["chemistries"][str(c)] = r
            t, s = r["tests"], r["stock"]
            print(f"{c}  stock {s['lit']['S']:6.0f} without help {s['nohelp']['S']:6.0f}  half after {s['lit']['half_time']:5.0f} / {s['nohelp']['half_time']:5.0f} τ  large {r['world']['lit']['large']:5.0f} / {r['world']['dark']['large']:5.0f}"
                  + "".join(f"  {n} {v['lit']:.3g} / {v['dark']:.3g} / {v['control']:.3g}{' PASS' if v['pass'] else '' if v['judged'] else ' (not judged)'}" for n, v in t.items())
                  + ("  CONTROL SHORT" if r["control_short"] > SHORT else ""), flush=True)
    ch = res["chemistries"]
    res["gain"], res["gain_in_cap"] = gain(ch), gain({str(c): ch[str(c)] for c in chems[:IN_CAP]})
    passed = sorted((c for c in ch if any(v["pass"] for v in ch[c]["tests"].values())), key=lambda c: -sum(v["pass"] for v in ch[c]["tests"].values()))
    rest = sorted((c for c in ch if c not in passed), key=lambda c: -ch[c]["stock"]["lit"]["S"])
    res["passed"] = {c: [n for n, v in ch[c]["tests"].items() if v["pass"]] for c in passed}
    res["large_stock"] = [c for c in ch if ch[c]["stock"]["lit"]["S"] >= BIG]
    res["not_judged"] = [c for c in ch if not ch[c]["tests"]["copies"]["judged"]]
    res["for_stage_b"] = (passed + rest)[:B_MAX]
    for g in ("gain", "gain_in_cap"):
        print(g, {k: v for k, v in res[g].items() if k != "each"})
    print("passed", res["passed"], " stock >= 300:", len(res["large_stock"]), " not judged for copies:", len(res["not_judged"]), " stage b:", res["for_stage_b"])
    (OUT / "result-a.json").write_text(json.dumps(res, indent=1, default=float))
    return True


# ------------------------------------------------------------------------------------------------- stage b, 25 regions for the errors
TIMES_B, SPOTS_B = range(1600, 3001, 100), (1000, 1500, 2000, 2500, 3000)
MARKS_B = {**MARKS, "neighbours": (1.25, 1.25, 1.25)}


def look_b(w, pos, b, ty, pair, rng):
    """One snapshot of a larger world: for every measure (numerator, denominator) with nothing left out, then without each region."""
    size, nb, h, cen, mol = B.molecules(pos, b, ty, w.L)
    out, R = {}, S.REG
    less = lambda x, reg: x.sum() - np.concatenate([[0.0], np.bincount(reg, x, R)])
    reg = S.regions(cen, w.L)
    out["size"] = np.stack([less((nb * size).astype(float), reg), less(nb.astype(float), reg)], 1)
    use = np.flatnonzero(size >= B.LEAST)
    ru, kinds = reg[use], np.unique(h[use], return_inverse=True)[1].ravel()

    def same(k):
        n = np.bincount(k)
        return (n * (n - 1.0)).sum() / 2, len(k) * (len(k) - 1.0) / 2
    out["copies"] = np.array([same(kinds)] + [same(kinds[ru != r]) for r in range(R)])
    s, f = S.fragments(ty, b, mol, use)
    T = S.tally(s, f, ru, rng)
    out["relatives"] = np.array([(S.chance(T, r) * p, p) for r, p in zip([None, *range(R)], out["copies"][:, 1])])
    # patches: seen and expected neighbours, each counted in the region of its first member
    i, _, mid, far = stored(w, pos, b, ty, pair)
    mid, m = mid[far], mol[i[far]]
    p, q = X.close_pairs(mid, w.L, R_PATCH)
    n = np.bincount(ty, minlength=max(pair) + 1)
    at = np.flatnonzero(ty == min(pair, key=lambda t: (n[t], t)))
    at = at[vent_far(w, pos[at])]
    x, y = X.close_pairs(pos[at], w.L, R_PATCH)
    k, N = len(mid), len(at)
    d1, d2 = m[p] != m[q], mol[at[x]] != mol[at[y]]
    out["patches"] = np.stack([less(d1.astype(float), S.regions(mid[p], w.L)), less(d2 * (k * (k - 1) / max(N * (N - 1), 1)), S.regions(pos[at[x]], w.L))], 1)
    # neighbours: relatives closer than 20 σ among the large far molecules, and the number expected by chance
    farm = vent_far(w, cen[use])
    sf, ff = F.sub(s, f, farm)
    c = cen[use][farm]
    p, q = X.close_pairs(c, w.L, B.NEAR)
    rc, a = S.regions(c, w.L), S.pairs_alike(sf, ff, p, q, S.LIKE)
    TF = S.tally(sf, ff, rc, rng)
    al = less(np.ones(len(p)), rc[p]) * np.array([S.chance(TF, r) for r in [None, *range(R)]])
    out["neighbours"] = np.stack([less(a.astype(float), rc[p]), al], 1)
    return {**out, "large": len(use), "largest": int(size.max()), "stock": 1e4 * float(far.sum()) / float(vent_far(w, pos).sum())}


def verdict_b(name, lit, dark, ctrl, short):
    """As in stage a; z of the log ratio from leaving out each region in turn."""
    least, xd, xc = MARKS_B[name]
    tot = {k: np.sum([r[name] for r in v], 0) for k, v in (("lit", lit), ("dark", dark), ("control", ctrl))}
    val = {k: v[:, 0] / np.maximum(v[:, 1], 1e-9) for k, v in tot.items()}
    large = float(np.mean([r["large"] for r in lit]))
    out = {**{k: float(v[0]) for k, v in val.items()}, "judged": not (name in ("copies", "relatives", "neighbours") and large < LEAST_LARGE)}
    ok = out["judged"] and not short and out["lit"] >= least
    for ref, x, rows in (("dark", xd, dark), ("control", xc, ctrl)):
        few = name != "size" and tot[ref][0, 0] / len(rows) < FEW_PAIRS
        floor = FEW_PAIRS * len(rows) / max(tot[ref][0, 1], 1e-9) if few else 1e-12   # with nothing to divide by: as if there were 3 pairs
        q = np.log(np.maximum(val["lit"], 1e-12) / np.maximum(val[ref], floor))
        se = float(np.sqrt((S.REG - 1) * q[1:].var()))
        z = float(q[0] / se) if se > 0 else 0.0
        out[f"z_{ref}"], out[f"x_{ref}"] = z, float(np.exp(q[0]))
        ok = ok and z >= Z_PASS and (tot["lit"][0, 0] / len(lit) >= ENOUGH if few else x is None or out["lit"] >= x * out[ref])
    return {**out, "pass": bool(ok)}


def chemistry_b(job):
    c, seed = job
    W, pair = {a: B.World("027b", c, a, seed) for a in B.ARMS}, B.SELF_PAIR[c]
    val = np.array(json.loads((W["lit"].start / "meta.json").read_text())["valence"])
    rows, counts, waves = {a: [] for a in W}, {a: [] for a in W}, {a: [] for a in W}
    for a, w in W.items():
        for t in TIMES_B:
            pos, b, ty = read(w, t)
            rows[a].append(look_b(w, pos, b, ty, pair, np.random.default_rng([c, seed, t])))
            counts[a].append(bond_counts(ty, b, len(val)))
            waves[a].append(B.snapshot(w.piece((t - 1) // 1000), B.START + t * 1000, w, ty, [tuple(pair)]))
    change, ctrl, short = np.rint(np.mean(counts["lit"], 0) - np.mean(counts["dark"], 0)).astype(np.int64), [], []
    for t in TIMES_B:
        pos, b, ty = read(W["dark"], t)
        b2, sh = control(pos, b, ty, val, W["dark"].L, np.maximum(bond_counts(ty, b, len(val)) + change, 0), np.random.default_rng([c, seed, t, 27]))
        ctrl.append(look_b(W["dark"], pos, b2, ty, pair, np.random.default_rng([c, seed, t])))
        short.append(sh)
    short, sp = float(np.mean(short)), {}
    for a, w in W.items():
        sp[a] = F.spots(w, SPOTS_B, seed)
    nw = B.n_waves(W["lit"].L, W["lit"].tiles)
    out = {"pair": pair, "control_short": short, "tests": {n: verdict_b(n, rows["lit"], rows["dark"], ctrl, short > SHORT) for n in MARKS_B},
           "patterns": {k: B.compare_waves(waves["lit"], waves["dark"], nw, k) for k in ("s_large", "s_stored")}, "spots": sp, "spot_pass": F.spot_pass(sp["lit"], sp["dark"]),
           "stock": float(np.mean([r["stock"] for r in rows["lit"]]) - np.mean([r["stock"] for r in rows["dark"]])),
           "world": {a: {k: float(np.mean([r[k] for r in v])) for k in ("large", "largest", "stock")} for a, v in {**rows, "control": ctrl}.items()}}
    return job, out


def passes_b(r):
    return {n for n, v in r["tests"].items() if v["pass"]} | {f"{k} {q['wavelengths']}" for k, v in r["patterns"].items() for q in v if q["pass"]}


def row_027(a, b):
    """The README's table for question 2. a: result-a.json, b: {chemistry: result}."""
    pa = {c: set(v) for c, v in a["passed"].items()}
    pb = {c: passes_b(r) for c, r in b.items()}
    twice = {c: sorted(pa.get(c, set()) & pb[c]) for c in pb if pa.get(c, set()) & pb[c]}
    if twice:
        return 2, twice
    if any(pa.values()) or any(pb.values()):
        return 3, {c: {"a": sorted(pa.get(c, ())), "b": sorted(pb.get(c, ()))} for c in {*pa, *pb} if pa.get(c) or pb.get(c)}
    return (4 if len(a["large_stock"]) >= 5 else 5), {}


def cmd_stage_b(jobs, chems, seed=51):
    a = json.loads((OUT / "result-a.json").read_text())
    res = {"created": P.now(), "git": P.git(), "chemistries": {}}
    with cf.ProcessPoolExecutor(min(jobs, 3)) as ex:
        for (c, _), r in ex.map(chemistry_b, [(c, seed) for c in chems]):
            res["chemistries"][str(c)] = r
            print(f"{c}  stock {r['stock']:.0f}  large {r['world']['lit']['large']:.0f} / {r['world']['dark']['large']:.0f}"
                  + "".join(f"\n     {n:10s} {v['lit']:.3g} dark {v['dark']:.3g} (z {v['z_dark']:.1f}) control {v['control']:.3g} (z {v['z_control']:.1f}){' PASS' if v['pass'] else '' if v['judged'] else ' (not judged)'}" for n, v in r["tests"].items())
                  + "\n     patterns   " + " | ".join(f"{k} {q['wavelengths']}: {q['lit']:.2f} x{q['ratio']:.2f}{' PASS' if q['pass'] else ''}" for k, v in r["patterns"].items() for q in v)
                  + f"\n     spots lit p {[round(q['p'], 3) for q in r['spots']['lit']]} dark {[round(q['p'], 3) for q in r['spots']['dark']]}{' PASS' if r['spot_pass'] else ''}", flush=True)
    res["row"], res["hits"] = row_027(a, res["chemistries"])
    print("row", res["row"], res["hits"])
    (OUT / "result-b.json").write_text(json.dumps(res, indent=1, default=float))
    return True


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
    ap.add_argument("--chems", help="stage b: the chemistries that were run")
    a = ap.parse_args()
    sys.exit(0 if {"selftest": cmd_selftest, "stage-a": lambda: cmd_stage_a(a.jobs), "stage-b": lambda: cmd_stage_b(a.jobs, [int(c) for c in a.chems.split(",")])}[a.cmd]() else 1)
