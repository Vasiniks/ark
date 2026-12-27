"""exp-026: similar molecules in the saved worlds of exp-024 and exp-025 (lab/experiments/exp-026-similar-molecules/README.md).

  PY=oracle/.venv/Scripts/python.exe   (PYTHONUTF8=1)
  $PY engine/tools/exp026.py selftest     plants families in the common 700 τ states; lit worlds are not touched
  $PY engine/tools/exp026.py analyze"""
import json
import os
import sys

os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import numpy as np

import bigworld as B
import exp019 as X
import exp021 as P
import similar as S

OUT = P.REPO / "lab/experiments/exp-026-similar-molecules"
WORLDS = [("025", 1095, 31), ("025", 1007, 31), ("025", 1016, 31), ("024", 1007, 21), ("024", 1007, 22)]
TIMES = {"025": range(1600, 3001, 100), "024": range(24_000, 33_001, 1000)}
SPOTS = {"025": (1000, 1500, 2000, 2500, 3000), "024": range(25_000, 33_001, 2000)}


def state(w, t):
    """Positions, bonds and types of a snapshot, or of the common 700 τ state (t = None)."""
    if t is None:
        d = w.early / "final_state"
        pos, b = np.fromfile(d / "pos.f64", "<f8"), np.fromfile(d / "bonds.i32", "<i4")
    else:
        d, step = w.piece((t - 1) // B.EXPS[w.exp]["piece"]), B.START + t * 1000
        pos, b = np.fromfile(d / f"snapshots/pos_{step}.f32", "<f4").astype(float), np.fromfile(d / f"snapshots/bonds_{step}.i32", "<i4")
        d = d / "final_state"
    return pos.reshape(-1, 2), b.reshape(-1, 4).astype(np.int64), np.fromfile(d / "types.i32", "<i4")


def large(w, pos, b, ty):
    """Fragments, centres and far-zone flag of the large molecules."""
    size, _, h, cen, mol = B.molecules(pos, b, ty, w.L)
    use = np.flatnonzero(size >= B.LEAST)
    k = 2 * w.tiles
    v = (cen[use] * k / w.L) % 1.0 - 0.5
    return (*S.fragments(ty, b, mol, use), cen[use], np.hypot(v[:, 0], v[:, 1]) * w.L / k >= B.R_FAR, h[use])


def sub(s, f, keep):
    """The same lists for a part of the molecules."""
    n = np.diff(s)
    return np.concatenate([[0], np.cumsum(n[keep])]), f[np.repeat(keep, n)]


def one(L, s, f, cen, far, rng):
    """Everything one snapshot adds to a world's sums."""
    sf, ff = sub(s, f, far)
    c = cen[far]
    p, q = X.close_pairs(c, L, B.NEAR)
    reg, a = S.regions(c, L), S.pairs_alike(sf, ff, p, q, S.LIKE)
    return {"family": S.tally(s, f, S.regions(cen, L), rng), "far": S.tally(sf, ff, reg, rng), "large": len(s) - 1,
            "near": np.stack([np.bincount(reg[p[a]], minlength=S.REG), np.bincount(reg[p], minlength=S.REG)]).astype(float)}


def add(rows):
    return {k: np.sum([r[k] for r in rows], 0) for k in ("family", "far", "near")}


def neighbours(W, skip):
    keep = np.arange(S.REG) != (-1 if skip is None else skip)
    return W["near"][0][keep].sum() / max(W["near"][1][keep].sum() * S.chance(W["far"], skip), 1e-9)


def family(W, skip):
    return S.chance(W["family"], skip)


def compare(lit, ref):
    """The two pass marks that use sums; `ref` is the dark twin or the control."""
    r, z = S.log_ratio(family, lit, ref)
    n, zn = S.log_ratio(neighbours, lit, ref)
    a = neighbours(lit, None)
    return {"family": {"lit": family(lit, None), "ref": family(ref, None), "ratio": r, "z": z, "pass": bool(r >= 1.5 and z >= 5)},
            "neighbours": {"lit": a, "ref": neighbours(ref, None), "ratio": n, "z": zn, "pass": bool(a >= 1.25 and n >= 1.25 and zn >= 5)}}


def spots(w, times, seed):
    out = []
    for t in times:
        s, f, cen, far, _ = large(w, *state(w, t))
        s, f = sub(s, f, far)
        p, q = X.close_pairs(cen[far], w.L, B.NEAR)
        out.append({"t": t, **(S.spot(s, f, p, q, np.random.default_rng([seed, t])) or {"score": 0.0, "p": 1.0, "chance99": 0.0})})
    return out


def spot_pass(lit, dark):
    top = max(r["score"] for r in dark)
    return bool(sum(r["p"] <= 0.002 and r["score"] >= 2 * top for r in lit) >= 3)


# ------------------------------------------------------------------------------------------------------- planted families
def mutant(rng, ty, b, atoms, K, val):
    """Fragments of a copy of one molecule in which one outer atom has another type (or, half of the time, is lost)."""
    ix = {a: i for i, a in enumerate(atoms)}
    nb = [[ix[x] for x in b[a] if x >= 0] for a in atoms]
    t = [int(ty[a]) for a in atoms]
    leaf = int(rng.choice([i for i in range(len(t)) if len(nb[i]) == 1] or range(len(t))))
    drop = rng.random() < 0.5 and len(nb[leaf]) == 1
    if not drop:
        t[leaf] = int(rng.choice([k for k in range(K) if k != t[leaf]]))
    out = []
    for i in range(len(t)):
        if drop and i == leaf:
            continue
        k = sorted(t[x] + 1 for x in nb[i] if not (drop and x == leaf))
        c = t[i]
        for x in [0] * (4 - len(k)) + k:
            c = c * 10 + x
        out.append(c)
    return sorted(out)


def replant(s, f, where, lists):
    """The molecules at `where` replaced by the given fragment lists."""
    parts = np.split(f, s[1:-1])
    for i, q in zip(where, lists):
        parts[i] = np.array(q, np.int64)
    return np.concatenate([[0], np.cumsum([len(x) for x in parts])]), np.concatenate(parts)


def cmd_selftest():
    out = {}
    # likeness by hand: a chain 0-1-0-1-0-1-0-1-0-1 against itself, without its last atom, and with that atom changed
    def frag(t):
        n = len(t)
        b = np.array([[i - 1, i + 1 if i + 1 < n else -1, -1, -1] for i in range(n)])
        return S.fragments(np.array(t), b, np.zeros(n, int), np.array([0]))[1]
    c = [0, 1] * 5
    for name, other, want in (("same", c, 1.0), ("one lost", c[:-1], 8 / 11), ("one outer changed", c[:-1] + [2], 8 / 12), ("one inner changed", c[:5] + [2] + c[6:], 7 / 13)):
        x, y = frag(c), frag(other)
        s, f = np.array([0, len(x), len(x) + len(y)]), np.concatenate([x, y])
        assert S.alike(s, f, 0, 1, want) and not S.alike(s, f, 0, 1, want + 0.01), name
    for exp, chem, seed in WORLDS[:4]:
        w, rng = B.World(exp, chem, "lit", seed), np.random.default_rng([chem, seed])
        pos, b, ty = state(w, None)
        size, _, _, cen, mol = B.molecules(pos, b, ty, w.L)
        s, f, cen, far, h = large(w, pos, b, ty)
        use, m = np.flatnonzero(size >= B.LEAST), len(s) - 1
        base = add([one(w.L, s, f, cen, far, rng)])
        # the parent: a molecule of 10-12 atoms that few others resemble
        sh = S.share(s, f, rng.choice(m, 500, replace=False), S.LIKE)
        cand = [i for i in rng.permutation(m) if 10 <= size[use[i]] <= 12][:200]
        par = min(cand, key=lambda i: sh[i])
        atoms = np.flatnonzero(mol == use[par]).tolist()
        K = int(ty.max()) + 1
        kids = [mutant(rng, ty, b, atoms, K, None) for _ in range(2000)]
        ks = np.concatenate([[0], np.cumsum([len(x) for x in kids])])
        kf = np.concatenate([np.array(x) for x in kids])
        p, q = S.random_pairs(len(kids), 20_000, rng)
        r = {"large": m, "family_at_start": family(base, None), "two_mutants_are_relatives": float(S.pairs_alike(ks, kf, p, q, S.LIKE).mean())}
        lists = lambda n: [kids[i] for i in rng.integers(len(kids), size=n)]
        r["family_passes_from"] = next((x for x in (0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6) if compare(add([one(w.L, *replant(
            s, f, rng.choice(m, int(x * m), replace=False), lists(int(x * m))), cen, far, rng)]), base)["family"]["pass"]), None)
        # neighbours: a share x of the molecules sits in patches of relatives 20 σ wide
        F = np.flatnonzero(far)

        def patches(x):
            where, left = set(), int(x * len(F))
            while len(where) < left:
                d = cen[F] - cen[rng.choice(F)]
                d -= w.L * np.round(d / w.L)
                where |= set(F[(d ** 2).sum(1) < 100].tolist())
            return np.array(sorted(where))
        r["neighbours_pass_from"] = None
        for x in (0.02, 0.05, 0.1, 0.15, 0.2, 0.3):
            at = patches(x)
            if compare(add([one(w.L, *replant(s, f, at, lists(len(at))), cen, far, rng)]), base)["neighbours"]["pass"]:
                r["neighbours_pass_from"] = x
                break
        # spot: n relatives in one place, twenty worlds each; counted if it beats every deal
        sf, ff = sub(s, f, far)
        p, q = X.close_pairs(cen[far], w.L, B.NEAR)
        r["spot_unplanted"] = S.spot(sf, ff, p, q, rng)
        r["spot_found_of_20"] = {}
        for n in (3, 4, 6, 8, 12, 20):
            hit = 0
            for _ in range(20):
                d = cen[far] - cen[far][rng.integers(far.sum())]
                d -= w.L * np.round(d / w.L)
                o = np.argsort((d ** 2).sum(1))[:n]
                hit += S.spot(*replant(sf, ff, o, lists(n)), p, q, rng, deals=30)["score"] > 2 * r["spot_unplanted"]["score"]
            r["spot_found_of_20"][n] = hit
        out[f"exp-{exp} {chem} s{seed}"] = r
        print(f"exp-{exp} {chem}", json.dumps(r, default=float), flush=True)
    (OUT / "selftest.json").write_text(json.dumps(out, indent=1, default=float))
    return True


def world_pair(job):
    """One lit world against its dark twin and against the same bonds at random."""
    import exp027 as C
    exp, chem, seed = job
    w = {a: B.World(exp, chem, a, seed) for a in B.ARMS}
    val = np.array(json.loads((w["lit"].start / "meta.json").read_text())["valence"])
    W, n, counts = {}, {}, {}
    for a in B.ARMS:
        rows, counts[a] = [], []
        for t in TIMES[exp]:
            pos, b, ty = state(w[a], t)
            s, f, cen, far, _ = large(w[a], pos, b, ty)
            rows.append(one(w[a].L, s, f, cen, far, np.random.default_rng([chem, seed, t])))
            counts[a].append(C.bond_counts(ty, b, len(val)))
        W[a], n[a] = add(rows), float(np.mean([r["large"] for r in rows]))
    change = np.rint(np.mean(counts["lit"], 0) - np.mean(counts["dark"], 0)).astype(np.int64)
    rows, short = [], []
    for t in list(TIMES[exp])[::3]:                                             # a third of the snapshots is plenty: they are strongly alike
        pos, b, ty = state(w["dark"], t)
        b, sh = C.control(pos, b, ty, val, w["dark"].L, np.maximum(C.bond_counts(ty, b, len(val)) + change, 0), np.random.default_rng([chem, seed, t, 27]))
        s, f, cen, far, _ = large(w["dark"], pos, b, ty)
        rows.append(one(w["dark"].L, s, f, cen, far, np.random.default_rng([chem, seed, t])))
        short.append(sh)
    W["control"], n["control"] = add(rows), float(np.mean([r["large"] for r in rows]))
    sp = {a: spots(w[a], SPOTS[exp], seed) for a in B.ARMS}
    return job, {"large": n, "bonds_changed": int(np.abs(change).sum()), "control_short": float(np.mean(short)), "dark": compare(W["lit"], W["dark"]),
                 "control": compare(W["lit"], W["control"]), "spots": sp, "spot_pass": spot_pass(sp["lit"], sp["dark"])}


def row(tests):
    both = [k for k, r in tests.items() if r["spot_pass"] or any(r["dark"][m]["pass"] and r["control"][m]["pass"] for m in ("family", "neighbours"))]
    single = [k for k, r in tests.items() if any(r["dark"][m]["pass"] or r["control"][m]["pass"] for m in ("family", "neighbours"))]
    return (2, both) if both else (3, single) if single else (4, [])


def cmd_analyze():
    from concurrent.futures import ProcessPoolExecutor
    res = {"created": P.now(), "git": P.git(), "like": S.LIKE, "tests": {}}
    with ProcessPoolExecutor(3) as ex:
        for (exp, chem, seed), r in ex.map(world_pair, WORLDS):
            res["tests"][f"exp-{exp} {chem} s{seed}"] = r
            print(f"exp-{exp} {chem} s{seed}  large {({k: round(v) for k, v in r['large'].items()})}  bonds changed {r['bonds_changed']}, no place for {r['control_short']:.1%}")
            for m in ("family", "neighbours"):
                d, c = r["dark"][m], r["control"][m]
                print(f"   {m:10s} lit {d['lit']:.4f}  dark {d['ref']:.4f} (x{d['ratio']:.3f}, z {d['z']:.1f}{' PASS' if d['pass'] else ''})  control {c['ref']:.4f} (x{c['ratio']:.3f}, z {c['z']:.1f}{' PASS' if c['pass'] else ''})")
            print("   spot", "PASS" if r["spot_pass"] else "", *(f" {a}: p {[round(q['p'], 3) for q in r['spots'][a]]} score {[round(q['score'], 1) for q in r['spots'][a]]}" for a in B.ARMS), flush=True)
    res["row"], res["hits"] = row(res["tests"])
    print("row", res["row"], res["hits"])
    (OUT / "result.json").write_text(json.dumps(res, indent=1, default=float))
    return True


if __name__ == "__main__":
    sys.exit(0 if {"selftest": cmd_selftest, "analyze": cmd_analyze}[sys.argv[1]]() else 1)
