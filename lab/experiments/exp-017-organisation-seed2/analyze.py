"""exp-017: organisation in the storing feedback chemistries, from saved exp-015 runs (no new runs).

usage: analyze.py --seed 1|2 [--jobs N] [--out FILE]
Reuses engine/tools/exp015.py for loading and for the O1-O3 series. Seed 1 is for checking the script only.
"""
import argparse, json, os, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "engine" / "tools"))
import exp015 as X  # noqa: E402

CHEMS, DELTA, Z, C_MIN, R_N = (1007, 1016, 1043), 0.02, 3.8, 1.5, 5.0
FAR, ARMS = 8.0 + 4.7, ("F9", "F0", "A9", "A0")


def dd(s):
    """[F9 - F0] - [A9 - A0] per 100 tau block, relative to |mean A0|, with the AR(1) z."""
    a = {k: np.asarray(s[k], float) for k in ARMS}
    r = X.M.ar1_sample((a["F9"] - a["F0"]) - (a["A9"] - a["A0"]))
    base = abs(float(a["A0"].mean()))
    rel = r["mean"] / base
    return {"delta": r["mean"], "rel": rel, "z": r["z"], "n_eff": r["n_eff"], "base_A0": base,
            "min_detectable_rel": Z * r["se"] / base, "means": {k: float(a[k].mean()) for k in ARMS},
            "effect": bool(abs(rel) >= DELTA and abs(r["z"]) >= Z)}


def metrics(runs, tp):
    M = X.M
    at = {a: M.block_sum(runs[a]["t"], runs[a]["nt_far"], tp) for a in ARMS}
    f0 = at["A0"].sum(0) / at["A0"].sum()
    out = {}
    for name, key in (("O1", "ends_ex"), ("O3", "eb_ex")):
        out[name] = dd({a: M.std_blocks(at[a], M.block_sum(runs[a]["t"], runs[a][key], tp), f0)[0] for a in ARMS})
    out["O2"] = dd({a: M.block_mean(runs[a]["t"], runs[a]["o2_bw"], tp) for a in ARMS})
    return out


def clumping(rdir, a, b, scarce, n_null=40, far=None):
    """C = pooled neighbours of stored far a-b bonds within R_N, over the same for random far scarce atoms."""
    far = FAR if far is None else far
    c = json.load(open(rdir / "config.json")); L = c["L"]
    V = np.array([[v["x"], v["y"]] for v in c["vents"]])
    ty = np.fromfile(rdir / "final_state" / "types.i32", dtype=np.int32)
    steps = sorted(int(f[6:-4]) for f in os.listdir(rdir / "snapshots") if f.startswith("bonds_"))
    t0 = c["start_step"]
    steps = [s for s in steps if 1.5e6 < s - t0 <= 3.0e6][::5]
    rng = np.random.default_rng(17)

    def d(P, Q):
        q = P[:, None] - Q[None]; q -= L * np.round(q / L); return np.sqrt((q ** 2).sum(-1))

    def pairs(P):
        return (np.count_nonzero(d(P, P) < R_N) - len(P)) if len(P) > 1 else 0
    obs, nul, n = [], [], []
    for s in steps:
        B = np.fromfile(rdir / "snapshots" / f"bonds_{s}.i32", dtype=np.int32).reshape(-1, 4)
        P = np.fromfile(rdir / "snapshots" / f"pos_{s}.f32", dtype=np.float32).reshape(-1, 2).astype(float)
        i, j = np.repeat(np.arange(len(B)), 4), B.ravel()
        k = j > i; i, j = i[k], j[k]
        k = ((ty[i] == a) & (ty[j] == b)) | ((ty[i] == b) & (ty[j] == a)); i, j = i[k], j[k]
        v = P[j] - P[i]; v -= L * np.round(v / L); Q = (P[i] + v / 2) % L
        Q = Q[d(Q, V).min(1) >= far] if len(Q) else Q
        S = P[ty == scarce]; S = S[d(S, V).min(1) >= far]
        n.append(len(Q)); obs.append(pairs(Q))
        nul.append(np.mean([pairs(S[rng.choice(len(S), len(Q), replace=False)]) for _ in range(n_null)]))
    o, m = np.array(obs, float), np.array(nul, float)
    boot = [o[k].sum() / m[k].sum() for k in rng.integers(0, len(o), (4000, len(o))) if m[k].sum() > 0]
    C, ci = o.sum() / m.sum(), np.percentile(boot, [2.5, 97.5]).tolist()
    return {"C": C, "ci95": ci, "mean_bonds": float(np.mean(n)), "snapshots": len(steps),
            "effect": bool(C >= C_MIN and ci[0] > 1.0)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seed", type=int, required=True); p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--out")
    p.add_argument("--far", type=float, default=FAR, help="far boundary of C from a vent centre (12.7 as preregistered; 14.3 = the project's)")
    a = p.parse_args()
    tp = X.TP_MAIN
    have, missing = X.load_chems(CHEMS, ROOT / "runs", a.jobs, seed=a.seed, tp=tp)
    if missing:
        sys.exit(f"missing runs: {missing}")
    per = {}
    for c, (ci, runs) in have.items():
        r = X.arm_run("F9", c, a.seed)
        pa, pb = json.load(open(ROOT / "lab/experiments/exp-015-catalysis-cap/result.json"))["summary"][str(c)]["pair"]
        m = metrics(runs, tp)
        m["C"] = clumping(ROOT / "runs" / r["id"], pa, pb, ci["scarce"][0], far=a.far)
        m["ledger_ok"] = all(runs[k]["ledger"]["ok"] for k in ARMS)
        if a.seed == 1:
            o = X.organisation15(runs, ci, tp)
            m["check_vs_exp015"] = max(abs(m[k]["means"][q] - o[k]["means"][q]) for k in ("O1", "O2", "O3") for q in ARMS)
        per[c] = m
    eff = {c: [k for k in ("O1", "O2", "O3", "C") if per[c][k]["effect"]] for c in per}
    res = {"id": "exp-017", "seed": a.seed, "per_chemistry": per, "effects": eff,
           "checks_ok": all(per[c]["ledger_ok"] for c in per), "row": None}
    if a.seed == 2:
        res["row"] = 1 if not res["checks_ok"] else (2 if any(eff.values()) else 3)
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    for c in per:
        print(c, {k: (round(per[c][k]["rel"], 4), "z", round(per[c][k]["z"], 1), "mdd", round(per[c][k]["min_detectable_rel"], 4)) for k in ("O1", "O2", "O3")},
              "C", round(per[c]["C"]["C"], 2), [round(x, 2) for x in per[c]["C"]["ci95"]], "n", round(per[c]["C"]["mean_bonds"], 1),
              "check", per[c].get("check_vs_exp015"))
    print("effects", eff, "row", res["row"])


if __name__ == "__main__":
    main()
