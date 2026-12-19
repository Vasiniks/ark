"""Engine phase 2, validation (b): statistical agreement of the GPU engine (reactions on,
coloured sweep) with the CPU oracle (sequential sweep) at uniform T.

Both codes continue the same exported equilibrium states (oracle exp-001 final states,
engine/tools/export_from_run.py), with independent run seeds, and sample the same
observables with the same definitions (oracle observe.py; engine observe.rs):

  set A (exp-001: one type, valence 1, ε = 0, B = −1.04, N = 2000, density 0.1):
        bonded fraction 2·n_bonds/N, and P(bonded | r) for pairs within r_react where
        neither atom is bonded to a third atom (exp-001 check-3 sampler), per 0.1σ bin
  set B (exp-001 chemistry seed 1, N = 4000, density 0.4):
        bonds per type pair, molecule-size distribution, n_molecules, largest molecule,
        distinct hashes, U per atom

Usage (the engine side runs on the GPU, `ark-engine sample`, see engine/README.md):

  # oracle continuations (2 worker processes x 1 numba thread)
  oracle/.venv/bin/python engine/tools/compare_rxn.py oracle --set A \
      --starts engine/runs/cmp/A-dt0.001-s1/start,... --seeds 101 --burn 10000 --steps 100000 \
      --every 100 --out engine/runs/cmp/A/oracle
  # comparison
  oracle/.venv/bin/python engine/tools/compare_rxn.py analyze --set A \
      --engine engine/runs/cmp/A/engine_*.json --oracle engine/runs/cmp/A/oracle/*.json \
      --exp001 runs/exp-001-A2-A-dt0.001-s1,... --out engine/runs/cmp/A/compare.json

Errors: between-run standard errors (runs are independent); for the per-bin
histograms, a bootstrap over (run, block) units. z = (engine − oracle)/sqrt(se_e² + se_o²).
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import multiprocessing as mp
import os
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

SIZE_BINS = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 6), (7, 10), (11, 20), (21, 50), (51, 10 ** 9)]


# ---------------------------------------------------------------------- oracle side
def oracle_worker(job):
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import numba
    numba.set_num_threads(1)
    import ark_export as ax
    from ark_oracle.observe import bonds_by_pair, components, molecule_hashes, pair_bond_histogram
    start, seed, burn, steps, every, pair_hist, out = job
    t0 = time.time()
    sim = ax.sim_from_export(start, p_att=None, threads=1, run_seed=seed)
    K = sim.chem.K
    sim.advance(burn)
    tot0 = sim.totals.copy()
    f0 = sim.form_cnt.copy()
    b0 = sim.break_cnt.copy()
    s0 = int(sim.swap_cnt.sum())
    rec = {"seed": seed, "start_step": int(sim.step) - burn, "burn": burn, "steps": steps, "every": every,
           "n_bonds": [], "n_molecules": [], "largest_molecule": [], "n_distinct": [], "U": [],
           "bonds_by_pair": [], "size_hist": [0]}
    nsamp = steps // every
    nblk = 10
    ph = [[np.zeros(15), np.zeros(15), np.zeros(15)] for _ in range(nblk)]
    for si in range(nsamp):
        sim.advance(every)
        comp = components(sim.bonds)
        roots, sizes, hashes = molecule_hashes(sim.types, sim.bonds, comp)
        mol = sizes >= 2
        rec["n_bonds"].append(int((sim.bonds >= 0).sum() // 2))
        rec["n_molecules"].append(int(mol.sum()))
        rec["largest_molecule"].append(int(sizes.max()))
        rec["n_distinct"].append(int(len(np.unique(hashes[mol]))) if mol.any() else 0)
        rec["U"].append(float(sim.E.sum()))
        rec["bonds_by_pair"].append(bonds_by_pair(sim.types, sim.bonds, K).ravel().tolist())
        h = np.bincount(sizes)
        if len(rec["size_hist"]) < len(h):
            rec["size_hist"] += [0] * (len(h) - len(rec["size_hist"]))
        for s, c in enumerate(h):
            rec["size_hist"][s] += int(c)
        if pair_hist:
            nb, nu, ps = pair_bond_histogram(sim.pos, sim.types, sim.bonds, sim.eps, sim.Btab, sim.P, sim.L)
            k = min(nblk - 1, si * nblk // nsamp)
            ph[k][0] += nb
            ph[k][1] += nu
            ph[k][2] += ps
    tot = sim.totals - tot0
    rec["pair_hist_blocks"] = ([{"n_bonded": b[0].tolist(), "n_unbonded": b[1].tolist(), "p_sum": b[2].tolist()}
                                for b in ph] if pair_hist else None)
    rec["events_window"] = {"totals": tot.tolist(), "form": (sim.form_cnt - f0).ravel().tolist(),
                            "break": (sim.break_cnt - b0).ravel().tolist(),
                            "swap_total": int(sim.swap_cnt.sum()) - s0}
    rec["seconds"] = time.time() - t0
    doc = {"engine": "oracle (sequential sweep)", "state": str(start), "N": int(sim.N), "L": float(sim.L), "K": K,
           "runs": [rec]}
    pathlib.Path(out).write_text(json.dumps(doc))
    return f"{out}: {rec['seconds']:.0f}s, bonded fraction {2 * np.mean(rec['n_bonds']) / sim.N:.4f}"


def cmd_oracle(a):
    starts = a.starts.split(",")
    seeds = [int(s) for s in a.seeds.split(",")]
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = []
    for st in starts:
        tag = pathlib.Path(st).parent.name
        for sd in seeds:
            f = out / f"oracle_{tag}_s{sd}.json"
            if f.exists():
                print(f"skip {f} (exists)")
                continue
            jobs.append((st, sd, a.burn, a.steps, a.every, a.set == "A", str(f)))
    with mp.get_context("spawn").Pool(a.workers) as pool:
        for msg in pool.imap_unordered(oracle_worker, jobs):
            print(msg, flush=True)


# ---------------------------------------------------------------------- analysis
def load_runs(patterns):
    runs = []
    for pat in patterns:
        for f in sorted(glob.glob(pat)):
            d = json.loads(pathlib.Path(f).read_text())
            for r in d["runs"]:
                r["_N"] = d["N"]
                r["_K"] = d["K"]
                r["_file"] = f
                runs.append(r)
    return runs


def mean_se(x):
    x = np.asarray(x, dtype=float)
    if len(x) < 2:
        return float(x.mean()), float("nan")
    return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))


def z(me, se_e, mo, se_o):
    d = math.sqrt(se_e ** 2 + se_o ** 2)
    return (me - mo) / d if d > 0 else float("nan")


def size_fractions(hist):
    """Fraction of atoms in molecules of size within each SIZE_BINS class."""
    h = np.asarray(hist, dtype=float)
    s = np.arange(len(h))
    mass = h * s
    tot = mass.sum()
    return np.array([mass[(s >= lo) & (s <= hi)].sum() / tot for lo, hi in SIZE_BINS])


def exp001_reference(dirs, set_):
    """Oracle exp-001 windows (n_bonds from metrics.csv after equilibration; P(bonded|r)
    block histograms and type-pair bond series from exp001_data.npz)."""
    import csv
    out = []
    for d in dirs:
        d = pathlib.Path(d)
        cfg = json.loads((d / "config.json").read_text())
        npz = np.load(d / "exp001_data.npz")
        eq = int(npz["pair_steps"][0]) if len(npz["pair_steps"]) else 0
        rows = [r for r in csv.DictReader(open(d / "metrics.csv")) if int(r["step"]) > eq]
        rec = {"n_bonds": [int(r["n_bonds"]) for r in rows], "n_molecules": [int(r["n_molecules"]) for r in rows],
               "largest_molecule": [int(r["largest_molecule"]) for r in rows],
               "n_distinct": [int(r["n_distinct"]) for r in rows], "U": [float(r["U"]) for r in rows],
               "_N": cfg["N"], "_file": str(d)}
        allrows = list(csv.DictReader(open(d / "metrics.csv")))
        a0 = [r for r in allrows if int(r["step"]) <= eq][-1]
        a1 = allrows[-1]
        rec["steps"] = int(a1["step"]) - int(a0["step"])
        rec["events_window"] = {"totals": [None] + [int(a1[k]) - int(a0[k]) for k in
                                                    ("form_events", "break_events", "swap_events")]}
        K = npz["pair_counts"].shape[1]
        rec["_K"] = K
        rec["bonds_by_pair"] = [pc.ravel().tolist() for pc in npz["pair_counts"]]
        if set_ == "A":
            rec["pair_hist_blocks"] = [{"n_bonded": h[0].tolist(), "n_unbonded": h[1].tolist(), "p_sum": h[2].tolist()}
                                       for h in npz["hist"]]
        out.append(rec)
    return out


def pair_hist_stats(runs, rng, nboot=2000):
    units = [(np.array(b["n_bonded"]), np.array(b["n_unbonded"]), np.array(b["p_sum"]))
             for r in runs for b in (r.get("pair_hist_blocks") or [])]
    nb = np.array([u[0] for u in units])
    nu = np.array([u[1] for u in units])
    ps = np.array([u[2] for u in units])
    tot = nb.sum(0) + nu.sum(0)
    p = np.divide(nb.sum(0), tot, out=np.full(tot.shape, np.nan), where=tot > 0)
    pb = np.divide(ps.sum(0), tot, out=np.full(tot.shape, np.nan), where=tot > 0)
    boots = []
    for _ in range(nboot):
        idx = rng.integers(0, len(units), len(units))
        t = nb[idx].sum(0) + nu[idx].sum(0)
        boots.append(np.divide(nb[idx].sum(0), t, out=np.full(t.shape, np.nan), where=t > 0))
    se = np.nanstd(np.array(boots), axis=0, ddof=1)
    return {"p": p, "se": se, "p_boltzmann": pb, "n_bonded": nb.sum(0), "n_unbonded": nu.sum(0), "units": len(units)}


def compare_pair_hist(e, o):
    ok = (e["n_bonded"] >= 50) & (e["n_unbonded"] >= 50) & (o["n_bonded"] >= 50) & (o["n_unbonded"] >= 50)
    zz = (e["p"] - o["p"]) / np.sqrt(e["se"] ** 2 + o["se"] ** 2)
    zb = (e["p"] - e["p_boltzmann"]) / e["se"]
    bins = np.nonzero(ok)[0]
    return {
        "bins_used": [round(0.1 * b + 0.05, 2) for b in bins],
        "engine_p": e["p"][bins].round(5).tolist(), "engine_se": e["se"][bins].round(5).tolist(),
        "oracle_p": o["p"][bins].round(5).tolist(), "oracle_se": o["se"][bins].round(5).tolist(),
        "boltzmann_p": e["p_boltzmann"][bins].round(5).tolist(),
        "z": zz[bins].round(2).tolist(), "chi2_per_dof": float(np.mean(zz[bins] ** 2)), "dof": int(len(bins)),
        "max_abs_z": float(np.max(np.abs(zz[bins]))),
        "engine_vs_boltzmann_chi2_per_dof": float(np.mean(zb[bins] ** 2)),
    }


def scalar_cmp(name, ev, ov):
    me, se_e = mean_se(ev)
    mo, se_o = mean_se(ov)
    return {"quantity": name, "engine": me, "engine_se": se_e, "n_engine": len(ev), "oracle": mo, "oracle_se": se_o,
            "n_oracle": len(ov), "z": z(me, se_e, mo, se_o)}


def per_run(runs, f):
    return [f(r) for r in runs]


def cmd_analyze(a):
    rng = np.random.default_rng(12345)
    eng = load_runs(a.engine)
    ora = load_runs(a.oracle)
    ref = exp001_reference(a.exp001.split(","), a.set) if a.exp001 else []
    N = eng[0]["_N"]
    res = {"set": a.set, "N": N, "engine_runs": len(eng), "oracle_runs": len(ora), "exp001_runs": len(ref),
           "engine_files": sorted({r["_file"] for r in eng}), "oracle_files": sorted({r["_file"] for r in ora}),
           "scalars": [], "notes": []}
    bf = lambda r: 2.0 * np.mean(r["n_bonds"]) / r["_N"]  # noqa: E731
    res["scalars"].append(scalar_cmp("bonded fraction (vs fresh oracle)", per_run(eng, bf), per_run(ora, bf)))
    if ref:
        res["scalars"].append(scalar_cmp("bonded fraction (vs exp-001 windows)", per_run(eng, bf), per_run(ref, bf)))
    upa = lambda r: np.mean(r["U"]) / r["_N"]  # noqa: E731
    res["scalars"].append(scalar_cmp("U per atom (vs fresh oracle)", per_run(eng, upa), per_run(ora, upa)))
    for key in ["n_molecules", "largest_molecule", "n_distinct"]:
        f = lambda r, k=key: float(np.mean(r[k]))  # noqa: E731
        res["scalars"].append(scalar_cmp(f"{key} (vs fresh oracle)", per_run(eng, f), per_run(ora, f)))
        if ref and a.set == "B":
            res["scalars"].append(scalar_cmp(f"{key} (vs exp-001 windows)", per_run(eng, f), per_run(ref, f)))
    # event rates per atom per step (kinetics: expected close, not required equal)
    for q, nm in [(1, "form"), (2, "break"), (3, "swap"), (0, "attempts")]:
        ev = [r["events_window"]["totals"][q] / r["steps"] / r["_N"] for r in eng]
        ov = [r["events_window"]["totals"][q] / r["steps"] / r["_N"] for r in ora]
        res["scalars"].append(scalar_cmp(f"{nm} rate per atom-step (kinetics, vs fresh oracle)", ev, ov))
        if ref and q > 0:
            rv = [r["events_window"]["totals"][q] / r["steps"] / r["_N"] for r in ref]
            res["scalars"].append(scalar_cmp(f"{nm} rate per atom-step (kinetics, vs exp-001)", ev, rv))
    if a.set == "A":
        e = pair_hist_stats(eng, rng)
        o = pair_hist_stats(ora, rng)
        res["pair_hist_vs_fresh_oracle"] = compare_pair_hist(e, o)
        if ref:
            r_ = pair_hist_stats(ref, rng)
            res["pair_hist_vs_exp001"] = compare_pair_hist(e, r_)
    else:
        K = eng[0]["_K"]
        pairs = [(i, j) for i in range(K) for j in range(i, K)]
        bp_e = np.array([np.mean(r["bonds_by_pair"], axis=0) for r in eng])
        bp_o = np.array([np.mean(r["bonds_by_pair"], axis=0) for r in ora])
        rows = []
        zs = []
        for (i, j) in pairs:
            k = i * K + j
            if bp_e[:, k].mean() < 1 and bp_o[:, k].mean() < 1:
                continue
            c = scalar_cmp(f"bonds {i}-{j}", bp_e[:, k], bp_o[:, k])
            rows.append(c)
            zs.append(c["z"])
        res["bonds_by_pair_vs_fresh_oracle"] = {"rows": rows, "chi2_per_dof": float(np.mean(np.square(zs))),
                                                "dof": len(zs), "max_abs_z": float(np.max(np.abs(zs)))}
        if ref:
            bp_r = np.array([np.mean(r["bonds_by_pair"], axis=0) for r in ref])
            rows2, zs2 = [], []
            for (i, j) in pairs:
                k = i * K + j
                if bp_e[:, k].mean() < 1 and bp_r[:, k].mean() < 1:
                    continue
                c = scalar_cmp(f"bonds {i}-{j}", bp_e[:, k], bp_r[:, k])
                rows2.append(c)
                zs2.append(c["z"])
            res["bonds_by_pair_vs_exp001"] = {"rows": rows2, "chi2_per_dof": float(np.mean(np.square(zs2))),
                                              "dof": len(zs2), "max_abs_z": float(np.max(np.abs(zs2)))}
        fe = np.array([size_fractions(r["size_hist"]) for r in eng])
        fo = np.array([size_fractions(r["size_hist"]) for r in ora])
        rows, zs = [], []
        for b, (lo, hi) in enumerate(SIZE_BINS):
            nm = f"atom fraction in molecules of size {lo}" + (f"-{hi}" if hi != lo else "") if hi < 10 ** 9 \
                else f"atom fraction in molecules of size >= {lo}"
            c = scalar_cmp(nm, fe[:, b], fo[:, b])
            rows.append(c)
            if np.isfinite(c["z"]):
                zs.append(c["z"])
        res["size_distribution_vs_fresh_oracle"] = {"rows": rows, "chi2_per_dof": float(np.mean(np.square(zs))),
                                                    "dof": len(zs), "max_abs_z": float(np.max(np.abs(zs)))}
    out = pathlib.Path(a.out)
    out.write_text(json.dumps(res, indent=1, default=float))
    print_report(res)


def print_report(res):
    print(f"set {res['set']}: engine runs {res['engine_runs']}, fresh oracle runs {res['oracle_runs']}, "
          f"exp-001 runs {res['exp001_runs']}")
    for c in res["scalars"]:
        print(f"  {c['quantity']:<48} engine {c['engine']:.5g} ± {c['engine_se']:.2g} (n={c['n_engine']})   "
              f"oracle {c['oracle']:.5g} ± {c['oracle_se']:.2g} (n={c['n_oracle']})   z = {c['z']:+.2f}")
    for k in ["pair_hist_vs_fresh_oracle", "pair_hist_vs_exp001"]:
        if k in res:
            h = res[k]
            print(f"  P(bonded|r) {k}: {h['dof']} bins, chi2/dof {h['chi2_per_dof']:.2f}, max |z| {h['max_abs_z']:.2f}; "
                  f"engine vs Boltzmann chi2/dof {h['engine_vs_boltzmann_chi2_per_dof']:.2f}")
            for r, pe, se, po, so, pb, zz in zip(h["bins_used"], h["engine_p"], h["engine_se"], h["oracle_p"],
                                                 h["oracle_se"], h["boltzmann_p"], h["z"]):
                print(f"     r={r:.2f}  engine {pe:.4f}±{se:.4f}  oracle {po:.4f}±{so:.4f}  Boltzmann {pb:.4f}  z {zz:+.2f}")
    for k in ["bonds_by_pair_vs_fresh_oracle", "bonds_by_pair_vs_exp001", "size_distribution_vs_fresh_oracle"]:
        if k in res:
            h = res[k]
            print(f"  {k}: {h['dof']} entries, chi2/dof {h['chi2_per_dof']:.2f}, max |z| {h['max_abs_z']:.2f}")
            for c in h["rows"]:
                print(f"     {c['quantity']:<42} engine {c['engine']:.4g} ± {c['engine_se']:.2g}   "
                      f"oracle {c['oracle']:.4g} ± {c['oracle_se']:.2g}   z {c['z']:+.2f}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    o = sub.add_parser("oracle")
    o.add_argument("--set", choices=["A", "B"], required=True)
    o.add_argument("--starts", required=True)
    o.add_argument("--seeds", default="101")
    o.add_argument("--burn", type=int, default=10000)
    o.add_argument("--steps", type=int, default=100000)
    o.add_argument("--every", type=int, default=100)
    o.add_argument("--workers", type=int, default=2)
    o.add_argument("--out", required=True)
    n = sub.add_parser("analyze")
    n.add_argument("--set", choices=["A", "B"], required=True)
    n.add_argument("--engine", nargs="+", required=True)
    n.add_argument("--oracle", nargs="+", required=True)
    n.add_argument("--exp001", default="")
    n.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "oracle":
        cmd_oracle(a)
    else:
        cmd_analyze(a)


if __name__ == "__main__":
    sys.exit(main())
