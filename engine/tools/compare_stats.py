"""Validation 3: statistics of a no-reaction run, GPU engine vs oracle (p_att = 0).

    # 1. GPU run (snapshots for g(r), U every n_obs steps in metrics.csv)
    engine/target/release/ark-engine run --state engine/testdata/n4000 --steps 20000 \
        --n-obs 100 --snapshot-every 500 --out engine/runs --run-id stats-gpu
    # 2. oracle reference + comparison
    oracle/.venv/bin/python engine/tools/compare_stats.py --state engine/testdata/n4000 \
        --gpu-runs engine/runs/stats-gpu --seeds 1 --steps 20000 --out stats.json

With several seeds (one GPU run per seed, `ark-engine run --run-seed S`), standard errors
come from the spread of replica means (independent runs); with one seed they come from
block averaging.

Both runs start from the same exported state (same chemistry, run seed and Philox
counters; bonds frozen). Statistics use steps after --burn. Errors are standard errors
as described below. Reported:
  * mean U per atom, mean R (integrator residual) per atom per step, mean Q per atom per step
  * g(r) on [0, r_max) in bins of dr; per-bin z = Δ / sqrt(se_gpu² + se_oracle²),
    χ²/dof over bins with g > 0.05
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ark_export as ax  # noqa: E402


def rdf(pos, L, r_max, dr):
    """g(r) of one configuration (all pairs, minimum image)."""
    N = len(pos)
    nb = int(round(r_max / dr))
    hist = np.zeros(nb)
    for a in range(0, N, 400):
        d = pos[a:a + 400, None, :] - pos[None, :, :]
        d -= L * np.round(d / L)
        r = np.sqrt((d ** 2).sum(-1))
        r = r[(r > 0) & (r < r_max)]
        hist += np.bincount((r / dr).astype(np.int64), minlength=nb)[:nb]
    edges = np.arange(nb + 1) * dr
    shell = np.pi * (edges[1:] ** 2 - edges[:-1] ** 2)
    rho = N / L ** 2
    return hist / (N * rho * shell)


def block_stats(x, nblocks):
    """Mean and standard error from contiguous block means (x: [T, ...])."""
    x = np.asarray(x)
    T = (len(x) // nblocks) * nblocks
    b = x[:T].reshape(nblocks, T // nblocks, *x.shape[1:]).mean(axis=1)
    return b.mean(axis=0), b.std(axis=0, ddof=1) / np.sqrt(nblocks)


def oracle_run(state, steps, n_obs, snap_every, threads, cache, run_seed=None):
    if cache.exists():
        d = np.load(cache)
        if int(d["steps"]) == steps:
            return {k: d[k] for k in d.files}
    sim = ax.sim_from_export(state, p_att=0.0, threads=threads, run_seed=run_seed)
    s0 = sim.step
    U, Qt, R, steps_l, snaps, snap_steps = [], [], [], [], [], []
    t0 = time.time()
    done = 0
    while done < steps:
        sim.advance(n_obs)
        done += n_obs
        steps_l.append(s0 + done)
        U.append(sim.recompute_U())
        Qt.append(float(sim.Q.sum()))
        R.append(float(sim.R[0]))
        if done % snap_every == 0:
            snaps.append(sim.pos.copy())
            snap_steps.append(s0 + done)
    el = time.time() - t0
    out = {"steps": np.array(steps), "step": np.array(steps_l), "U": np.array(U), "Q": np.array(Qt),
           "R": np.array(R), "snaps": np.array(snaps), "snap_steps": np.array(snap_steps),
           "U0": np.array(sim.U0), "seconds": np.array(el)}
    np.savez(cache, **out)
    print(f"oracle seed {run_seed}: {steps} steps in {el:.1f}s ({steps / el:.0f} steps/s)", flush=True)
    return out


def gpu_run(run_dir, N):
    rows = list(csv.DictReader(open(run_dir / "metrics.csv")))
    step = np.array([int(r["step"]) for r in rows])
    U = np.array([float(r["U"]) for r in rows])
    Q = np.array([float(r["Q_cold"]) + float(r["Q_hot"]) for r in rows])
    R = np.array([float(r["R_integrator"]) for r in rows])
    snaps, snap_steps = [], []
    for p in sorted((run_dir / "snapshots").glob("pos_*.f32"), key=lambda p: int(p.stem.split("_")[1])):
        snaps.append(np.fromfile(p, dtype="<f4").reshape(N, 2).astype(np.float64))
        snap_steps.append(int(p.stem.split("_")[1]))
    return {"step": step[1:], "U": U[1:], "Q": Q[1:], "R": R[1:], "U0": U[0], "snaps": np.array(snaps),
            "snap_steps": np.array(snap_steps)}


def per_step_increments(step, x, x0):
    """Per-step increment of a cumulative series sampled at `step` (x0 at the first sample's start)."""
    xs = np.concatenate([[x0], x])
    ss = np.concatenate([[step[0] - (step[1] - step[0])], step])
    return np.diff(xs) / np.diff(ss)


def summarize(d, N, L, s0, a):
    keep = d["step"] > s0 + a.burn
    u = d["U"][keep] / N
    dq = per_step_increments(d["step"], d["Q"], 0.0)[keep] / N
    dR = per_step_increments(d["step"], d["R"], 0.0)[keep] / N
    sk = d["snap_steps"] > s0 + a.burn
    g = np.array([rdf(p, L, a.r_max, a.dr) for p in d["snaps"][sk]])
    m, se = block_stats(u, a.blocks)
    gm, gse = block_stats(g, min(a.blocks, len(g)))
    return {"U": float(m), "U_se_block": float(se), "Q": float(dq.mean()), "R": float(dR.mean()),
            "g": gm, "g_se_block": gse, "n_U": int(keep.sum()), "n_snap": int(sk.sum())}


def compare(o, g, keys, a):
    """o, g: lists of per-replica summaries. SE across replicas (or block SE for one replica)."""
    res = {}
    R = len(o)
    for k in keys:
        xo = np.array([x[k] for x in o])
        xg = np.array([x[k] for x in g])
        if R > 1:
            so, sg = xo.std(ddof=1) / np.sqrt(R), xg.std(ddof=1) / np.sqrt(R)
        else:
            so, sg = o[0].get(k + "_se_block", np.nan), g[0].get(k + "_se_block", np.nan)
        res[k] = {"oracle": float(xo.mean()), "oracle_se": float(so), "gpu": float(xg.mean()), "gpu_se": float(sg),
                  "z": float((xg.mean() - xo.mean()) / np.hypot(so, sg))}
    go = np.array([x["g"] for x in o])
    gg = np.array([x["g"] for x in g])
    if R > 1:
        so, sg = go.std(0, ddof=1) / np.sqrt(R), gg.std(0, ddof=1) / np.sqrt(R)
    else:
        so, sg = o[0]["g_se_block"], g[0]["g_se_block"]
    mo, mg = go.mean(0), gg.mean(0)
    r = (np.arange(len(mo)) + 0.5) * a.dr
    sel = (mo > 0.05) | (mg > 0.05)
    z = (mg - mo) / np.sqrt(so ** 2 + sg ** 2 + 1e-300)
    res["g_r"] = {"bins": int(sel.sum()), "max_abs_z": float(np.abs(z[sel]).max()),
                  "chi2_per_dof": float((z[sel] ** 2).mean()),
                  "frac_bins_abs_z_gt_2": float((np.abs(z[sel]) > 2).mean()),
                  "peak_r_oracle": float(r[np.argmax(mo)]), "peak_r_gpu": float(r[np.argmax(mg)]),
                  "peak_g_oracle": float(mo.max()), "peak_g_gpu": float(mg.max()),
                  "max_abs_diff": float(np.abs(mg - mo)[sel].max())}
    res["g_table"] = [[round(float(rr), 3), round(float(x), 4), round(float(ex), 4), round(float(y), 4),
                       round(float(ey), 4)] for rr, x, ex, y, ey in zip(r, mo, so, mg, sg)]
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--state", required=True)
    ap.add_argument("--gpu-runs", nargs="+", required=True, help="GPU run dirs, one per seed")
    ap.add_argument("--seeds", nargs="+", type=int, required=True, help="run seeds of the GPU runs (same order)")
    ap.add_argument("--steps", type=int, default=20000)
    ap.add_argument("--n-obs", type=int, default=100)
    ap.add_argument("--snap-every", type=int, default=500)
    ap.add_argument("--burn", type=int, default=2000, help="steps discarded at the start")
    ap.add_argument("--blocks", type=int, default=8)
    ap.add_argument("--r-max", type=float, default=4.0)
    ap.add_argument("--dr", type=float, default=0.05)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", required=True, help="JSON summary path")
    a = ap.parse_args(argv)
    assert len(a.gpu_runs) == len(a.seeds)
    state = pathlib.Path(a.state)
    meta = ax.read_export(state)["meta"]
    N, L, s0 = meta["n"], meta["l"], meta["step"]
    o_sum, g_sum = [], []
    for run, seed in zip(a.gpu_runs, a.seeds):
        run_dir = pathlib.Path(run)
        cfg = json.loads((run_dir / "config.json").read_text())
        assert int(cfg["run_seed"]) == seed, f"{run_dir}: run_seed {cfg['run_seed']} != {seed}"
        orc = oracle_run(state, a.steps, a.n_obs, a.snap_every, a.threads, run_dir / "oracle_reference.npz", seed)
        o_sum.append(summarize(orc, N, L, s0, a))
        g_sum.append(summarize(gpu_run(run_dir, N), N, L, s0, a))
    keys = ["U", "Q", "R"]
    res = {"N": N, "L": L, "start_step": s0, "steps": a.steps, "burn": a.burn, "seeds": a.seeds,
           "units": "U per atom; Q and R per atom per step",
           "pooled": compare(o_sum, g_sum, keys, a),
           "same_seed_pair": compare(o_sum[:1], g_sum[:1], ["U"], a),
           "per_replica": [{"seed": s, "oracle_U": o["U"], "gpu_U": g["U"], "oracle_R": o["R"], "gpu_R": g["R"]}
                           for s, o, g in zip(a.seeds, o_sum, g_sum)]}
    pathlib.Path(a.out).write_text(json.dumps(res, indent=1))
    show = json.loads(json.dumps(res))
    for k in ["pooled", "same_seed_pair"]:
        show[k].pop("g_table")
    print(json.dumps(show, indent=1))


if __name__ == "__main__":
    sys.exit(main())
