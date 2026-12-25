"""exp-023: does the PC give the same physics as the Mac? (lab/experiments/exp-023-pc-same-physics/README.md)

New worlds on this machine, from the oracle's start lattice on, against the numbers saved from the Mac's runs of exp-003
(v0.2.3 laws), exp-022 and exp-019 (v0.6). Every measurement is the old experiment's own code.
  $PY engine/tools/exp023.py smoke | run [--jobs 2] | status | analyze
"""
import argparse
import concurrent.futures as cf
import json
import os
import shutil
import subprocess
import sys

os.environ.setdefault("NUMBA_NUM_THREADS", "2")
import numpy as np

import exp003 as A
import exp013 as M
import exp021 as P
import exp022 as B

REPO, EXP_DIR = P.REPO, P.REPO / "lab/experiments/exp-023-pc-same-physics"
ROOT = P.RUNS / "exp-023"
TWINS, LIGHT = (1069, 1082, 1088), (1095, 1115)          # lit and dark, 1500 τ | lit only, 3000 τ (energy taken from the light)
CHEMS, SEEDS, MORE = TWINS + LIGHT, (11, 12, 13), (14, 15, 16)
WARM, D_STEPS = 500_000, 700_000
# largest shift that still counts as the same physics (README)
MARGIN = {"n_bonds": .01, "mean_size": .02, "n_distinct": .05, "largest_molecule": .10, "break_rate": .03, "sigma_D": .05,
          "size": .05, "kinds": .05, "large": .07, "repeats": .15, "Q_light": .03}
ALPHA = 0.001
# fields the export did not have in exp-003's time; their laws are off in the 700 τ stage, and build_export sets them itself
NEWER = {"A_s", "sigma_s", "kappa_max", "psi0_min", "psi0_max", "G_x", "p_x", "Estar_lo", "Estar_hi", "G1", "T_L"}

# exp-022's own code, pointed at this experiment's folders (at import, so worker processes get it too)
B.rid = lambda c, arm, s: f"exp-023-c{c}-{arm}-s{s}"
B.RUNS, B.STARTS = ROOT, ROOT / "starts"
B.LENGTH, B.WINDOW = {s: 1500 for s in SEEDS + MORE + (99,)}, {s: 800 for s in SEEDS + MORE + (99,)}


def worlds(seeds):
    return [(c, a, s) for s in seeds for c in CHEMS for a in (("lit", "dark") if c in TWINS else ("lit",))]


def steps_of(c):
    return 3_000_000 if c in LIGHT else 1_500_000


def engine(state, run_id, steps, obs, seed, extra):
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "logs").mkdir(exist_ok=True)
    shutil.rmtree(ROOT / run_id, ignore_errors=True)
    cmd = [*P.AWAKE, str(P.BIN), "run", "--state", str(state), "--steps", str(steps), "--n-obs", str(obs), "--run-seed", str(seed),
           "--run-id", run_id, "--experiment", "exp-023", "--out", str(ROOT), *extra]
    with open(ROOT / "logs" / f"{run_id}.log", "w") as lf:
        return subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode


def mark(d, er):
    if not er:
        (d / "exp023-ok.json").write_text(json.dumps({"finished": P.now(), "git": P.git()}))
    print(P.now(), d.name, er or "ok", flush=True)
    return not er


# ------------------------------------------------------------------------------------------- exp-003 stage: 0 to 700 τ
def d_dir(c, s):
    return ROOT / f"exp-023-c{c}-D-s{s}"


def lattice(c, s):
    """exp-003's driven start (its cmd_init), for run seed s."""
    import ark_export as ax
    from ark_oracle.simulation import Simulation
    L, d = A.box_L(), ROOT / "init" / f"c{c}-s{s}"
    vents = A.vents_for(A.T_HOT, L)
    sim = Simulation(ax.make_config(A.N_ATOMS, L, c, s, vents, dt=A.DT))
    sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
    d.mkdir(parents=True, exist_ok=True)
    for f, x, t in (("pos.f64", sim.pos, "<f8"), ("types.i32", sim.types, "<i4"), ("bonds.i32", sim.bonds, "<i4")):
        ax.write_bin(d / f, x, t)
    ax.write_meta(d / "meta.json", ax.export_meta(sim, c, vents, {"density": A.DENSITY, "pre_steps": 0, "has_forces": False, "traj": [],
                                                                  "experiment": "exp-023", "condition": "D"}))
    return d


def run_d(job, steps=D_STEPS):
    c, s = job
    d = d_dir(c, s)
    if (d / "exp023-ok.json").exists():
        return True
    rc = engine(ROOT / "init" / f"c{c}-s{s}", d.name, steps, 1000, s, ["--molecules-log"])
    er = [f"engine exit {rc}"] if rc else []
    if not er:
        m = A.read_metrics(d / "ledger.csv")
        if not all(m[k].all() for k in ("ledger_ok", "atoms_ok", "bonds_ok")) or len(m["step"]) < steps // 1000:
            er.append("ledger, atoms or bonds")
    return mark(d, er)


def measure_d(job):
    """exp-003's window means of one driven run (500–700 τ), as in its analyze()."""
    c, s = job
    d = d_dir(c, s)
    m, K = A.read_metrics(d / "metrics.csv"), len(json.loads((d / "config.json").read_text())["type_counts"])
    mol = A.load_molecules(d / "molecules.jsonl", K)
    i, j = (m["step"] > WARM) & (m["step"] <= D_STEPS), (m["step"] >= WARM) & (m["step"] <= D_STEPS)
    k = (mol["steps"] > WARM) & (mol["steps"] <= D_STEPS)
    assert i.sum() == k.sum() == 200 and j.sum() == 201
    return job, {"mean_size": mol["mean_size"][k].mean(), **{n: m[n][i].mean() for n in ("n_distinct", "largest_molecule", "n_bonds")},
                 "break_rate": A.block_rates(m["time"][j], m["break_events"][j])[0],
                 "sigma_D": A.block_rates(m["time"][j], m["entropy_prod"][j])[0]}


# --------------------------------------------------------------------------------------- v0.6 stage: from this run's 700 τ
def build(c, s):
    """exp-022's start states (its build()), from this machine's own 700 τ state."""
    src = ROOT / f"src-s{s}"
    M.RUNS = B.RUNS = src                                                   # where the old code looks for exp-003 states
    try:
        d = src / f"exp-003-c{c}-D" / "final_state"
        shutil.rmtree(d, ignore_errors=True)
        shutil.copytree(d_dir(c, s) / "final_state", d)
        m = P.meta(d)
        m["run_seed"] = 1                                                    # build_export only accepts seed 1; build() sets s again
        assert m["spec_version"] == "v0.2.3" and not any(m.get(k) for k in ("law_excitation", "law_kinetic_lock", "law_light", "law_bend_noncross"))
        m["physics"] = {k: v for k, v in m["physics"].items() if k not in NEWER}
        for k in ("Estar", "chi", "dG"):
            m.pop(k, None)
        (d / "meta.json").write_text(json.dumps(m, indent=1))
        return B.build(c, s)
    finally:
        M.RUNS, B.RUNS = P.RUNS, ROOT


def run_v06(job, steps=None):
    c, arm, s = job
    d, st, steps = ROOT / B.rid(*job), B.start_dir(*job), steps or steps_of(c)
    if (d / "exp023-ok.json").exists():
        return True
    rc = engine(st, d.name, steps, B.OBS, s, ["--snapshot-every", str(B.SNAP)])
    return mark(d, [f"engine exit {rc}"] if rc else P.check(d, st, steps))


def measure_v06(job):
    c, _, s = job
    d, (_, a) = ROOT / B.rid(*job), B.measure(job)
    r = {n: a[:, B.NAMES.index(n)].mean() for n in ("size", "kinds", "large", "repeats")}
    if c in LIGHT:
        led = A.read_metrics(d / "ledger.csv")
        assert led["step"][-1] == B.START + steps_of(c)
        r["Q_light"] = led["Q_light"][-1]
    return job, r


# ---------------------------------------------------------------------------------------------------------------- commands
def pool(f, jobs, n):
    with cf.ThreadPoolExecutor(n) as ex:
        return all(ex.map(f, jobs))


def cmd_run(seeds, jobs):
    if not json.loads((ROOT / "smoke.json").read_text())["pass"]:
        raise SystemExit("smoke has not passed")
    print(P.now(), "seeds", seeds, "git", P.git(), flush=True)
    cs = [(c, s) for s in seeds for c in CHEMS]
    for c, s in cs:
        if not (d_dir(c, s) / "exp023-ok.json").exists():
            lattice(c, s)
    ok = pool(run_d, cs, jobs)
    for c, s in cs if ok else []:
        if not (B.start_dir(c, "lit", s) / "meta.json").exists() and (er := build(c, s)):
            raise SystemExit(f"start state c{c} s{s}: {er}")
    ok = ok and pool(run_v06, worlds(seeds), jobs)
    print(P.now(), "batch ok" if ok else "FAILED", flush=True)
    return ok


def cmd_smoke():
    """Chemistry 1001 (not in the comparison): the whole chain, 25 τ of each world, one repeat bit for bit."""
    global D_STEPS
    c, s = 1001, 99
    lattice(c, s)
    q = {"D": run_d((c, s)), "build": build(c, s), "git": P.git()}
    q["v06"] = [run_v06((c, a, s), 25_000) for a in B.ARMS]
    shutil.copytree(ROOT / B.rid(c, "lit", s) / "final_state", ROOT / "smoke-first", dirs_exist_ok=True)
    (ROOT / B.rid(c, "lit", s) / "exp023-ok.json").unlink()
    run_v06((c, "lit", s), 25_000)
    q["repeats_exactly"] = P.sha(ROOT / "smoke-first") == P.sha(ROOT / B.rid(c, "lit", s) / "final_state")
    q["D_measures"] = measure_d((c, s))[1]
    q["pass"] = bool(q["D"] and not q["build"] and all(q["v06"]) and q["repeats_exactly"])
    (ROOT / "smoke.json").write_text(json.dumps(q, indent=1, default=float))
    print(json.dumps(q, indent=1, default=float))
    return q["pass"]


def cmd_status(seeds):
    done = [(ROOT / n / "exp023-ok.json").exists() for n in [d_dir(c, s).name for s in seeds for c in CHEMS] + [B.rid(*w) for w in worlds(seeds)]]
    print(sum(done), "of", len(done), "runs ok")
    for f in sorted(ROOT.glob("exp-023-c*/progress.json")):
        p = json.loads(f.read_text())
        if p["status"] != "done":
            print(f"{f.parent.name}  step {p['step']}  {p['steps_per_sec']} steps/s")
    return True


def mac_values():
    """{metric: {world: [the Mac's value per seed]}} from the committed results."""
    J = lambda p: json.loads((REPO / "lab/experiments" / p).read_text(encoding="utf8"))
    e3, e22, e19 = J("exp-003-chemistry-map-pilot/result.json")["metrics"], J("exp-022-breadth/result-s1.json"), J("exp-019-free-partners/result.json")
    v = {m: {} for m in MARGIN}
    for c in CHEMS:
        for m in ("n_bonds", "mean_size", "n_distinct", "largest_molecule", "break_rate"):
            v[m][c, "D"] = [e3["D_vs_E"][str(c)][m]["D"]]
        v["sigma_D"][c, "D"] = [e3["sigma_dot"][str(c)]["sigma_D"]]
        for a in ("lit", "dark") if c in TWINS else ("lit",):
            w = e22["lit"][str(c)] if a == "lit" else e22["pairs"][str(c)]["dark"]
            for m in ("size", "kinds", "large"):
                v[m][c, a] = [w[m]]
            if w["repeats"] >= B.FLOOR:
                v["repeats"][c, a] = [w["repeats"]]
        if c in LIGHT:
            v["Q_light"][c, "lit"] = [e19[f"per_run_seed{s}"][str(c)]["ledger"]["F9"]["light"]["Q_light"] for s in (1, 2)]
    return v


def judge(mac, pc):
    """mac, pc: {world: [value per seed]}. Shift of the Mac against the PC in log units, from the spread between seeds."""
    ws = sorted(mac)
    x, y = [np.log(mac[w]) for w in ws], [np.log(pc[w]) for w in ws]
    dof = sum(len(q) - 1 for q in x + y)
    s2 = sum(((q - q.mean()) ** 2).sum() for q in x + y) / dof
    d, g = np.array([a.mean() - b.mean() for a, b in zip(x, y)]), np.array([1 / len(a) + 1 / len(b) for a, b in zip(x, y)])
    se = np.sqrt(s2 * g.sum()) / len(ws)
    rng = np.random.default_rng(23)                                          # t and F by 10⁶ draws (no scipy in the project)
    t, F = np.abs(rng.standard_t(dof, 10**6)), rng.f(len(ws), dof, 10**6)
    h = np.quantile(t, 0.95) * se
    return {"worlds": len(ws), "dof": dof, "seed_spread": np.sqrt(s2), "shift": d.mean(), "ci95": [d.mean() - h, d.mean() + h],
            "p_shift": (t >= abs(d.mean()) / se).mean(), "p_scatter": (F >= (d ** 2 / g).mean() / s2).mean(),
            "each": {f"{c}-{a}": [q, z] for (c, a), q, z in zip(ws, d, d / np.sqrt(s2 * g))}}


def verdict(m, r):
    lo, hi = r["ci95"]
    if r["p_scatter"] < ALPHA or lo > MARGIN[m] or hi < -MARGIN[m]:
        return "different"
    return "same" if max(-lo, hi) <= MARGIN[m] else "unclear"


def cmd_analyze(seeds, jobs):
    with cf.ProcessPoolExecutor(jobs) as ex:
        D = dict(ex.map(measure_d, [(c, s) for s in seeds for c in CHEMS]))
        V = dict(ex.map(measure_v06, worlds(seeds)))
    mac, res = mac_values(), {}
    for m in MARGIN:
        pc = {(c, a): [(D[c, s] if a == "D" else V[c, a, s])[m] for s in seeds] for c, a in mac[m]}
        res[m] = judge(mac[m], pc)
        res[m].update(margin=MARGIN[m], verdict=verdict(m, res[m]), mac={f"{c}-{a}": q for (c, a), q in mac[m].items()},
                      pc={f"{c}-{a}": q for (c, a), q in pc.items()})
        r = res[m]
        print(f"{m:17s} {r['verdict']:9s} shift {r['shift']:+.2%}  95% [{r['ci95'][0]:+.2%}, {r['ci95'][1]:+.2%}]  allowed ±{MARGIN[m]:.0%}"
              f"  seed spread {r['seed_spread']:.2%}  p shift {r['p_shift']:.3f} scatter {r['p_scatter']:.3f}")
    v = [r["verdict"] for r in res.values()]
    row = 2 if "different" in v else 3 if "unclear" in v else 4
    print("row", row)
    (EXP_DIR / "result.json").write_text(json.dumps({"created": P.now(), "git": P.git(), "seeds": seeds, "row": row, "metrics": res}, indent=1, default=float))
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("smoke", "run", "status", "analyze"))
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--more", action="store_true", help="the three extra seeds (README, row 3)")
    a = ap.parse_args()
    sd = SEEDS + MORE if a.more else SEEDS
    ok = {"smoke": cmd_smoke, "run": lambda: cmd_run(sd, a.jobs), "status": lambda: cmd_status(sd), "analyze": lambda: cmd_analyze(sd, 4)}[a.cmd]()
    sys.exit(0 if ok else 1)
