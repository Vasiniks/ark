"""exp-023b: is the PC's engine right about chemistry 1095? (lab/experiments/exp-023b-check-1095/README.md)

A. The same 1095 start state continued by the engine (GPU) and by the oracle (CPU, the reference), eight run seeds each.
B. Six fresh 1095 worlds on the engine, to see how much molecule size really differs between worlds.
  $PY engine/tools/exp023b.py smoke | engine [--jobs 2] | oracle [--jobs 8] | status | analyze
Both run commands continue where they stopped; the oracle saves every 25 τ, exactly.
"""
import argparse
import concurrent.futures as cf
import json
import os
import re
import shutil
import subprocess
import sys

os.environ.setdefault("NUMBA_NUM_THREADS", "2")
import numpy as np

import exp023 as T

P, B, REPO = T.P, T.B, T.REPO
EXP_DIR, ROOT, START = REPO / "lab/experiments/exp-023b-check-1095", P.RUNS / "exp-023b", T.ROOT / "starts/c1095-lit-s11"
E_SEEDS, O_SEEDS, FRESH = tuple(range(201, 217)), tuple(range(101, 117)), tuple(range(17, 23))       # first look: 201-208, 101-108; row 3 added the rest
S0, STEPS, OBS, SNAP, W0 = 700_000, 1_500_000, 10_000, 25_000, 700_000       # steps; 1 τ = 1000. Window: the last 800 τ, as in exp-022
MARGIN = {k: T.MARGIN[k] for k in ("n_bonds", "mean_size", "largest_molecule", "break_rate", "size", "kinds", "large", "Q_light")} | {"sigma": T.MARGIN["sigma_D"]}
MAC_SIZE, P_OUT = 8.933093749999996, 0.01                                    # exp-022 result-s1.json, 1095 lit
B.LENGTH.update({s: 1500 for s in FRESH})                                    # at import, so worker processes get it too
B.WINDOW.update({s: 800 for s in FRESH})
KEEP = ("step", "n_bonds", "n_molecules", "largest_molecule", "break_events", "entropy_prod", "Q_light")


# ------------------------------------------------------------------------------------------------------- A: the oracle
def oracle(job):
    """One reference world. Series: KEEP every 10 τ; molecules every 25 τ, measured by the code that measures the engine's."""
    seed, out, steps = job
    if sys.platform == "win32":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype, k.SetPriorityClass.argtypes = ctypes.c_void_p, (ctypes.c_void_p, ctypes.c_uint32)
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)                    # below normal, so the PC stays usable
    import ark_export as ax
    from ark_oracle.observe import event_totals, summary
    out.mkdir(parents=True, exist_ok=True)
    if (out / "done.json").exists():
        return True
    sim, ck, f = ax.sim_from_export(START, p_att=None, threads=1, run_seed=seed), out / "checkpoint.npz", out / "series.json"
    assert sim.law_x and sim.law_lock and sim.lock_arm == "F" and sim.law_light and sim.phys.T_L == 3.0 and sim.phys.G1 == 9.0
    q = {"seed": seed, "metrics": [], "molecules": []}
    if ck.exists():
        sim.load(str(ck))
        q = json.loads(f.read_text())
        q = {**q, "metrics": [r for r in q["metrics"] if r[0] <= sim.step], "molecules": [r for r in q["molecules"] if r[0] <= sim.step]}
    ty = sim.types.astype("<i4")

    def row():
        c, s = sim.ledger_check(), summary(sim.pos, sim.types, sim.bonds, sim.L, sim.chem.K)
        assert c["ledger_ok"] and c["atoms_ok"] and c["bonds_ok"], f"ledger at {sim.step}"
        q["metrics"].append([int(sim.step), int(s["n_bonds"]), int(s["n_molecules"]), int(s["largest_molecule"]),
                             int(event_totals(sim.form_cnt, sim.break_cnt, sim.swap_cnt)["break_events"]), float(sim.entropy_prod()), sim.q_light()])
    if not q["metrics"]:
        row()
    while sim.step < S0 + steps:
        nxt = min((sim.step // k + 1) * k for k in (OBS, SNAP))
        sim.advance(nxt - sim.step)
        if sim.step % OBS == 0:
            row()
        if sim.step % SNAP == 0:
            q["molecules"].append([int(sim.step), *molecules(sim.bonds, ty)])
            f.with_suffix(".tmp").write_text(json.dumps(q))
            f.with_suffix(".tmp").replace(f)                                 # series first: a stop in between is trimmed on resume
            sim.save(str(ck))
    (out / "done.json").write_text(json.dumps({"finished": P.now(), "git": P.git(), "steps": steps}))
    print(P.now(), out.name, "ok", flush=True)
    return True


def molecules(b, ty):
    size, h = P.molecules(None, np.asarray(b).astype("<i4"), ty)
    return float((size ** 2).sum() / size.sum()), int(len(np.unique(h))), int((size >= B.LEAST).sum())


def cmd_oracle(jobs):
    need_smoke()
    with cf.ProcessPoolExecutor(jobs) as ex:
        return all(ex.map(oracle, [(s, ROOT / f"oracle-s{s}", STEPS) for s in O_SEEDS]))


# ------------------------------------------------------------------------------------------------------- A and B: the engine
def engine(job):
    seed, name, steps = job
    d, st = ROOT / name, ROOT / "starts" / f"s{seed}"
    if (d / "ok.json").exists():
        return True
    shutil.rmtree(st, ignore_errors=True)
    shutil.copytree(START, st)
    (st / "meta.json").write_text(json.dumps({**P.meta(START), "run_seed": seed}, indent=1))
    shutil.rmtree(d, ignore_errors=True)
    cmd = [*P.AWAKE, str(P.BIN), "run", "--state", str(st), "--steps", str(steps), "--n-obs", str(OBS), "--run-seed", str(seed),
           "--run-id", name, "--experiment", "exp-023b", "--out", str(ROOT), "--snapshot-every", str(SNAP)]
    (ROOT / "logs").mkdir(exist_ok=True)
    with open(ROOT / "logs" / f"{name}.log", "w") as lf:
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
    er = [f"engine exit {rc}"] if rc else P.check(d, st, steps)
    if not er:
        (d / "ok.json").write_text(json.dumps({"finished": P.now(), "git": P.git(), "engine": engine_sha()}))
    print(P.now(), name, er or "ok", flush=True)
    return not er


def engine_sha():
    import hashlib
    return hashlib.sha256(P.BIN.read_bytes()).hexdigest()


def cmd_engine(jobs):
    need_smoke()
    with cf.ThreadPoolExecutor(jobs) as ex:
        if not all(ex.map(engine, [(s, f"engine-s{s}", STEPS) for s in E_SEEDS])):
            return False
    for s in FRESH:                                                          # the lattice builder is not thread-safe: build first
        if not (T.ROOT / "init" / f"c1095-s{s}/meta.json").exists():
            T.lattice(1095, s)
    with cf.ThreadPoolExecutor(jobs) as ex:
        return all(fresh(ex))


def fresh(ex):
    """B: exp-023's own chain for 1095. Start lattice, 700 τ, v0.6 on, 1500 τ lit. The builds go one by one (they patch module paths)."""
    yield all(ex.map(T.run_d, [(1095, s) for s in FRESH]))
    for s in FRESH:
        if not (T.B.start_dir(1095, "lit", s) / "meta.json").exists():
            yield not T.build(1095, s)
    yield all(ex.map(lambda s: T.run_v06((1095, "lit", s), STEPS), FRESH))


# ------------------------------------------------------------------------------------------------------------ analysis
def values(metrics, mol, steps=STEPS, w0=W0):
    """metrics: {name: column} over KEEP; mol: rows (step, size, kinds, large)."""
    m, x = {k: np.asarray(v, float) for k, v in metrics.items()}, np.asarray(mol, float)
    t, u = m["step"] - S0, x[:, 0] - S0
    w, a, z, v = (t > w0) & (t <= steps), np.flatnonzero(t == w0)[0], np.flatnonzero(t == steps)[0], (u > w0) & (u <= steps)
    assert w.sum() == (steps - w0) // OBS and v.sum() == (steps - w0) // SNAP, "rows missing"
    return {"n_bonds": m["n_bonds"][w].mean(), "mean_size": (10_000 / m["n_molecules"][w]).mean(), "largest_molecule": m["largest_molecule"][w].mean(),
            "break_rate": m["break_events"][z] - m["break_events"][a], "sigma": m["entropy_prod"][z] - m["entropy_prod"][a], "Q_light": m["Q_light"][z],
            "size": x[v, 1].mean(), "kinds": x[v, 2].mean(), "large": x[v, 3].mean()}


def of_engine(d, steps=STEPS, w0=W0):
    ty = np.fromfile(d / "final_state/types.i32", "<i4")
    shape = np.fromfile(d / "final_state/bonds.i32", "<i4").reshape(len(ty), -1).shape
    mol = [[st, *molecules(B.load_bonds(d, st, shape), ty)] for st in range(S0 + SNAP, S0 + steps + 1, SNAP)]
    m = T.A.read_metrics(d / "metrics.csv")
    return values({k: m[k] for k in KEEP}, mol, steps, w0)


def of_oracle(d, steps=STEPS, w0=W0):
    q = json.loads((d / "series.json").read_text())
    return values(dict(zip(KEEP, np.array(q["metrics"], float).T)), q["molecules"], steps, w0)


def compare(m, ora, eng):
    """Shift = oracle minus engine, in logs; exp-023's interval, for this one world."""
    r = T.judge({(1095, "lit"): ora}, {(1095, "lit"): eng})
    lo, hi = r["ci95"]
    v = "different" if lo > MARGIN[m] or hi < -MARGIN[m] else "same" if max(-lo, hi) <= MARGIN[m] else "unclear"
    return {k: r[k] for k in ("dof", "seed_spread", "shift", "ci95", "p_shift")} | {
        "margin": MARGIN[m], "verdict": v, "oracle": list(ora), "engine": list(eng),
        "spread_each": [float(np.log(x).std(ddof=1)) for x in (ora, eng)]}                       # reported, not deciding


def outcome(v, p_size, p_fresh):
    return 2 if "different" in v else 3 if "unclear" in v else 4 if p_size < P_OUT else 6 if p_fresh < P_OUT else 5


def cmd_analyze():
    names = [f"engine-s{s}" for s in E_SEEDS] + [f"oracle-s{s}" for s in O_SEEDS]
    if miss := [n for n in names if not any((ROOT / n / k).exists() for k in ("ok.json", "done.json"))]:
        raise SystemExit(f"not finished: {miss}")
    with cf.ProcessPoolExecutor(6) as ex:
        eng, ora = list(ex.map(of_engine, [ROOT / f"engine-s{s}" for s in E_SEEDS])), list(ex.map(of_oracle, [ROOT / f"oracle-s{s}" for s in O_SEEDS]))
        new = [float(a[:, B.NAMES.index("size")].mean()) for _, a in ex.map(B.measure, [(1095, "lit", s) for s in FRESH])]
    res = {m: compare(m, [v[m] for v in ora], [v[m] for v in eng]) for m in MARGIN}
    for m, r in res.items():
        print(f"{m:17s} {r['verdict']:9s} shift {r['shift']:+.2%}  95% [{r['ci95'][0]:+.2%}, {r['ci95'][1]:+.2%}]  allowed ±{r['margin']:.0%}  spread {r['seed_spread']:.2%}  p {r['p_shift']:.3f}")
    b = fresh_test(new)
    print("B:", b)
    row = outcome([r["verdict"] for r in res.values()], res["size"]["p_shift"], b["p"])
    print("row", row)
    (EXP_DIR / "result.json").write_text(json.dumps({"created": P.now(), "git": P.git(), "row": row, "A": res, "B": b}, indent=1, default=float))
    return True


def fresh_test(new, mac=MAC_SIZE):
    """Could the Mac's world be one more of these? t test of one value against the fresh worlds, in logs."""
    x = np.log(new)
    t = (np.log(mac) - x.mean()) / (x.std(ddof=1) * np.sqrt(1 + 1 / len(x)))
    return {"fresh": list(map(float, new)), "spread": float(x.std(ddof=1)), "mac": mac, "off": float(np.log(mac) - x.mean()), "t": float(t),
            "p": float((np.abs(np.random.default_rng(23).standard_t(len(x) - 1, 10**6)) >= abs(t)).mean())}


# --------------------------------------------------------------------------------------------------------------- smoke
def need_smoke():
    if not json.loads((ROOT / "smoke.json").read_text())["pass"]:
        raise SystemExit("smoke has not passed")


def forces(src):
    """Engine against oracle on one grown 1095 world: random numbers, forces, energy; motion for up to 100 steps."""
    import ark_export as ax
    import export_oracle_state as X
    d = ROOT / "smoke-forces"
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(src, d)
    m = {**P.meta(START), "step": P.meta(src)["step"]}                       # the engine's JSON reader rounds the last digit of f64 tables; f32 is equal
    (d / "meta.json").write_text(json.dumps(m))
    np.zeros(m["n"], "i1").tofile(d / "e.i8")                                # forces do not depend on it, and `validate` cannot book its energy
    sim = ax.sim_from_export(d, p_att=None, threads=2)
    ax.write_bin(d / "forces.f64", sim.F, "<f8")
    ax.write_bin(d / "energies.f64", sim.E, "<f8")
    m.update(has_forces=True, u_total=float(sim.E.sum()), traj=[])
    (d / "philox.json").write_text(json.dumps(X.philox_vectors(m["move_key"], m["step"])))
    s2, k = ax.sim_from_export(d, p_att=0.0, threads=2), 0
    for n in (1, 10, 100):
        s2.advance(n - k)
        k = n
        ax.write_bin(d / f"traj_{n}.f64", s2.pos, "<f8")
        m["traj"].append({"steps": n, "U": s2.recompute_U(), "Q": s2.Q.tolist(), "R": float(s2.R[0]), "S": float(s2.S[0]), "U0": s2.U0})
    (d / "meta.json").write_text(json.dumps(m))
    r = subprocess.run([str(P.BIN), "validate", "--state", str(d)], capture_output=True, text=True)
    g = lambda k: [float(x) for x in re.findall(rf"\b{k}: ([-+.\de]+)", r.stdout)]
    return {"exit": r.returncode, "word_mismatches": g("word_mismatches"), "force_rel_rms": g("force_rel_rms"), "u_rel_err": g("u_rel_err"), "max_dx": g("max_abs_dx"), "text": r.stdout + r.stderr[-500:]}


def rule():
    """The rule on made-up data with the spreads seen in exp-023: equal machines, and a shift of twice the limit."""
    rng, sd = np.random.default_rng(5), {"n_bonds": .0024, "mean_size": .0043, "largest_molecule": .03, "break_rate": .005, "size": .016, "kinds": .0052, "large": .011, "Q_light": .0228, "sigma": .0237}
    fake = lambda k, off: compare(k, np.exp(rng.normal(off, sd[k], 8)), np.exp(rng.normal(0, sd[k], 8)))["verdict"]
    r = {k: {n: [v.count(x) for x in ("same", "unclear", "different")] for n, v in (("equal", [fake(k, 0) for _ in range(40)]), ("shifted", [fake(k, 2 * MARGIN[k]) for _ in range(40)]))} for k in sd}
    rows = [outcome(*x) for x in ((["same", "different", "unclear"], 1, 1), (["same", "unclear"], 1, 1), (["same"], .001, 1), (["same"], 1, 1), (["same"], 1, .001))]
    ok = all(v["equal"][2] == 0 and v["shifted"][0] == 0 for v in r.values()) and rows == [2, 3, 4, 5, 6]
    return r, ok


def cmd_smoke():
    q = {}
    for n in ("smoke-whole", "smoke-parts", "smoke-engine"):
        shutil.rmtree(ROOT / n, ignore_errors=True)
    # 1. a stopped and resumed oracle world equals an uninterrupted one, bit for bit (50 τ, ~4 min)
    with cf.ProcessPoolExecutor(2) as ex:
        w, h = ex.submit(oracle, (99, ROOT / "smoke-whole", 50_000)), ex.submit(oracle, (99, ROOT / "smoke-parts", 25_000))
        w.result(), h.result()
    (ROOT / "smoke-parts/done.json").unlink()
    with cf.ProcessPoolExecutor(1) as ex:
        ex.submit(oracle, (99, ROOT / "smoke-parts", 50_000)).result()
    a, b = (np.load(ROOT / n / "checkpoint.npz") for n in ("smoke-whole", "smoke-parts"))
    q["oracle_resumes_exactly"] = all(np.array_equal(a[k], b[k]) for k in a.files) and (ROOT / "smoke-whole/series.json").read_text() == (ROOT / "smoke-parts/series.json").read_text()
    # 2. the engine runs, passes its checks, and reads the shared start state as the oracle does
    q["engine"] = engine((99, "smoke-engine", 50_000))
    e, o = of_engine(ROOT / "smoke-engine", 50_000, 0), of_oracle(ROOT / "smoke-whole", 50_000, 0)
    q["after_50tau"] = {k: [e[k], o[k]] for k in e}
    m, r = T.A.read_metrics(ROOT / "smoke-engine/metrics.csv"), json.loads((ROOT / "smoke-whole/series.json").read_text())["metrics"][0]
    q["same_start"] = bool(m["step"][0] == r[0] == S0 and [m[k][0] for k in KEEP[1:4]] == r[1:4])
    # 3. forces and motion on a grown world (3000 τ, largest molecules)
    f = q["forces"] = forces(T.ROOT / B.rid(1095, "lit", 11) / "final_state")
    q["forces_ok"] = bool(f["exit"] == 0 and f["word_mismatches"] == [0] and f["force_rel_rms"][0] < 1e-5 and f["u_rel_err"][0] < 1e-6)   # the engine test's limits
    # 4. the rule on made-up data
    q["rule"], q["rule_ok"] = rule()
    q["pass"] = all(q[k] for k in ("oracle_resumes_exactly", "engine", "same_start", "forces_ok", "rule_ok"))
    (ROOT / "smoke.json").write_text(json.dumps(q, indent=1, default=float))
    print(json.dumps(q, indent=1, default=float))
    return q["pass"]


def cmd_status():
    for s in O_SEEDS:
        f = ROOT / f"oracle-s{s}/series.json"
        print("oracle", s, f"{(json.loads(f.read_text())['molecules'][-1][0] - S0) / STEPS:.0%}" if f.exists() else "-")
    print("engine", sum((ROOT / f"engine-s{s}/ok.json").exists() for s in E_SEEDS), f"of {len(E_SEEDS)}; fresh",
          sum((T.ROOT / B.rid(1095, "lit", s) / "exp023-ok.json").exists() for s in FRESH), "of 6")
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("smoke", "engine", "oracle", "status", "analyze"))
    ap.add_argument("--jobs", type=int)
    a = ap.parse_args()
    ROOT.mkdir(parents=True, exist_ok=True)
    ok = {"smoke": cmd_smoke, "engine": lambda: cmd_engine(a.jobs or 2), "oracle": lambda: cmd_oracle(a.jobs or 8), "status": cmd_status, "analyze": cmd_analyze}[a.cmd]()
    sys.exit(0 if ok else 1)
