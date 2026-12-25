"""exp-021: eleven times longer, lit against dark (lab/experiments/exp-021-longer/README.md).

Saved v0.6 runs (3000 τ) are continued for 30,000 τ in three segments. "dark" is the same state and the same laws with
every source at background temperature (vents T = 1, light T_L = 1). GPU parts need the sandbox off.

  $PY engine/tools/exp021.py build | smoke | run [--jobs 4] | status | analyze
"""
import argparse
import concurrent.futures as cf
import csv
import datetime
import hashlib
import json
import pathlib
import shutil
import subprocess
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(HERE), str(REPO / "oracle"), str(REPO / "lab/experiments/exp-019-free-partners")]
RUNS, BIN = REPO / "runs", REPO / "engine/target/release" / ("ark-engine.exe" if sys.platform == "win32" else "ark-engine")
AWAKE = ["caffeinate", "-i"] if sys.platform == "darwin" else []             # keeps a Mac from sleeping
EXP_DIR, STARTS, SMOKE = REPO / "lab/experiments/exp-021-longer", RUNS / "exp-021-starts", RUNS / "exp-021-smoke"
SOURCE = {(1007, 1): "exp-015-c1007-F9", (1007, 2): "exp-015-c1007-F9s2",
          (1095, 1): "exp-019-c1095-F9", (1095, 2): "exp-019-c1095-F9s2"}
ARMS, SEGMENTS = ("lit", "dark"), (1, 2, 3)
START, SEG_STEPS, SNAP, OBS = 3_700_000, 10_000_000, 50_000, 10_000        # steps; 1 τ = 1000 steps
GROW, AHEAD, Z_MIN, REPEAT_FLOOR = 0.05, 0.05, 3.0, 0.005                    # preregistered thresholds


def rid(c, s, arm, seg):
    return f"exp-021-c{c}-{arm}-s{s}-p{seg}"


def start_dir(c, s, arm):
    return STARTS / f"c{c}-{arm}-s{s}"


def state_for(c, s, arm, seg):
    return start_dir(c, s, arm) if seg == 1 else RUNS / rid(c, s, arm, seg - 1) / "final_state"


def meta(d):
    return json.loads((pathlib.Path(d) / "meta.json").read_text())


# --------------------------------------------------------------------------------------------------------- start states
def cmd_build():
    ok = True
    for (c, s), src in SOURCE.items():
        for arm in ARMS:
            d = start_dir(c, s, arm)
            shutil.rmtree(d, ignore_errors=True)
            shutil.copytree(RUNS / src / "final_state", d)
            m = meta(d)
            if arm == "dark":
                m["class_t"] = [1.0] * len(m["class_t"])
                m["vents"] = [[*v[:3], 1.0] for v in m["vents"]]
                m["vents_cfg"] = [{**v, "T": 1.0} for v in m["vents_cfg"]]
                m["physics"]["T_L"] = m["physics_overrides"]["T_L"] = 1.0
            m.update(experiment="exp-021", condition=f"{arm}: v0.6", source_state=str(RUNS / src / "final_state"))
            (d / "meta.json").write_text(json.dumps(m, indent=1))
            good = (m["step"] == START and m["run_seed"] == s and m["law_light"] and m["law_kinetic_lock"]
                    and m["kinetic_lock_arm"] == "F" and m["law_excitation"] and m["chem_seed"] == c and m["n"] == 10_000)
            ok &= good
            print(d.name, "ok" if good else "WRONG", "T:", m["class_t"], "T_L:", m["physics"]["T_L"])
    return ok


# --------------------------------------------------------------------------------------------------------------- runs
def cmd_for(state, out, run_id, steps):
    return [*AWAKE, str(BIN), "run", "--state", str(state), "--steps", str(steps), "--n-obs", str(OBS),
            "--run-id", run_id, "--experiment", "exp-021", "--out", str(out), "--snapshot-every", str(SNAP)]


def launch(state, out, run_id, steps):
    out.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(out / run_id, ignore_errors=True)
    with open(out / f"{run_id}.log", "w") as lf:
        return subprocess.run(cmd_for(state, out, run_id, steps), stdout=lf, stderr=subprocess.STDOUT).returncode


def check(d, state, steps):
    """Errors in a finished run: status, step range, sources, laws, ledger, atoms, bond table."""
    try:
        p, cfg, m0, m1 = json.loads((d / "progress.json").read_text()), json.loads((d / "config.json").read_text()), \
            meta(state), meta(d / "final_state")
    except FileNotFoundError as e:
        return [f"missing {e.filename}"]
    er = []
    if p["status"] != "done" or m1["step"] != m0["step"] + steps:
        er.append("not finished")
    if (cfg["run_seed"] != m0["run_seed"] or cfg["light"]["T_L"] != m0["physics"]["T_L"]
            or cfg["bath_classes"]["T"] != m0["class_t"] or cfg["kinetic_lock"]["arm"] != "F" or not cfg["law_excitation"]):
        er.append("configuration")
    with open(d / "ledger.csv") as f:
        rows = list(csv.DictReader(f))
    okc = [k for k in rows[0] if k == "ok" or k.endswith("_ok")]
    if not okc or any(r[k].lower() not in ("true", "1") for r in rows for k in okc) or p["latest"]["ledger_error"] != 0:
        er.append("ledger")
    t = np.fromfile(d / "final_state/types.i32", "<i4")
    b = np.fromfile(d / "final_state/bonds.i32", "<i4").reshape(len(t), -1)
    if not np.array_equal(t, np.fromfile(pathlib.Path(state) / "types.i32", "<i4")):
        er.append("atom types")
    i, k = np.nonzero(b >= 0)
    if not (b[b[i, k]] == i[:, None]).any(1).all() or ((b >= 0).sum(1) > np.asarray(m1["valence"])[t]).any():
        er.append("bond table")
    return er


def done(c, s, arm, seg):
    return (RUNS / rid(c, s, arm, seg) / "exp021-ok.json").exists()


def chain_step(job):
    c, s, arm, seg = job
    d, st = RUNS / rid(*job), state_for(*job)
    rc = launch(st, RUNS, d.name, SEG_STEPS)
    (RUNS / "exp-021-logs").mkdir(exist_ok=True)
    (RUNS / f"{d.name}.log").replace(RUNS / "exp-021-logs" / f"{d.name}.log")
    er = [f"engine exit {rc}"] if rc else check(d, st, SEG_STEPS)
    if not er:
        (d / "exp021-ok.json").write_text(json.dumps({"finished": now(), "git": git()}))
    print(now(), d.name, er or "ok", flush=True)
    return not er


def now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def git():
    return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()


def cmd_run(jobs):
    """All worlds get segment 1, then segment 2, then segment 3, so a stop leaves equal lengths."""
    if not json.loads((SMOKE / "smoke.json").read_text())["pass"]:
        raise SystemExit("smoke has not passed")
    for seg in SEGMENTS:
        todo = [(c, s, a, seg) for (c, s) in SOURCE for a in ARMS if not done(c, s, a, seg)]
        print(now(), "segment", seg, len(todo), "runs, git", git(), flush=True)
        with cf.ThreadPoolExecutor(jobs) as ex:
            if not all(list(ex.map(chain_step, todo))):
                raise SystemExit(f"segment {seg}: a run failed; stopped")
    return True


def cmd_status():
    for seg in SEGMENTS:
        for (c, s) in SOURCE:
            for a in ARMS:
                f = RUNS / rid(c, s, a, seg) / "progress.json"
                if f.exists():
                    p = json.loads(f.read_text())
                    print(f"{f.parent.name:28s} {'OK' if done(c, s, a, seg) else p['status']:8s} "
                          f"{(p['step'] - START - (seg - 1) * SEG_STEPS) / SEG_STEPS:6.1%}  {p['steps_per_sec']} steps/s")
    return True


def sha(d):
    return {f: hashlib.sha256((d / f).read_bytes()).hexdigest() for f in ("pos.f64", "bonds.i32", "e.i8")}


def cmd_smoke():
    """100 τ: (a) 50 + 50 τ equals 100 τ bit for bit, (b) checks pass, (c) dark: no net heat from light or vents beyond
    noise, (d) speed with four runs side by side."""
    a, b = start_dir(1095, 1, "lit"), start_dir(1007, 1, "dark")
    jobs = [(a, "whole", 100_000), (a, "half1", 50_000), (b, "dark", 100_000), (start_dir(1007, 1, "lit"), "lit", 100_000)]
    with cf.ThreadPoolExecutor(4) as ex:
        rc = list(ex.map(lambda j: launch(j[0], SMOKE, j[1], j[2]), jobs))
    rc.append(launch(SMOKE / "half1/final_state", SMOKE, "half2", 50_000))
    sps = {j[1]: json.loads((SMOKE / j[1] / "progress.json").read_text())["steps_per_sec"] for j in jobs}
    errs = {j[1]: check(SMOKE / j[1], j[0], j[2]) for j in jobs}
    errs["half2"] = check(SMOKE / "half2", SMOKE / "half1/final_state", 50_000)
    q = {"exit": rc, "errors": errs, "continues_exactly": sha(SMOKE / "whole/final_state") == sha(SMOKE / "half2/final_state"),
         "steps_per_sec": sps, "hours_all": round(24 * SEG_STEPS / sum(sps.values()) / 3600, 1), "git": git()}
    q["pass"] = not any(rc) and not any(errs.values()) and q["continues_exactly"]
    (SMOKE / "smoke.json").write_text(json.dumps(q, indent=1))
    print(json.dumps(q, indent=1))
    return q["pass"]


# ----------------------------------------------------------------------------------------------------------- analysis
def molecules(pos, b, ty):
    """Size and kind (graph hash) of every molecule, monomers included."""
    from ark_oracle import observe as O
    n = len(ty)
    comp = np.arange(n)
    i, k = np.nonzero(b >= 0)
    j = b[i, k]
    while True:                                                   # smallest label spreads through each molecule
        new = comp.copy()
        np.minimum.at(new, i, comp[j])
        new = new[new]
        if np.array_equal(new, comp):
            break
        comp = new
    _, size, h = O.molecule_hashes(ty.astype(np.int64), np.sort(b, 1)[:, ::-1].astype(np.int64), comp.astype(np.int64))
    return size, h


def repeats(size, h, least=8):
    """Chance that two molecules of at least `least` atoms, drawn at random, are the same kind."""
    k = np.unique(h[size >= least], return_counts=True)[1]
    n = k.sum()
    return float((k * (k - 1)).sum() / (n * (n - 1))) if n > 1 else float("nan")


def measure(job):
    """Per snapshot of one world: time, molecule size (O2, far), kinds, repeats, largest molecule, stored bonds."""
    import swap_null as Q
    c, s, arm = job
    ci, out = Q.X.W.ci_full(c), []
    for seg in SEGMENTS:
        if not done(c, s, arm, seg):
            break
        d = RUNS / rid(c, s, arm, seg)
        ctx = Q.X.Z.RunCtx(d)
        ty = ctx.types
        for st in range(START + (seg - 1) * SEG_STEPS + SNAP, START + seg * SEG_STEPS + 1, SNAP):
            p, b = ctx.load(st)
            size, h = molecules(p, b, ty)
            i, j = Q.X.edges(b)
            lo, hi = np.minimum(ty[i], ty[j]), np.maximum(ty[i], ty[j])
            big = size >= 8
            out.append((st / 1000 - 700, Q.o2(p, b, ctx), len(np.unique(h)), repeats(size, h), size.max(),
                        sum(int(((lo == x) & (hi == y)).sum()) for x, y in ci["pairs"]), big.sum()))
    return job, np.array(out)


NAMES = ("size", "kinds", "repeats", "largest", "stored", "n_big")


def segment_blocks(a, col, seg):
    t = a[:, 0]
    lo = 3000 + (seg - 1) * 10_000
    assert ((t > lo) & (t <= lo + 10_000)).sum() == SEG_STEPS // SNAP, "snapshots missing"
    return np.array([np.nanmean(a[(t > lo + 1000 * k) & (t <= lo + 1000 * (k + 1)), 1 + col]) for k in range(10)])


def cmd_analyze(jobs):
    import exp013 as M
    worlds = [(c, s, a) for (c, s) in SOURCE for a in ARMS]
    segs = [g for g in SEGMENTS if all(done(*w, g) for w in worlds)]
    with cf.ProcessPoolExecutor(jobs) as ex:
        data = dict(ex.map(measure, worlds))
    res = {"created": now(), "git": git(), "segments": segs, "worlds": {}, "tests": {}}
    for w, a in data.items():
        r = res["worlds"]["c{}-s{}-{}".format(*w)] = {}
        for k, nm in enumerate(NAMES):
            bl = {g: segment_blocks(a, k, g) for g in segs}
            r[nm] = {f"p{g}": round(float(np.nanmean(v)), 5) for g, v in bl.items()}
            if len(segs) == 3:
                x, y = M.ar1_sample(bl[3]), M.ar1_sample(bl[2])
                se = float(np.hypot(x["se"], y["se"]))
                r[nm].update(growth=float(x["mean"] / y["mean"] - 1), z=float((x["mean"] - y["mean"]) / se) if se else 0.0)
        print(w, {nm: r[nm] for nm in NAMES})
    if len(segs) == 3:
        for c in (1007, 1095):
            for nm in ("size", "kinds", "repeats"):
                g = {a: [res["worlds"][f"c{c}-s{s}-{a}"][nm] for s in (1, 2)] for a in ARMS}
                grows = all(q["growth"] >= GROW and q["z"] >= Z_MIN for q in g["lit"])
                if nm == "repeats":
                    grows = grows and all(q["p3"] >= REPEAT_FLOOR for q in g["lit"])
                ahead = min(q["growth"] for q in g["lit"]) >= max(q["growth"] for q in g["dark"]) + AHEAD
                res["tests"][f"{c} {nm}"] = {"lit_grows": grows, "ahead_of_dark": bool(ahead), "row2": bool(grows and ahead)}
        t = res["tests"].values()
        res["row"] = 2 if any(q["row2"] for q in t) else 3 if any(q["lit_grows"] for q in t) else 4
        print(json.dumps(res["tests"], indent=1), "\nrow", res["row"])
    np.savez_compressed(RUNS / "exp-021-series.npz", **{"c{}_s{}_{}".format(*w): a for w, a in data.items()})
    (EXP_DIR / "result.json").write_text(json.dumps(res, indent=1, default=float))
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("build", "smoke", "run", "status", "analyze"))
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    f = globals()["cmd_" + a.cmd]
    sys.exit(0 if (f(a.jobs) if a.cmd in ("run", "analyze") else f()) else 1)
