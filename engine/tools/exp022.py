"""exp-022: breadth. 120 drawn chemistries under v0.6, lit; those that repeat large molecules also dark
(lab/experiments/exp-022-breadth/README.md).

Same start states, laws and "dark" as exp-019/021. GPU parts need the sandbox off.
  $PY engine/tools/exp022.py build | smoke | run [--jobs 4] | status | analyze [--jobs 4]
  $PY engine/tools/exp022.py run|analyze --confirm 1012,1069      new run seed, 3000 τ, both arms
"""
import argparse
import concurrent.futures as cf
import json
import shutil
import subprocess
import sys

import numpy as np

import exp021 as P

REPO, RUNS = P.REPO, P.RUNS
EXP_DIR, STARTS, SMOKE = REPO / "lab/experiments/exp-022-breadth", RUNS / "exp-022-starts", RUNS / "exp-022-smoke"
CHEMS, ARMS = tuple(range(1001, 1121)), ("lit", "dark")
START, OBS, SNAP = 700_000, 10_000, 25_000                                  # steps; 1 τ = 1000 steps
LENGTH, WINDOW = {1: 1500, 2: 3000}, {1: 800, 2: 1500}                      # τ: screen (seed 1), confirmation (seed 2)
LEAST, N_MIN, RATIO, FLOOR, Z_MIN = 8, 30, 2.0, 0.005, 5.0                   # preregistered thresholds


def rid(c, arm, s):
    return f"exp-022-c{c}-{arm}-s{s}"


def start_dir(c, arm, s):
    return STARTS / f"c{c}-{arm}-s{s}"


# --------------------------------------------------------------------------------------------------------- start states
def build(c, s):
    """exp-019's F9 start state (exp-003 final state, v0.6 laws on), for the run seed s; and its dark twin."""
    import exp019 as T
    T.EXPORTS, T.EXP_ID = STARTS / "parts", "exp-022"
    T.EXPORTS.mkdir(parents=True, exist_ok=True)
    T.build_one("F9", c)
    for arm in ARMS:
        d = start_dir(c, arm, s)
        shutil.rmtree(d, ignore_errors=True)
        shutil.copytree(T.export_dir("F9", c), d)
        m = P.meta(d)
        m["run_seed"] = s
        if arm == "dark":
            m["class_t"] = [1.0] * len(m["class_t"])
            m["vents"] = [[*v[:3], 1.0] for v in m["vents"]]
            m["vents_cfg"] = [{**v, "T": 1.0} for v in m["vents_cfg"]]
            m["physics"]["T_L"] = m["physics_overrides"]["T_L"] = 1.0
        m.update(experiment="exp-022", condition=f"{arm}: v0.6")
        (d / "meta.json").write_text(json.dumps(m, indent=1))
    for f in T.EXPORTS.glob(f"*-c{c}"):
        shutil.rmtree(f)
    return check_start(c, s)


def check_start(c, s):
    er, ms = [], [P.meta(start_dir(c, a, s)) for a in ARMS]
    for a, m in zip(ARMS, ms):
        if not (m["step"] == START and m["run_seed"] == s and m["chem_seed"] == c and m["n"] == 10_000 and m["law_light"]
                and m["law_kinetic_lock"] and m["kinetic_lock_arm"] == "F" and m["law_excitation"] and m["physics"]["G1"] == 9):
            er.append(f"{a}: laws or labels")
        want = (3.0, 3.0) if a == "lit" else (1.0, 1.0)
        if (m["physics"]["T_L"], max(m["class_t"])) != want or any(v["T"] != want[1] for v in m["vents_cfg"]):
            er.append(f"{a}: sources")
    differ = {k for k in ms[0] if ms[0][k] != ms[1].get(k)} - {"class_t", "vents", "vents_cfg", "physics", "physics_overrides", "condition"}
    if differ or {k for k in ms[0]["physics"] if ms[0]["physics"][k] != ms[1]["physics"][k]} != {"T_L"}:
        er.append(f"lit and dark differ in more than the sources: {differ}")
    src = RUNS / f"exp-003-c{c}-D/final_state"
    for a in ARMS:
        if any((start_dir(c, a, s) / f).read_bytes() != (src / f).read_bytes() for f in ("pos.f64", "types.i32", "bonds.i32")):
            er.append(f"{a}: not the exp-003 state")
    return er


def cmd_build(chems, s):
    bad = {}
    for c in chems:
        if er := build(c, s):
            bad[c] = er
    print(len(chems), "chemistries built, seed", s, "| errors:", bad or "none")
    return not bad


# --------------------------------------------------------------------------------------------------------------- runs
def launch(state, out, run_id, steps, snap=SNAP):
    out.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(out / run_id, ignore_errors=True)
    cmd = ["caffeinate", "-i", str(P.BIN), "run", "--state", str(state), "--steps", str(steps), "--n-obs", str(OBS),
           "--run-id", run_id, "--experiment", "exp-022", "--out", str(out), "--snapshot-every", str(snap)]
    logs = RUNS / "exp-022-logs"
    logs.mkdir(exist_ok=True)
    with open(logs / f"{run_id}.log", "w") as lf:
        return subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode


def done(c, arm, s):
    return (RUNS / rid(c, arm, s) / "exp022-ok.json").exists()


def one(job):
    c, arm, s = job
    d, st, steps = RUNS / rid(*job), start_dir(*job), LENGTH[s] * 1000
    rc = launch(st, RUNS, d.name, steps)
    er = [f"engine exit {rc}"] if rc else P.check(d, st, steps)
    if not er:
        (d / "exp022-ok.json").write_text(json.dumps({"finished": P.now(), "git": P.git()}))
    print(P.now(), d.name, er or "ok", flush=True)
    return not er


def cmd_run(chems, s, jobs):
    """Screen: every chemistry lit, then dark for those whose lit world passes the lit part of the rule. Confirmation: both
    arms of every chemistry. A failure stops the rest."""
    if not json.loads((SMOKE / "smoke.json").read_text())["pass"]:
        raise SystemExit("smoke has not passed")
    if s == 2:
        return batch([(c, a, s) for c in chems for a in ARMS], jobs)
    return batch([(c, "lit", s) for c in chems], jobs) and batch([(c, "dark", s) for c in repeaters(chems, s, jobs)], jobs)


def repeaters(chems, s, jobs):
    with cf.ProcessPoolExecutor(jobs) as ex:
        data = dict(ex.map(measure, [(c, "lit", s) for c in chems]))
    out = [c for c in chems if lit_passes(data[c, "lit", s])]
    print(P.now(), len(out), "of", len(chems), "lit worlds repeat enough to need a dark twin:", out, flush=True)
    return out


def batch(runs, jobs):
    todo, failed = [j for j in runs if not done(*j)], []
    print(P.now(), len(todo), "runs, git", P.git(), flush=True)

    def go(j):
        if not failed and not one(j):
            failed.append(j)
    with cf.ThreadPoolExecutor(jobs) as ex:
        list(ex.map(go, todo))
    print(P.now(), "failed" if failed else "batch ok", failed, flush=True)
    return not failed


def cmd_status(chems, s):
    print("runs ok:", {a: sum(done(c, a, s) for c in chems) for a in ARMS}, "of", len(chems), "chemistries")
    for f in sorted(RUNS.glob("exp-022-c*-s?/progress.json")):
        p = json.loads(f.read_text())
        if p["status"] != "done":
            print(f"{f.parent.name:26s} {p['status']}  {(p['step'] - START) / (LENGTH[int(f.parent.name[-1])] * 1000):6.1%}  {p['steps_per_sec']} steps/s")
    return True


def cmd_smoke(chems):
    """25 τ of four worlds side by side: checks, one repeat bit for bit, speed."""
    jobs = [(c, a) for c in chems[:2] for a in ARMS]
    with cf.ThreadPoolExecutor(4) as ex:
        rc = list(ex.map(lambda j: launch(start_dir(*j, 1), SMOKE, f"c{j[0]}-{j[1]}", 25_000), jobs))
    rc.append(launch(start_dir(*jobs[0], 1), SMOKE, "again", 25_000))
    errs = {f"c{c}-{a}": P.check(SMOKE / f"c{c}-{a}", start_dir(c, a, 1), 25_000) for c, a in jobs}
    sps = {k: json.loads((SMOKE / k / "progress.json").read_text())["steps_per_sec"] for k in errs}
    q = {"exit": rc, "errors": errs, "repeats_exactly": P.sha(SMOKE / f"c{jobs[0][0]}-{jobs[0][1]}/final_state") == P.sha(SMOKE / "again/final_state"),
         "steps_per_sec": sps, "hours_lit_screen": round(120 * LENGTH[1] * 1000 / sum(sps.values()) / 3600, 1), "git": P.git()}
    q["pass"] = not any(rc) and not any(errs.values()) and q["repeats_exactly"]
    (SMOKE / "smoke.json").write_text(json.dumps(q, indent=1))
    print(json.dumps(q, indent=1))
    return q["pass"]


# ----------------------------------------------------------------------------------------------------------- analysis
def measure(job):
    """Whole world, last WINDOW τ of a run, every 25 τ: repeats, molecules >= 8 atoms, those with a twin, largest kind count, size, kinds."""
    c, arm, s = job
    d = RUNS / rid(*job)
    ty, out = np.fromfile(d / "final_state/types.i32", "<i4"), []
    bonds = np.fromfile(d / "final_state/bonds.i32", "<i4").reshape(len(ty), -1)
    for st in range(START + (LENGTH[s] - WINDOW[s]) * 1000 + SNAP, START + LENGTH[s] * 1000 + 1, SNAP):
        b = load_bonds(d, st, bonds.shape)
        size, h = P.molecules(None, b, ty)
        k = np.unique(h[size >= LEAST], return_counts=True)[1]
        out.append((np.nan_to_num(P.repeats(size, h, LEAST)), k.sum(), k[k > 1].sum(), k.max() if len(k) else 0,
                    (size ** 2).sum() / size.sum(), len(np.unique(h))))
    assert len(out) == WINDOW[s] * 1000 // SNAP, "snapshots missing"
    return job, np.array(out, float)


def load_bonds(d, st, shape):
    import swap_null as Q
    global _ctx
    if globals().get("_ctx") is None or _ctx[0] != d:
        _ctx = (d, Q.X.Z.RunCtx(d))
    return _ctx[1].load(st)[1].reshape(shape)


NAMES = ("repeats", "large", "with_twin", "top_kind", "size", "kinds")


def lit_passes(L):
    return bool(L[:, 0].mean() >= FLOOR and L[:, 1].mean() >= N_MIN)


def judge(L, D):
    """L, D: (snapshots, names) of the lit and the dark world. Four snapshots (100 τ) make a block."""
    bl = lambda a: a.reshape(-1, 4, a.shape[1]).mean(1)
    l, d = bl(L), bl(D)
    se = np.sqrt(l.var(0, ddof=1) / len(l) + d.var(0, ddof=1) / len(d))
    m, w = dict(zip(NAMES, l.mean(0))), dict(zip(NAMES, d.mean(0)))
    r = {"lit": m, "dark": w, "ratio": m["repeats"] / w["repeats"] if w["repeats"] else float("inf") if m["repeats"] else 1.0,
         "z": float((m["repeats"] - w["repeats"]) / se[0]) if se[0] else 0.0}
    half = len(L) // 2
    r["drift"] = {a: float(q[half:, 0].mean() / q[:half, 0].mean() - 1) if q[:half, 0].any() else 0.0 for a, q in (("lit", L), ("dark", D))}
    r["candidate"] = bool(lit_passes(L) and r["ratio"] >= RATIO and r["z"] >= Z_MIN
                          and m["with_twin"] > w["with_twin"])
    return r


def cmd_analyze(chems, s, jobs):
    todo = [(c, a, s) for a in ARMS for c in chems if done(c, a, s)]
    with cf.ProcessPoolExecutor(jobs) as ex:
        data = dict(ex.map(measure, todo))
    lit = {str(c): dict(zip(NAMES, a.mean(0))) for (c, arm, _), a in data.items() if arm == "lit"}
    res = {str(c): judge(data[c, "lit", s], data[c, "dark", s]) for c in chems if (c, "dark", s) in data}
    print(len(lit), "lit worlds,", len(res), "with a dark twin, seed", s)
    print("chem   repeats lit    dark   ratio      z  large lit/dark  with twin lit/dark  top lit/dark  drift lit/dark")
    for c, r in sorted(res.items(), key=lambda q: -q[1]["lit"]["repeats"] + q[1]["dark"]["repeats"]):
        l, d = r["lit"], r["dark"]
        print(f"{c}  {l['repeats']:9.4f} {d['repeats']:9.4f} {r['ratio']:7.2f} {r['z']:6.1f}   {l['large']:5.0f} {d['large']:5.0f}      {l['with_twin']:5.0f}"
              f" {d['with_twin']:5.0f}        {l['top_kind']:4.0f} {d['top_kind']:4.0f}   {r['drift']['lit']:+6.0%} {r['drift']['dark']:+6.0%}  {'CANDIDATE' if r['candidate'] else ''}")
    print("candidates:", [c for c, r in res.items() if r["candidate"]])
    (EXP_DIR / f"result-s{s}.json").write_text(json.dumps({"created": P.now(), "git": P.git(), "lit": lit, "pairs": res}, indent=1, default=float))
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("build", "smoke", "run", "status", "analyze"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--confirm", help="chemistries for the confirmation run (seed 2, 3000 τ)")
    a = ap.parse_args()
    ch, sd = (tuple(int(x) for x in a.confirm.split(",")), 2) if a.confirm else (CHEMS, 1)
    ok = {"build": lambda: cmd_build(ch, sd), "smoke": lambda: cmd_smoke(ch), "run": lambda: cmd_run(ch, sd, a.jobs),
          "status": lambda: cmd_status(ch, sd), "analyze": lambda: cmd_analyze(ch, sd, a.jobs)}[a.cmd]()
    sys.exit(0 if ok else 1)
