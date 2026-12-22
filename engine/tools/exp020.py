"""exp-020: chemistry 1095 with four times the atoms (lab/experiments/exp-020-larger-world/README.md).

The exp-019 start state of each arm is repeated 2 x 2 (N = 4e4, L = 316.23, 16 vents). Runs, checks and statistics are
exp-019's; organisation beyond composition is decided by exp-019's swap null (A2). GPU parts need the sandbox off.

  $PY engine/tools/exp020.py build | smoke | run --set seed1|seed2 [--jobs 2] | status | analyze
"""
import argparse
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lab/experiments/exp-019-free-partners")]
import exp019 as T  # noqa: E402
import swap_null as Q  # noqa: E402

E, M, W, X, Z = T.E, T.M, T.W, T.X, T.Z
EXP_ID, CHEM, COPIES, ARMS = "exp-020", 1095, 2, T.ARMS
EXP_DIR = T.REPO / "lab/experiments/exp-020-larger-world"
EXPORTS, LOG_ROOT = T.RUNS / "exp-020-exports", T.RUNS / "exp-020-logs"
STATUS, SMOKE_DIR, SIDECAR = T.RUNS / "exp-020-runner.json", T.RUNS / "exp-020-smoke", "exp020-run.json"
DEFINITIONS, SMOKE_TAU = T.DEFINITIONS, 10
SIZE_KEYS = ("N", "L", "density", "vents", "type_counts", "steps", "run_seed", "reactions")


def arm_run(arm, seed=1):
    return {**T.arm_run(arm, CHEM, seed), "state": str(EXPORTS / f"{arm}-c{CHEM}"), "set": f"seed{seed}",
            "id": f"{EXP_ID}-c{CHEM}-{arm}" + ("s2" if seed == 2 else "")}


# ------------------------------------------------------------------------------------------------ start states
def read_state(d):
    m = json.loads((d / "meta.json").read_text())
    n = m["n"]
    return m, (np.fromfile(d / "pos.f64", "<f8").reshape(n, 2), np.fromfile(d / "bonds.i32", "<i4").reshape(n, -1),
               np.fromfile(d / "types.i32", "<i4"), np.fromfile(d / "e.i8", "i1"))


def tile(arm):
    src, dst = T.export_dir(arm, CHEM), EXPORTS / f"{arm}-c{CHEM}"
    m, (pos, bonds, types, e) = read_state(src)
    L, n, k = m["l"], m["n"], COPIES ** 2
    at = [(x, y) for y in range(COPIES) for x in range(COPIES)]
    dst.mkdir(parents=True, exist_ok=True)
    q = np.concatenate([pos + np.array(s) * L for s in at]).astype("<f4")          # the engine wants exact f32 values
    q[q >= np.float32(L * COPIES)] = 0
    q.astype("<f8").tofile(dst / "pos.f64")
    np.concatenate([np.where(bonds >= 0, bonds + c * n, -1) for c in range(k)]).astype("<i4").tofile(dst / "bonds.i32")
    np.tile(types, k).astype("<i4").tofile(dst / "types.i32")
    np.tile(e, k).astype("i1").tofile(dst / "e.i8")
    (dst / "events.json").write_bytes((src / "events.json").read_bytes())
    vc = [{**v, "x": v["x"] + s[0] * L, "y": v["y"] + s[1] * L} for s in at for v in m["vents_cfg"]]
    ob = {q: (v * k if q in ("n_bonds", "n_molecules", "n_free_atoms") else v) for q, v in m["observables"].items()}
    m.update(n=n * k, l=L * COPIES, type_counts=[c * k for c in m["type_counts"]], vents_cfg=vc,
             vents=[[v["x"], v["y"], v["R"], v["T"]] for v in vc], vent_class=m["vent_class"] * k, observables=ob,
             n_excited=m.get("n_excited", 0) * k, experiment=EXP_ID, source_state=str(src))
    (dst / "meta.json").write_text(json.dumps(m, indent=1))


def check_tile(arm):
    """The tiled state against its source: every bond is a source bond of the same length, vents and counts match."""
    (m, (p, b, ty, e)), (m0, (p0, b0, t0, e0)) = (read_state(d) for d in (EXPORTS / f"{arm}-c{CHEM}",
                                                                         T.export_dir(arm, CHEM)))
    L, errs = m["l"], []
    bond = lambda pos, i, j, l: np.sqrt((((pos[i] - pos[j]) - l * np.round((pos[i] - pos[j]) / l)) ** 2).sum(1))  # noqa: E731
    i, j = T.edges(b.astype(np.int64))
    i0, j0 = T.edges(b0.astype(np.int64))
    # a bond across the old edge must be re-tied to the neighbouring copy: its length then stays the same
    if len(i) != 4 * len(i0) or abs(np.sort(bond(p, i, j, L))[::4] - np.sort(bond(p0, i0, j0, m0["l"]))).max() > 1e-4:       # f32 rounding of the shifted copies
        errs.append(f"bond lengths differ (longest {bond(p, i, j, L).max():.2f})")
    if not (np.array_equal(ty, np.tile(t0, 4)) and np.array_equal(e, np.tile(e0, 4)) and (p >= 0).all() and (p < L).all()):
        errs.append("types, excitation or positions")
    if np.float32(L) != L or len(m["vents"]) != 16 or m["type_counts"] != np.bincount(ty).tolist():
        errs.append("L, vents or counts")
    return errs


def retie(arm):
    """Copies were cut at the old box edge: tie every bond that crosses it to the partner in the neighbouring copy."""
    d = EXPORTS / f"{arm}-c{CHEM}"
    m, (p, b, _, _) = read_state(d)
    n, L = m["n"] // COPIES ** 2, m["l"] / COPIES
    a, s = np.nonzero(b >= 0)
    j0, c = b[a, s] % n, a // n
    img = -np.round((p[j0] - p[a % n]) / L).astype(int)         # the source partner's image, in old boxes
    cx, cy = (c % COPIES + img[:, 0]) % COPIES, (c // COPIES + img[:, 1]) % COPIES
    b[a, s] = (cy * COPIES + cx) * n + j0
    top = np.iinfo(b.dtype).max                                 # §2.3: partners ascending, empty slots last
    b = np.sort(np.where(b < 0, top, b), 1)
    b = np.where(b == top, -1, b)
    b.astype("<i4").tofile(d / "bonds.i32")


def cmd_build():
    ok = True
    for arm in ARMS:
        tile(arm)
        retie(arm)
        errs = check_tile(arm)
        m, (_, b, _, _) = read_state(EXPORTS / f"{arm}-c{CHEM}")
        i, k = np.nonzero(b >= 0)
        if not all(i[q] in b[b[i[q], k[q]]] for q in range(len(i))):
            errs.append("bond table not symmetric")
        if (b >= 0).sum() != 2 * m["observables"]["n_bonds"]:
            errs.append("number of bonds")
        ok &= not errs
        print(f"{arm}: N {m['n']} L {m['l']:.2f} vents {len(m['vents'])} {errs or 'ok'}")
    return ok


# ------------------------------------------------------------------------------------------------ runs
def engine_cmd(r, **kw):
    cmd = T.engine_cmd(r, **kw)
    cmd[cmd.index("--experiment") + 1] = EXP_ID
    return cmd


def is_done(r, root=None):
    with T.patched(T, SIDECAR=SIDECAR):
        return T.is_done(r, root)


def check_config(r, rdir):
    """The same run as exp-019's (arm, chemistry) in everything but size; size, seed and start as asked."""
    cfg, ref = (T.T18.load_cfg(d) for d in (rdir, T.RUNS / T.arm_run(r["arm"], CHEM)["id"]))
    m = json.loads((pathlib.Path(r["state"]) / "meta.json").read_text())
    want = {"N": m["n"], "L": m["l"], "run_seed": r["seed"], "steps": r["steps"], "start_step": r["start_step"],
            "spec_version": T.SPEC, "type_counts": m["type_counts"]}
    errs = [f"{k} {cfg.get(k)} (want {v})" for k, v in want.items() if cfg.get(k) != v]
    if [(v["x"], v["y"], v["R"], v["T"]) for v in cfg["vents"]] != [tuple(v) for v in m["vents"]]:
        errs.append("vents")
    a, b = ({k: v for k, v in c["reactions"].items() if k not in ("grid_cells_per_axis", "cell_side")} for c in (cfg, ref))
    if a != b:
        errs.append("reactions differ")
    for c in (cfg, ref):
        if c["rxn_hist"].pop("nvents") != len(c["vents"]):
            errs.append("rxn_hist vents")
    return errs + T.T18.config_diff(cfg, ref, SIZE_KEYS)["errors"]


def cmd_smoke():
    """10 τ of F9 twice, side by side as in the real batch: ledger, determinism, config, bookkeeping, speed."""
    r = arm_run("F9")
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    ids = ["F9", "F9-dup"]
    wall = E.run_batch([(r, i) for i in ids], SMOKE_DIR, SMOKE_TAU * 1000, hist_every=M.HIST_EVERY,
                       snap_every=E.tstep(M.SNAP_TAU), cmd=engine_cmd)
    d, dup = (SMOKE_DIR / i for i in ids)
    led = T.ledger19(E.ledger15(d, r["state"]))
    q = {"ledger_ok": led["ok"], "closure": led["strict"], "determinism_ok": Z.final_hashes(d) == Z.final_hashes(dup),
         "config_errors": check_config({**r, "steps": SMOKE_TAU * 1000}, d),
         "bookkeeping_ok": T.bookkeeping(d, r["state"], T.ci19(CHEM), T.START_STEP)["ok"],
         "steps_per_sec_each": [Z.engine_sps(x) for x in (d, dup)], "wall_s": round(wall, 1), "git_commit": X.git_commit()}
    q["hours_all_four_runs"] = round(4 * 3e6 / float(np.sum(q["steps_per_sec_each"])) / 3600, 2)
    q["pass"] = bool(q["ledger_ok"] and q["determinism_ok"] and not q["config_errors"] and q["bookkeeping_ok"])
    (SMOKE_DIR / "smoke.json").write_text(json.dumps(M.strip(q), indent=1, default=float))
    print(json.dumps(M.strip(q), indent=1, default=float))
    return q["pass"]


def cmd_run(which, jobs):
    if not json.loads((SMOKE_DIR / "smoke.json").read_text())["pass"]:
        raise SystemExit("smoke has not passed")
    runs = [arm_run(a, int(which[-1])) for a in ARMS]
    log = Z.Logger(T.RUNS / f"{EXP_ID}-{which}.stdout")
    log(f"[{X.now_iso()}] {EXP_ID} run --set {which} --jobs {jobs}, git {X.git_commit()}")
    return T.run_jobs(runs, jobs, log, which, tool=sys.modules[__name__])


def cmd_status():
    for s in (1, 2):
        for a in ARMS:
            r = arm_run(a, s)
            try:
                p = json.loads((T.RUNS / r["id"] / "progress.json").read_text())
                print(r["id"], "DONE" if is_done(r) else "    ", p.get("step"), "/", p.get("total_steps"), p.get("steps_per_sec"))
            except FileNotFoundError:
                print(r["id"], "missing")


# ------------------------------------------------------------------------------------------------ analysis
def copies_in_common(rdir, tau=1500):
    """Share of copy 0's bonds that the other copies also have (same source atoms) at `tau`."""
    b = Z.RunCtx(rdir).load(T.START_STEP + E.tstep(tau))[1]
    i, j = T.edges(b)
    n = len(b) // COPIES ** 2
    sets = [set(zip(*(np.minimum(x, y).tolist(), np.maximum(x, y).tolist()))) for c in range(COPIES ** 2)
            for x, y in [(i[i // n == c] % n, j[i // n == c] % n)]]
    return float(np.mean([len(sets[0] & s) / len(sets[0]) for s in sets[1:]]))


def cmd_analyze():
    ci, out = T.ci19(CHEM), {}
    for s in (1, 2):
        rs = {a: arm_run(a, s) for a in ARMS}
        if not all(is_done(r) for r in rs.values()):
            print(f"seed {s}: not done")
            continue
        with T.patched(T, check_config=lambda r, d: check_config(r, d)):
            v = T.analyse({a: r["id"] for a, r in rs.items()}, ci,
                          {a: T.summarise_run({"run": r, "ci": ci, "tp": T.TP_MAIN, "rdir": str(T.RUNS / r["id"])})
                           for a, r in rs.items()}, T.TP_MAIN)
        T.print_line(f"{EXP_ID} s{s}", v)
        null = Q.main(CHEM, f"{EXP_ID}-c{CHEM}", "s2" if s == 2 else "")
        out[f"seed{s}"] = {"check_ok": v["check_ok"], "tests": T.tests_for(v), "swap_null": null,
                           "bonds_in_common_at_1500": {a: copies_in_common(T.RUNS / r["id"]) for a, r in rs.items()}, "run": v}
    out = {"id": EXP_ID, "created": X.now_iso(), "analysis_git_commit": X.git_commit(), **out}
    (EXP_DIR / "result.json").write_text(json.dumps(M.strip(out), indent=1, default=float))
    for s in ("seed1", "seed2"):
        if s in out:
            print(s, "checks", out[s]["check_ok"], "| in common", out[s]["bonds_in_common_at_1500"], "| prereg tests firing",
                  [k for k, t in out[s]["tests"].items() if t["fires"]])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["build", "smoke", "run", "status", "analyze"])
    ap.add_argument("--set", choices=["seed1", "seed2"], default="seed1")
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    r = {"build": cmd_build, "smoke": cmd_smoke, "status": cmd_status, "analyze": cmd_analyze,
         "run": lambda: cmd_run(a.set, a.jobs)}[a.cmd]()
    sys.exit(1 if r is False else 0)
