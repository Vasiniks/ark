"""exp-012a "can kinetic stability alone carry the drive beyond the vents?" on the GPU engine, as preregistered in
lab/experiments/exp-012a-carrier-constants/README.md (spec v0.2.3 laws, §9 constants G0, G0s, κ0 overridden per arm).

    PY=python3            # or oracle/.venv/bin/python
    $PY engine/tools/exp012a.py precheck [--out DIR]          # GPU: README "Preconditions" (override path)
    $PY engine/tools/exp012a.py selftest [--quick]            # synthetic known-answer tests (no GPU)
    $PY engine/tools/exp012a.py run --set pilot|main|a6|extension|stage2 [--arm A8|B8|A6 ...] [--jobs 4]
                                    [--window-tau 300] [--burnin-tau 200]            # GPU, resumable
    $PY engine/tools/exp012a.py status
    $PY engine/tools/exp012a.py analyze [--pilot] [--arm X ...] [--out DIR]          # result.json + media/

GPU commands (precheck, run) need the Metal device: outside the Claude Code sandbox, under `caffeinate -i`.

Reuse: everything that defines the measurement is imported from exp010b.py unchanged (README "Measurements": "identical
to exp-010b"): the event histogram reader (load_run), the nominal-heat observable and E baseline (chem_arrays,
chem_stats), the K0 model and fit (model_matrix, fit_ell), ℓ_S / ℓ_L (thresholds), the block and chemistry bootstraps,
the stratum-weighted median and G1 (Analysis), the pilot source z (pilot_sources), the long-run check (long_check) and
the chemistry selection and weights (selection). This file adds only the README's three differences (window after a
burn-in; per-arm statistics with seed 10103 + arm index; descriptive comparison against exp-010b), the arm exports,
the qualification rule and the Outcome → action rows 1–5.

READ-ONLY on runs/exp-003-*: their final_state/ directories are only read. Each run starts from a COPY in
runs/exp-012a-exports/<arm>-c<s>-<cond>/ whose meta.json carries the arm's constants (README "Setup", "Arms"):
  physics.G0, physics.G0s, physics.kappa0  ← the arm's values (the engine reads G0, G0s: sim.rs:478–479)
  lam[c][a][b]                             ← base lam × κ0/3 (§3.4: λ = κ0·max(0, cos(ψ_c − φ_a − φ_b))^8; the engine
                                             uploads this table as is, sim.rs:555; it never reads κ0 itself)
  physics_overrides                        ← {G0, G0s, kappa0} (recorded by the engine in config.json)
Runs (README "Setup"; Philox counters continue at step 700 000, run seed 1):
  D   exports of runs/exp-003-c<s>-D/final_state, T_v = 3: burn-in (200 τ) + window (300 τ) → runs/exp-012a-<arm>-c<s>-D
  E   exports of runs/exp-003-c<s>-E/final_state, T_v = 1: window only (no burn-in)     → runs/exp-012a-<arm>-c<s>-E
      (E's length equals D's window: the block bootstrap resamples D and E time blocks jointly, exp010b.per_chem)
  Stage 2 (rows 2/3): 1109, 1015 D and E, 4300 τ from the exp-003 states → runs/exp-012a-<arm>-long-c<s>-{D,E}
Each completed run gets a sidecar exp012a-run.json (arm, constants, burn-in, window); the analysis reads the window
from it, so a stopping-rule change (--window-tau / --burnin-tau) reruns the affected runs and is analysed correctly.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp010b as X  # noqa: E402  (the predecessor's measurement, reused unchanged)

REPO, RUNS, BIN = X.REPO, X.RUNS, X.BIN
EXP_DIR = REPO / "lab" / "experiments" / "exp-012a-carrier-constants"
EXP010B_RESULT = X.EXP_DIR / "result.json"
EXPORTS = RUNS / "exp-012a-exports"
LOG_ROOT = RUNS / "exp-012a-logs"
STATUS = RUNS / "exp-012a-runner.json"
SIDECAR = "exp012a-run.json"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ---- preregistered constants (README "Setup", "Outcome → action", "Pass / fail thresholds")
BASE = {"G0": 4.0, "G0s": 3.0, "kappa0": 3.0}                  # exp-003 / exp-010b physics (spec v0.2.3 §9)
ARMS = {"A8": {"G0": 8.0, "G0s": 7.0, "kappa0": 7.0},           # catalysed floor G0 − κ0 = 1
        "B8": {"G0": 8.0, "G0s": 7.0, "kappa0": 3.0},           # barrier only; floor 5
        "A6": {"G0": 6.0, "G0s": 5.0, "kappa0": 5.0}}           # row 2 only
MAIN_ARMS = ("A8", "B8")
# bootstrap seed = 10103 + arm index; the index is the arm's row in the README Setup "Arms" table, where base
# (exp-010b, seed 10103 itself) is row 0
ARM_INDEX = {"A8": 1, "B8": 2, "A6": 3}
START_STEP = X.START_STEP            # 700 000: exp-003 final states
BURNIN_TAU = 200                     # D burn-in (README "Starting states"); 400 if a pilot source is negative
WINDOW_TAU = 300                     # D window and E length; 600 / 1200 by the stopping rule
BLOCK_TAU = X.HIST_EVERY // 1000     # 25 τ blocks
DETECT_FRAC = 9 / 12                 # eligible: source detected (z ≥ 3) in ≥ 9 of 12 (≥ 18 of 24 on the extension)
MIN_MEDIAN_S = 2.5                   # kT/τ: ¼ of exp-010b's 9.9
TIE_TOL = 0.1                        # σ: best-arm tie-break (README "Tie-break")
PILOT_Z_600, PILOT_Z_1200, PILOT_Z_NEG = 5.0, 2.5, -3.0
STAGE2_STEPS = X.LONG_STEPS          # 4300 τ continuation, to 5000 τ in total
STAGE2_EARLY = (900.0, 1900.0)       # skips a 200 τ burn-in under the new constants
STAGE2_LATE = (4000.0, 5000.0)
STAGE2_NBLOCKS = 10                  # 10 blocks of 100 τ per window
STAGE2_Z = 3.0
STAGE2_FLOORS = {"mean_size": 0.25, "n_distinct": 1.0, "largest_molecule": 2.0}   # |Δ_late − Δ_early| floors

ACTIONS = {
    1: "G1 fails in an arm: fix the pipeline once and re-analyse (Deviations). If it can't be fixed, that arm does "
       "not qualify (see provisional_if_unfixable).",
    2: "A8 qualifies: run A6 on the 12 chemistries. Adopt A6 if it qualifies, else A8. ADR-0021(a) → spec v0.2.4 after "
       "an Ember review. Then run Stage 2 under the adopted constants.",
    3: "A8 does not, B8 qualifies: adopt B8 (barrier only; catalysed floor 4). ADR-0021(a), variant B → spec v0.2.4 "
       "after an Ember review. Then run Stage 2.",
    4: "No arm qualifies and no arm is ambiguous: ADR-0021 option (a) is rejected; option (b), the excited-state law, is "
       "shown to be needed. Write its ADR with the ℓ ratios of A8 and B8 against base as design input, then a Track A "
       "existence proof.",
    5: "The best non-qualifying arm is ambiguous: run the extension (exp-010b's 12 extension chemistries) for that arm, "
       "then apply the same rule to all 24. Still ambiguous → row 4.",
}


# ============================================================================ exports (README "Arms")
def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def make_export(src, dst, consts, arm=None):
    """Copy an exp-003 final state (read only) to `dst` with the arm's §9 constants: physics G0, G0s, kappa0, the λ
    table rescaled by κ0/3 (§3.4 is linear in κ0), and physics_overrides recording the three values."""
    src, dst = pathlib.Path(src), pathlib.Path(dst)
    if "exp-003" in dst.parts[-1] or src.resolve() == dst.resolve() or src.resolve() in dst.resolve().parents:
        raise SystemExit(f"refusing to write into the source state {src}")
    meta = json.loads((src / "meta.json").read_text())
    ph = meta["physics"]
    for k, v in BASE.items():
        if float(ph[k]) != v:
            raise SystemExit(f"{src}: physics {k} = {ph[k]}, expected the base value {v}")
    lam = np.array(meta["lam"], dtype=np.float64)
    scale = consts["kappa0"] / BASE["kappa0"]
    meta["lam"] = (lam * scale).tolist()
    for k in ("G0", "G0s", "kappa0"):
        ph[k] = float(consts[k])
    meta["physics_overrides"] = {**(meta.get("physics_overrides") or {}),
                                 **{k: float(consts[k]) for k in ("G0", "G0s", "kappa0")}}
    meta["exp012a_export"] = {"arm": arm, "source": str(src), "source_meta_sha256": sha(src / "meta.json"),
                              "lam_scale": scale, "spec": "README Setup 'Arms'; spec v0.2.3 §3.4, §9"}
    tmp = dst.with_name(dst.name + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    for f in sorted(src.iterdir()):
        if f.name != "meta.json" and f.is_file():
            shutil.copyfile(f, tmp / f.name)
    (tmp / "meta.json").write_text(json.dumps(meta, indent=1))
    shutil.rmtree(dst, ignore_errors=True)
    tmp.rename(dst)
    return dst


# ============================================================================ runs
def run_id(arm, chem, cond, long=False):
    return f"exp-012a-{arm}-long-c{chem}-{cond}" if long else f"exp-012a-{arm}-c{chem}-{cond}"


def arms_for(which, arms):
    if which == "a6":
        if arms and list(arms) != ["A6"]:
            raise SystemExit("--set a6 runs arm A6 only")
        return ["A6"]
    if which in ("extension", "stage2"):
        if not arms or len(arms) != 1:
            raise SystemExit(f"--set {which} needs exactly one --arm (the arm chosen by the decision)")
        return list(arms)
    return list(arms) if arms else list(MAIN_ARMS)


def plan(which, arms, burnin_tau=BURNIN_TAU, window_tau=WINDOW_TAU):
    """README "Setup" / "Pilot": the runs of one set. D = burn-in + window, E = window (no burn-in)."""
    sel = X.selection()
    runs = []
    for arm in arms_for(which, arms):
        if arm not in ARMS:
            raise SystemExit(f"unknown arm {arm}")
        if which == "stage2":
            for c in X.LONG_SEEDS:
                for cond in ("D", "E"):
                    runs.append({"id": run_id(arm, c, cond, long=True), "arm": arm, "chem": c, "cond": cond,
                                 "set": which, "steps": STAGE2_STEPS, "burnin_steps": 0, "window_steps": STAGE2_STEPS,
                                 "src": str(RUNS / f"exp-003-c{c}-{cond}" / "final_state"),
                                 "state": str(EXPORTS / f"{arm}-long-c{c}-{cond}")})
            continue
        chems = {"pilot": sel["pilot"], "main": sel["main"], "a6": sel["main"], "extension": sel["extension"]}.get(which)
        if chems is None:
            raise SystemExit(f"unknown set {which}")
        for c, _ in chems:
            for cond in ("D", "E"):
                burn = int(burnin_tau * 1000) if cond == "D" else 0
                win = int(window_tau * 1000)
                runs.append({"id": run_id(arm, c, cond), "arm": arm, "chem": c, "cond": cond, "set": which,
                             "steps": burn + win, "burnin_steps": burn, "window_steps": win,
                             "src": str(RUNS / f"exp-003-c{c}-{cond}" / "final_state"),
                             "state": str(EXPORTS / f"{arm}-c{c}-{cond}")})
    return runs


def engine_cmd(r, out=None, steps=None, run_id_=None):
    """exp-010b's observation flags (README "Setup": Observation)."""
    return [str(BIN), "run", "--state", r["state"], "--steps", str(steps or r["steps"]), "--n-obs", str(X.N_OBS),
            "--run-id", run_id_ or r["id"], "--experiment", "exp-012a", "--out", str(out or RUNS),
            "--rxn-hist-width", str(X.HIST_W), "--rxn-hist-bins", str(X.HIST_BINS),
            "--hist-every", str(X.HIST_EVERY), "--profile-every", str(X.PROFILE_EVERY)]


def read_sidecar(rdir):
    p = pathlib.Path(rdir) / SIDECAR
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def config_consts(rdir):
    ph = json.loads((pathlib.Path(rdir) / "config.json").read_text())["physics"]
    return {k: float(ph[k]) for k in ("G0", "G0s", "kappa0")}


def is_done(r, root=None):
    rdir = (root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    return (sc is not None and X.run_done(rdir, START_STEP + r["steps"])
            and all(sc.get(k) == r[k] for k in ("arm", "steps", "burnin_steps", "window_steps"))
            and sc.get("consts") == ARMS[r["arm"]])


def cmd_run(which, arms, jobs, burnin_tau, window_tau):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    if window_tau % BLOCK_TAU or burnin_tau % BLOCK_TAU:
        raise SystemExit(f"window and burn-in must be multiples of {BLOCK_TAU} τ")
    runs = plan(which, arms, burnin_tau, window_tau)
    for r in runs:
        if not (pathlib.Path(r["src"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['src']}")
    logf = RUNS / f"exp-012a-{which}.log"
    lock = threading.Lock()

    def log(msg):
        print(msg, flush=True)
        with lock, open(logf, "a") as f:
            f.write(msg + "\n")

    log(f"[{X.now_iso()}] exp-012a run --set {which} arms {sorted({r['arm'] for r in runs})} burn-in {burnin_tau} τ "
        f"window {window_tau} τ jobs {jobs}: {len(runs)} runs")

    def prepare(r):
        make_export(r["src"], r["state"], ARMS[r["arm"]], arm=r["arm"])

    def finish(r):
        rdir = RUNS / r["id"]
        got = config_consts(rdir)
        if got != ARMS[r["arm"]]:      # the engine must have used the arm's constants (README "Arms")
            log(f"{r['id']}: config.json physics {got} != arm {ARMS[r['arm']]}; not marked done")
            return
        meta = json.loads((pathlib.Path(r["state"]) / "meta.json").read_text())
        (rdir / SIDECAR).write_text(json.dumps({
            "arm": r["arm"], "consts": ARMS[r["arm"]], "chem": r["chem"], "cond": r["cond"], "set": r["set"],
            "start_step": START_STEP, "steps": r["steps"], "burnin_steps": r["burnin_steps"],
            "window_steps": r["window_steps"], "export": r["state"], "source": r["src"],
            "export_meta_sha256": sha(pathlib.Path(r["state"]) / "meta.json"),
            "lam_scale": meta["exp012a_export"]["lam_scale"], "git_commit": X.git_commit(), "completed": X.now_iso()},
            indent=1))

    return X.run_jobs(runs, jobs, engine_cmd, is_done, LOG_ROOT, STATUS, "exp-012a", which,
                      prepare=prepare, finish=finish, log=log)


# ============================================================================ precheck (GPU; README "Preconditions")
ENGINE_SRC = REPO / "engine" / "ark-engine" / "src"


def engine_source_check():
    """Read the engine source: G0/G0s come from the export's physics, λ from its table, and κ0 is never read."""
    sim = (ENGINE_SRC / "sim.rs").read_text().splitlines()
    find = lambda pat: [i + 1 for i, s in enumerate(sim) if pat in s]
    g0 = find('ph.other.get("G0")')
    g0s = find('ph.other.get("G0s")')
    lam = find("m.lam[c][a][b] as f32")
    wgsl = (ENGINE_SRC / "shaders" / "engine.wgsl").read_text()
    kappa_files = [p.name for p in list(ENGINE_SRC.glob("*.rs")) + list((ENGINE_SRC / "shaders").glob("*.wgsl"))
                   if "kappa0" in p.read_text()]
    ok = bool(g0 and g0s and lam and "P.g0 - catalysis(" in wgsl and "P.g0s - 0.5 * (lab + lbc)" in wgsl
              and not kappa_files)
    return {"ok": ok, "sim.rs G0 line": g0, "sim.rs G0s line": g0s, "sim.rs lam upload line": lam,
            "wgsl uses P.g0 (Form/Break) and P.g0s (Swap) barriers": "P.g0 - catalysis(" in wgsl and
            "P.g0s - 0.5 * (lab + lbc)" in wgsl,
            "files reading kappa0 (must be none: κ0 enters only through lam)": kappa_files}


def oracle_lam(meta, kappa0):
    """Optional cross-check: the oracle's own §3.4 table at κ0 (None if the oracle cannot be imported)."""
    try:
        sys.path.insert(0, str(REPO / "oracle"))
        from ark_oracle.chemistry import Chemistry
        from ark_oracle.config import Physics
        fields = Physics.__dataclass_fields__
        phys = Physics(**{k: v for k, v in {**meta["physics"], "kappa0": kappa0}.items() if k in fields})
        cfg = meta.get("chemistry_cfg") or {"seed": int(meta["chem_seed"])}
        return np.array(Chemistry.from_config(cfg, phys).lam, dtype=np.float64)
    except Exception as e:   # descriptive only
        return str(e)


def cmd_precheck(out, chem):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    src = RUNS / f"exp-003-c{chem}-D" / "final_state"
    src_hash0 = {f.name: sha(f) for f in src.iterdir()}
    base_meta = json.loads((src / "meta.json").read_text())
    base_lam = np.array(base_meta["lam"], dtype=np.float64)
    rep = {"chem": chem, "source": str(src), "engine_source": engine_source_check(), "checks": {}}

    def run(name, state, steps):
        shutil.rmtree(out / name, ignore_errors=True)
        cmd = engine_cmd({"state": str(state), "steps": steps}, out=out, run_id_=name)
        t0 = time.time()
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        fs = out / name / "final_state"
        return {"wall_s": round(time.time() - t0, 1), "sha256_pos": sha(fs / "pos.f64"),
                "sha256_bonds": sha(fs / "bonds.i32"),
                "events_totals": json.loads((fs / "events.json").read_text())["totals"],
                "config_physics": config_consts(out / name),
                "config_physics_overrides": json.loads((out / name / "config.json").read_text())["physics_overrides"]}

    # (1) A8 and B8 D exports for 1 τ: config.json must record the arm's G0, G0s, κ0
    exports = {}
    for arm in ("A8", "B8", "A6"):
        exports[arm] = make_export(src, out / "exports" / f"{arm}-c{chem}-D", ARMS[arm], arm=arm)
    runs = {"plain-1tau": run("plain-1tau", src, 1000)}
    for arm in ("A8", "B8"):
        runs[f"{arm}-1tau"] = run(f"{arm}-1tau", exports[arm], 1000)
        rep["checks"][f"{arm}: config.json records G0, G0s, kappa0 = {ARMS[arm]}"] = \
            runs[f"{arm}-1tau"]["config_physics"] == ARMS[arm]
    # (2) λ table = κ0/3 × base, exactly as computed in float64; the engine's own final_state keeps it unchanged
    for arm in ("A8", "B8", "A6"):
        lam = np.array(json.loads((exports[arm] / "meta.json").read_text())["lam"], dtype=np.float64)
        scale = ARMS[arm]["kappa0"] / 3.0
        rel = float(np.max(np.abs(lam - base_lam * scale) / np.maximum(np.abs(base_lam * scale), 1e-300)))
        rep["checks"][f"{arm}: lam == {ARMS[arm]['kappa0']:g}/3 × base (float64)"] = bool(np.array_equal(lam, base_lam * scale))
        rep[f"{arm}_lam_max_rel_diff"] = rel
        orl = oracle_lam(base_meta, ARMS[arm]["kappa0"])
        rep[f"{arm}_lam_vs_oracle_at_kappa0"] = (float(np.max(np.abs(lam - orl))) if isinstance(orl, np.ndarray)
                                                  else f"oracle not importable: {orl}")
        if arm in ("A8", "B8"):
            eng = np.array(json.loads((out / f"{arm}-1tau" / "final_state" / "meta.json").read_text())["lam"])
            rep["checks"][f"{arm}: engine final_state lam == export lam"] = bool(np.array_equal(eng, lam))
    # the overrides change the dynamics (the engine does not fall back to defaults)
    for arm in ("A8", "B8"):
        rep["checks"][f"{arm}: 1 τ final state differs from the plain export's"] = \
            runs[f"{arm}-1tau"]["sha256_pos"] != runs["plain-1tau"]["sha256_pos"]
    # (3) explicit base constants through the same override path reproduce the plain export over 20 000 steps
    exb = make_export(src, out / "exports" / f"base-c{chem}-D", BASE, arm="base")
    runs["plain-20k"] = run("plain-20k", src, 20_000)
    runs["explicit-base-20k"] = run("explicit-base-20k", exb, 20_000)
    a, b = runs["plain-20k"], runs["explicit-base-20k"]
    rep["checks"]["explicit G0=4, G0s=3, κ0=3 reproduces the plain export (pos, bonds, events) over 20 000 steps"] = \
        a["sha256_pos"] == b["sha256_pos"] and a["sha256_bonds"] == b["sha256_bonds"] and \
        a["events_totals"] == b["events_totals"]
    rep["checks"]["engine source: G0, G0s from export physics; lam table uploaded as is; κ0 never read"] = \
        rep["engine_source"]["ok"]
    rep["checks"]["exp-003 source state unchanged"] = {f.name: sha(f) for f in src.iterdir()} == src_hash0
    rep["runs"] = runs
    rep["pass"] = all(rep["checks"].values())
    (out / "precheck.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))
    return rep["pass"]


# ============================================================================ analysis: loading (Measurements 1)
class MissingRun(Exception):
    pass


def window_of(Dfull, side, dt):
    """README "Measurements" 1: D's window starts after the burn-in. The cumulative histogram is differenced against
    the snapshot at the burn-in's end: the window's blocks are exactly the increments after that snapshot (their sum
    is cum(end) − cum(burn-in end)); the atom counts (baseline h_E·A·τ) and the stored-bond profile come from the same
    blocks, so the stored-bond boundary term starts from the radial profile at the window's start."""
    a = (side["start_step"] + side["burnin_steps"]) * dt
    b = a + side["window_steps"] * dt
    if side["burnin_steps"] and not np.any(np.isclose(Dfull.t0, a, rtol=0, atol=1e-6)):
        raise ValueError(f"no histogram snapshot at the burn-in end t = {a}")
    D = Dfull.window(a, b)
    if abs(D.tau.sum() - side["window_steps"] * dt) > 1e-6:
        raise ValueError(f"window ({a}, {b}] covers {D.tau.sum()} τ, expected {side['window_steps'] * dt}")
    return D, (a, b)


def load_chem(arm, chem, stratum, root=None):
    root = root or RUNS
    dD, dE = root / run_id(arm, chem, "D"), root / run_id(arm, chem, "E")
    sides = []
    for d in (dD, dE):
        sc = read_sidecar(d)
        if sc is None or not X.run_done(d, sc["start_step"] + sc["steps"]):
            raise MissingRun(str(d))
        if sc["arm"] != arm or sc["consts"] != ARMS[arm] or config_consts(d) != ARMS[arm]:
            raise ValueError(f"{d}: not an arm {arm} run")
        sides.append(sc)
    sD, sE = sides
    if sE["window_steps"] != sD["window_steps"] or sE["burnin_steps"] != 0:
        raise ValueError(f"{dE}: E length must equal D's window")
    dt = json.loads((dD / "config.json").read_text())["dt"]
    Dfull, E = X.load_run(dD), X.load_run(dE)
    D, win = window_of(Dfull, sD, dt)
    if len(D.tau) != len(E.tau) or not np.allclose(D.tau, E.tau):
        raise ValueError(f"c{chem}: D window and E have different blocks")
    return {"seed": chem, "stratum": stratum, "D": D, "E": E, "D_full": Dfull, "window": win,
            "burnin_tau": sD["burnin_steps"] * dt, "window_tau": sD["window_steps"] * dt}


def load_arm(arm, which="main", root=None):
    sel = X.selection()
    chems = list(sel["pilot"] if which == "pilot" else sel["main"])
    if which == "main+extension":
        chems += sel["extension"]
    out = [load_chem(arm, c, s, root) for c, s in chems]
    bw = {(c["burnin_tau"], c["window_tau"]) for c in out}
    if len(bw) != 1:
        raise ValueError(f"arm {arm}: chemistries have different burn-in/window {bw}")
    return out, sel["sizes"]


def arm_available(arm, which="main", root=None):
    try:
        load_arm_check(arm, which, root)
        return True
    except MissingRun:
        return False


def load_arm_check(arm, which, root=None):
    root = root or RUNS
    sel = X.selection()
    chems = list(sel["pilot"] if which == "pilot" else sel["main"])
    if which == "main+extension":
        chems += sel["extension"]
    for c, _ in chems:
        for cond in ("D", "E"):
            d = root / run_id(arm, c, cond)
            sc = read_sidecar(d)
            if sc is None or not X.run_done(d, sc["start_step"] + sc["steps"]):
                raise MissingRun(str(d))


# ============================================================================ analysis: per arm (Measurements 2)
def wmedian(x, w):
    """The stratum-weighted median as in exp010b.Analysis.run (first value whose cumulative weight reaches ½)."""
    x, w = np.asarray(x, float), np.asarray(w, float)
    o = np.argsort(x, kind="stable")
    cw = np.cumsum(w[o]) / w.sum()
    return float(x[o][np.argmax(cw >= 0.5 - 1e-12)])


def arm_status(res):
    """README "Outcome → action": eligible = G1 passes, the source is detected (z ≥ 3) in ≥ 9 of 12 chemistries
    (≥ ¾ of the set on the extension) and the median source S ≥ 2.5 kT/τ; qualifies = eligible and ℓ_lo ≥ ℓ_S;
    ambiguous = eligible and ℓ_lo < ℓ_S ≤ ℓ_hi."""
    pc = res["per_chem"]
    n = len(pc)
    need = math.ceil(DETECT_FRAC * n - 1e-9)
    medS = wmedian([c["S"] for c in pc], res["weights"])
    md = res["median"]
    g1 = bool(res["gates"]["G1"]["pass"])
    det = int(res["n_sources"])
    elig = g1 and det >= need and medS >= MIN_MEDIAN_S
    return {"g1_pass": g1, "n_chems": n, "n_detected": det, "detected_needed": need, "median_S": medS,
            "mean_S_weighted": res["gates"]["G1"]["scale_D_source_kT_per_tau"],
            "ell": md["ell"], "ell_lo": md["ell_lo"], "ell_hi": md["ell_hi"], "eligible": bool(elig),
            "qualifies": bool(elig and md["ell_lo"] >= X.ELL_S),
            "ambiguous": bool(elig and md["ell_lo"] < X.ELL_S <= md["ell_hi"])}


def analyze_arm(arm, chems, sizes, area=None, L=None):
    an = X.Analysis(chems, area=area, L=L, quiet=True)
    res = an.run(sizes, seed=X.BOOT_SEED + ARM_INDEX[arm])
    res.pop("decision", None)          # exp-010b's own row table does not apply here
    res["status"] = arm_status(res)
    res["boot_seed"] = X.BOOT_SEED + ARM_INDEX[arm]
    return res, an


# ============================================================================ decision (Outcome → action rows 1–5)
def best_arm(st):
    """'Best arm': the larger median ℓ among eligible main arms. Tie-break (README): medians within < 0.1σ → the
    larger ℓ_hi; ℓ_hi also within < 0.1σ → A8 (it keeps the catalysed floor)."""
    el = [a for a in MAIN_ARMS if a in st and st[a]["eligible"]]
    if not el:
        return None
    if len(el) == 1:
        return el[0]
    a, b = st["A8"], st["B8"]
    if abs(a["ell"] - b["ell"]) >= TIE_TOL:
        return "A8" if a["ell"] > b["ell"] else "B8"
    if abs(a["ell_hi"] - b["ell_hi"]) >= TIE_TOL:
        return "A8" if a["ell_hi"] > b["ell_hi"] else "B8"
    return "A8"


def decide(st, a6=None, ext=None):
    """st: {"A8": status, "B8": status} on the main set; a6: A6's status (None until run); ext: {arm: status on all 24
    chemistries} (None until run). Rows 1–5 of README "Outcome → action"; rows 2 and 3 come before row 5."""
    for a in MAIN_ARMS:
        if a not in st:
            return {"row": None, "action": f"arm {a} not analysed: no decision"}
    every = {**st, **({"A6": a6} if a6 else {})}
    g1_fail = [a for a, s in every.items() if not s["g1_pass"]]
    core = decide_core(st, a6, ext)
    if g1_fail:
        return {"row": 1, "arms": g1_fail, "action": ACTIONS[1], "provisional_if_unfixable": core}
    return core


def decide_core(st, a6=None, ext=None):
    if st["A8"]["qualifies"]:
        if a6 is None:
            return {"row": 2, "action": ACTIONS[2], "adopt": None, "next": "run --set a6, then analyze"}
        adopt = "A6" if a6["qualifies"] else "A8"
        return {"row": 2, "action": ACTIONS[2], "adopt": adopt, "next": f"run --set stage2 --arm {adopt}"}
    if st["B8"]["qualifies"]:
        return {"row": 3, "action": ACTIONS[3], "adopt": "B8", "next": "run --set stage2 --arm B8"}
    best = best_arm(st)
    other_amb = [a for a in MAIN_ARMS if st[a]["ambiguous"] and a != best]
    if best is not None and st[best]["ambiguous"]:
        if not ext or best not in ext:
            return {"row": 5, "action": ACTIONS[5], "arm": best, "next": f"run --set extension --arm {best}"}
        # the same rule on all 24 chemistries; still not qualifying (ambiguous or not) → row 4; no second extension
        st24 = {**st, best: ext[best]}
        if st24[best]["qualifies"]:          # → row 2 (A8) or row 3 (B8)
            d = decide_core(st24, a6, None)
            return {**d, "via_extension": best}
        return {"row": 4, "action": ACTIONS[4], "via_extension": best,
                "note": "extension did not resolve: " + ("still ambiguous" if ext[best]["ambiguous"] else
                                                          "not qualifying on 24")}
    d = {"row": 4, "action": ACTIONS[4], "best_arm": best}
    if other_amb:   # README gap: row 4 says "no arm is ambiguous", row 5 looks only at the best arm
        d["note"] = f"non-best arm(s) {other_amb} ambiguous; row 5 applies only to the best arm (as written)"
    return d


# ============================================================================ descriptive (not decision inputs)
def regions():
    e = X.bin_edges()
    inner = e[1:] <= X.R_E + 1e-9
    near = (e[:-1] >= X.R_E - 1e-9) & (e[1:] <= X.R_E + X.NEAR_D + 1e-9)
    return {"inner (r < r_e)": inner, "near (d < 10)": near, "far": ~inner & ~near}


def turnover_split(chems):
    """Per-atom accepted Form / Break / Swap rates by region, D and E (pooled mean over chemistries) and D/E."""
    out = {}
    for name, m in regions().items():
        row = {}
        for kind_i, kind in enumerate(("form", "break", "swap")):
            rD, rE = [], []
            for c in chems:
                for R, acc in ((c["D"], rD), (c["E"], rE)):
                    acc.append(R.cnt[:, kind_i][:, m].sum() / max((R.A[:, m] * R.tau[:, None]).sum(), 1e-12))
            row[kind] = {"D_per_atom_tau": float(np.mean(rD)), "E_per_atom_tau": float(np.mean(rE)),
                         "D_over_E": float(np.mean(np.array(rD) / np.maximum(rE, 1e-300)))}
        out[name] = row
    return out


def stationarity(chems, an, res):
    """First-half vs second-half ℓ̂ of the D window (E baseline from the whole E run)."""
    per = []
    wt = np.array(res["weights"])
    src = np.array([s not in res["undetected_sources"] for s in [c["seed"] for c in chems]])
    halves = {"first": [], "second": []}
    for c in chems:
        D = c["D"]
        mid = D.t0[0] + D.tau.sum() / 2
        row = {"seed": c["seed"]}
        for nm, (a, b) in (("first", (D.t0[0], mid)), ("second", (mid, D.t0[-1] + D.tau[-1]))):
            Dw = D.window(a, b)
            HD, HE, _ = X.chem_arrays(Dw, c["E"], an.area)
            S, p, _, _ = X.chem_stats(HD, HE, Dw.tau, an.area, an.ks, an.inner, an.near)
            ell = float(X.fit_ell(p, an.w, an.G)[0][0]) if S > 0 else 0.0
            row[nm] = {"S": float(S), "ell": ell}
            halves[nm].append(ell)
        per.append(row)
    med = {nm: wmedian(np.where(src, v, 0.0), wt) for nm, v in halves.items()}
    return {"per_chem": per, "median_ell_first_half": med["first"], "median_ell_second_half": med["second"]}


def boundary_term(chems):
    """Stored nominal bond energy Σ B / 2 by region from the radial profile: the block ending at the window's start
    (the last burn-in block) and the window's last block; the change is the telescoped stored-bond term of the window."""
    out = []
    for c in chems:
        Df = c["D_full"]
        a, b = c["window"]
        i0 = np.where(np.isclose(Df.t0 + Df.tau, a, atol=1e-6))[0]
        i1 = np.where(np.isclose(Df.t0 + Df.tau, b, atol=1e-6))[0]
        if not len(i0) or not len(i1) or Df.ebond is None:
            continue
        row = {"seed": c["seed"]}
        for name, m in regions().items():
            e0 = float(Df.ebond[i0[0]].sum(0)[m].sum() / 2)
            e1 = float(Df.ebond[i1[0]].sum(0)[m].sum() / 2)
            row[name] = {"start_kT": e0, "end_kT": e1, "change_per_tau": (e1 - e0) / (b - a)}
        out.append(row)
    return out


def base_comparison(res, sel_weights=None):
    """README "Measurements" 3: ℓ ratios arm/base per chemistry, base from exp-010b's result.json; median ratio."""
    if not EXP010B_RESULT.exists():
        return None
    b = json.loads(EXP010B_RESULT.read_text())
    base = {c["seed"]: (lc, c["S"]) for c, lc in zip(b["per_chem"], b["median"]["ell_c"])}
    rows = []
    for c, lc in zip(res["per_chem"], res["median"]["ell_c"]):
        if c["seed"] in base:
            bl, bS = base[c["seed"]]
            rows.append({"seed": c["seed"], "ell_c": lc, "ell_c_base": bl, "ell_ratio": lc / bl if bl > 0 else None,
                         "S": c["S"], "S_base": bS, "S_ratio": c["S"] / bS if bS else None})
    w = {c["seed"]: wt for c, wt in zip(res["per_chem"], res["weights"])}
    ok = [r for r in rows if r["ell_ratio"] is not None]
    return {"base_median_ell": b["median"]["ell"], "base_ell_lo": b["median"]["ell_lo"],
            "base_ell_hi": b["median"]["ell_hi"], "per_chem": rows,
            "median_ell_ratio": float(np.median([r["ell_ratio"] for r in ok])) if ok else None,
            "weighted_median_ell_ratio": wmedian([r["ell_ratio"] for r in ok], [w[r["seed"]] for r in ok]) if ok else None,
            "median_ell_over_base_median": res["median"]["ell"] / b["median"]["ell"]}


def descriptive(chems, an, res):
    d = X.descriptive(chems)
    d["deg_per_atom"] = {k: v for k, v in d["deg_per_atom"].items() if k != "M" and np.all(np.isfinite(v))}
    d["turnover_split"] = turnover_split(chems)
    d["catalytic_lowering"] = ("omitted: the event histogram records the reacting pair's types, not the catalysts "
                               "present at the event, so the mean Λ at accepted events cannot be formed from it "
                               "(README: 'where possible, otherwise omitted')")
    d["stationarity"] = stationarity(chems, an, res)
    d["stored_bond_boundary_term"] = boundary_term(chems)
    return d


# ============================================================================ Stage 2 (long runs)
def stage2_flags(lc):
    """README Stage 2: 'growing organisation' needs BOTH |z| > 3 (SE from 10 × 100 τ blocks) AND
    |Δ_late − Δ_early| ≥ the measure's floor (0.25 mean size, 1 distinct molecule, 2 atoms largest molecule)."""
    flags = {}
    for m, v in lc["org"].items():
        flags[m] = bool(abs(v["z"]) > STAGE2_Z and abs(v["growth"]) >= STAGE2_FLOORS[m])
    return flags


def stage2(arm, an, root=None):
    root = root or RUNS
    out = {}
    for c in X.LONG_SEEDS:
        dD, dE = root / run_id(arm, c, "D", long=True), root / run_id(arm, c, "E", long=True)
        if not all(read_sidecar(d) and X.run_done(d, START_STEP + STAGE2_STEPS) for d in (dD, dE)):
            continue
        lc = X.long_check(dD, dE, an, early=STAGE2_EARLY, late=STAGE2_LATE, nblocks=STAGE2_NBLOCKS)
        lc["exp010b_rule_flag"] = lc.pop("flag")       # |z| alone or ℓ̂ crossing (exp-010b); not this README's rule
        lc["measure_flags"] = stage2_flags(lc)
        lc["growing_organisation"] = any(lc["measure_flags"].values())
        out[str(c)] = lc
    if not out:
        return None
    return {"arm": arm, "windows": {"early": STAGE2_EARLY, "late": STAGE2_LATE}, "nblocks": STAGE2_NBLOCKS,
            "floors": STAGE2_FLOORS, "chems": out,
            "growing_organisation": any(v["growing_organisation"] for v in out.values())}


# ============================================================================ analyze command
def stop_rule(zs):
    """README "Stopping rule", per arm: z < 5 → window 600 τ, z < 2.5 → 1200 τ; z < −3 → burn-in 400 τ."""
    zs = list(zs)
    win = 1200 if any(z < PILOT_Z_1200 for z in zs) else 600 if any(z < PILOT_Z_600 for z in zs) else WINDOW_TAU
    burn = 400 if any(z < PILOT_Z_NEG for z in zs) else BURNIN_TAU
    return {"window_tau": win, "burnin_tau": burn}


def cmd_pilot(arms, out_dir, root=None):
    rep, rule = {"arms": {}}, {}
    area = X.bin_areas()
    for arm in arms:
        try:
            chems, _ = load_arm(arm, "pilot", root)
        except MissingRun as e:
            print(f"arm {arm}: pilot incomplete ({e})")
            continue
        an = X.Analysis(chems, area=area, quiet=True)
        diag = X.pilot_sources(chems, an, seed=X.BOOT_SEED + ARM_INDEX[arm])
        # README "Pilot": only the per-arm sources S, their z, and the E baseline
        rep["arms"][arm] = {"sources": [{"seed": d["seed"], "S": d["S"], "S_z": d["S_z"]} for d in diag],
                            "E_baseline_h_E_per_atom_tau": {str(d["seed"]): d["h_E_per_atom_tau"] for d in diag}}
        rule[arm] = stop_rule(d["S_z"] for d in diag)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))
    print("stopping rule (not written to pilot-diagnostics.json; record any change in Deviations first):",
          json.dumps(rule))
    return rep, rule


def cmd_analyze(arms, pilot, out_dir, root=None):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    arms = list(arms) if arms else (list(MAIN_ARMS) if pilot else list(MAIN_ARMS) + ["A6"])
    if pilot:
        return cmd_pilot(arms, out_dir, root)
    area = X.bin_areas()
    doc_arms, status, ext_status = {}, {}, {}
    an_any = None
    for arm in arms:
        try:
            chems, sizes = load_arm(arm, "main", root)
        except MissingRun as e:
            print(f"arm {arm}: main set incomplete ({e}); skipped")
            continue
        res, an = analyze_arm(arm, chems, sizes, area)
        an_any = an
        res["burnin_tau"], res["window_tau"] = chems[0]["burnin_tau"], chems[0]["window_tau"]
        res["descriptive"] = descriptive(chems, an, res)
        res["comparison_vs_base"] = base_comparison(res)
        res["consts"] = ARMS[arm]
        doc_arms[arm] = res
        status[arm] = res["status"]
        if arm in MAIN_ARMS and arm_available(arm, "main+extension", root):
            chx, sx = load_arm(arm, "main+extension", root)
            rx, anx = analyze_arm(arm, chx, sx, area)
            rx["comparison_vs_base"] = base_comparison(rx)
            res["main+extension"] = rx
            ext_status[arm] = rx["status"]
    dec = decide({a: status[a] for a in MAIN_ARMS if a in status}, status.get("A6"), ext_status or None)
    st2 = {}
    if an_any is not None:
        for arm in ARMS:
            s = stage2(arm, an_any, root)
            if s:
                st2[arm] = s
    doc = {"id": "exp-012a", "title": "Can kinetic stability alone carry the drive beyond the vents?",
           "spec_version": "v0.2.3 laws, §9 constants overridden per arm", "analysis_git_commit": X.git_commit(),
           "constants": {"ARMS": ARMS, "BASE": BASE, "ARM_INDEX": ARM_INDEX, "ELL_S": X.ELL_S, "ELL_L": X.ELL_L,
                         "SOURCE_Z": X.SOURCE_Z, "DETECT_FRAC": DETECT_FRAC, "MIN_MEDIAN_S": MIN_MEDIAN_S,
                         "TIE_TOL": TIE_TOL, "N_BOOT": X.N_BOOT, "BOOT_SEED_BASE": X.BOOT_SEED, "ALPHA": X.ALPHA,
                         "ALPHA_G1": X.ALPHA_G1, "R_E": X.R_E, "FIT_R": X.FIT_R, "HIST_W": X.HIST_W,
                         "STAGE2": {"early": STAGE2_EARLY, "late": STAGE2_LATE, "nblocks": STAGE2_NBLOCKS,
                                    "z": STAGE2_Z, "floors": STAGE2_FLOORS}},
           "status": status, "status_main+extension": ext_status, "decision": dec, "arms": doc_arms,
           "stage2": st2 or None,
           "bins": {"edges": X.bin_edges().tolist(), "area": area.tolist(), "fit_bins": X.fit_bins().tolist()},
           "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(doc, indent=1, default=float))
    try:
        plots(doc, out_dir / "media")
    except Exception as e:   # plots are not decision inputs
        print(f"plots failed: {e}")
    print(json.dumps({"status": status, "status_main+extension": ext_status, "decision": dec,
                      "stage2_growing": {a: v["growing_organisation"] for a, v in st2.items()}}, indent=1, default=float))
    return doc


def plots(doc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    base = json.loads(EXP010B_RESULT.read_text()) if EXP010B_RESULT.exists() else None
    arms = doc["arms"]
    colours = {"base": "0.5", "A8": "tab:blue", "B8": "tab:red", "A6": "tab:green"}
    # ell_by_arm.png: per-chemistry ℓ_c (decision values) per arm, and each arm's median with its 95 % CI
    seeds = [c["seed"] for c in next(iter(arms.values()))["per_chem"]] if arms else []
    fig, ax = plt.subplots(figsize=(7, 5))
    series = ([("base", base)] if base else []) + list(arms.items())
    for k, (name, r) in enumerate(series):
        dy = (k - (len(series) - 1) / 2) * 0.15
        lc = {c["seed"]: v for c, v in zip(r["per_chem"], r["median"]["ell_c"])}
        ys = [i + dy for i, s in enumerate(seeds) if s in lc]
        xs = [max(lc[s], 0.3) for s in seeds if s in lc]
        ax.plot(xs, ys, "o", ms=4, color=colours.get(name, "k"), label=name)
        md = r["median"]
        y = len(seeds) + 0.5 + dy
        ax.errorbar([md["ell"]], [y], xerr=[[md["ell"] - md["ell_lo"]], [md["ell_hi"] - md["ell"]]], fmt="s",
                    color=colours.get(name, "k"))
    ax.axvline(X.ELL_S, color="k", ls="--", lw=0.8)
    ax.axvline(X.ELL_L, color="k", ls=":", lw=0.8)
    ax.set_yticks(list(range(len(seeds))) + [len(seeds) + 0.5], [str(s) for s in seeds] + ["median (95% CI)"],
                  fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("ℓ_c (σ); 0 (undetected source) drawn at 0.3; dashed ℓ_S, dotted ℓ_L")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(media / "ell_by_arm.png", dpi=120)
    plt.close(fig)
    # release_profiles.png: pooled (energy-weighted) release / source per arm, with its K0 fit
    e = np.array(doc["bins"]["edges"])
    ks = np.array(doc["bins"]["fit_bins"])
    d = 0.5 * (e[ks] + e[ks + 1]) - X.R_E
    G = X.model_matrix()
    fig, ax = plt.subplots(figsize=(6, 4))
    for name, r in series:
        pl = r.get("pooled_profile_fit")
        if not pl:
            continue
        col = colours.get(name, "k")
        ax.plot(d, pl["profile"], ".-", color=col, ms=3, lw=0.8, label=f"{name} (ℓ fit {pl['ell']:.2f} σ)")
        if pl["ell"] > 0:
            i = int(np.argmin(abs(X.ELL_GRID - pl["ell"])))
            ax.plot(d, pl["amp"] * G[i], "-", color=col, lw=1.5, alpha=0.5)
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_xlabel("d = r − r_e (σ)")
    ax.set_ylabel("heat released per σ² per τ / vent uptake")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(media / "release_profiles.png", dpi=120)
    plt.close(fig)


# ============================================================================ selftest (synthetic, no GPU)
def synth_full(ell, S, rng, area, L, nb_burn, nb, tau=25.0, ell_burn=1.0, S_burn=None, noise=1.0, f_out=0.8,
               h=0.0003):
    """Synthetic D run with a burn-in transient (ℓ_burn, S_burn) then the stationary window (ℓ, S), and an E twin of
    nb null blocks; exp-010b's noise structure (exp010b.synth_chem): a bounded stored-bond term Y (variance ∝ atoms)
    that telescopes across ALL blocks, burn-in included, plus white noise."""
    e = X.bin_edges()
    rc = 0.5 * (e[:-1] + e[1:])
    nd = X.HIST_BINS
    A = 0.4 * area
    cen = X.layout(2, L)
    pts = np.column_stack([cen[0, 0] + rc, np.full(nd, cen[0, 1])]) % L
    up = np.where(e[1:] <= X.R_E + 1e-9, area, 0.0)
    up = up / up.sum()

    def mean(ell_, S_):
        rel = np.where(rc >= X.R_E, X.field(pts, cen, L, ell_, X.R_E), 0.0)
        rel = rel * area / (rel * area).sum()
        return S_ * tau * (up - f_out * rel)

    def blocks(mus):
        n = len(mus)
        Y = rng.normal(0, 1, (n + 1, nd)) * np.sqrt(noise * X.VAR_Y_PER_ATOM * A)
        W = rng.normal(0, 1, (n, nd)) * np.sqrt(noise * X.VAR_W_PER_ATOM_TAU * A * tau)
        return np.array(mus) + h * A * tau + np.diff(Y, axis=0) + W

    S_burn = 3 * S if S_burn is None else S_burn
    HD = blocks([mean(ell_burn, S_burn)] * nb_burn + [mean(ell, S)] * nb)
    HE = blocks([np.zeros(nd)] * nb)
    return HD, HE, np.tile(A, (nb_burn + nb, 1)), np.tile(A, (nb, 1))


def write_synth_run(d, H, A, start_step, side, steps_per_block=25_000, dt=0.001):
    """A run directory in the engine's format (config.json, rxn_hist.jsonl, final_state/meta.json, progress.json and
    the sidecar), K = 1 with B = 1 kT, so the nominal heat of a block is its Form − Break count."""
    d = pathlib.Path(d)
    (d / "final_state").mkdir(parents=True, exist_ok=True)
    nb, nd = H.shape
    nv, K = 4, 1
    net = np.rint(H).astype(np.int64)
    form = np.vstack([np.zeros(nd, np.int64), np.cumsum(np.maximum(net, 0) + 5, 0)])
    brk = np.vstack([np.zeros(nd, np.int64), np.cumsum(np.maximum(-net, 0) + 5, 0)])
    lines = []
    for i in range(nb + 1):
        cnt = np.zeros((3, nv, nd), np.int64)
        cnt[0, 0], cnt[1, 0] = form[i], brk[i]
        pair = np.zeros((4, K * K, nd), np.int64)
        pair[0, 0], pair[1, 0] = form[i], brk[i]
        line = {"step": start_step + i * steps_per_block, "cnt": cnt.ravel().tolist(),
                "du": np.zeros(3 * nv * nd, np.int64).tolist(), "pair": pair.ravel().tolist()}
        if i > 0:
            at = np.zeros((nv, K, nd))
            at[0, 0] = A[i - 1] * 25
            line["profile"] = {"samples": 25, "atoms": at.ravel().tolist(), "deg": np.zeros(nv * K * nd).tolist(),
                               "ebond": np.zeros(nv * K * nd).tolist()}
        lines.append(json.dumps(line))
    (d / "rxn_hist.jsonl").write_text("\n".join(lines) + "\n")
    cfg = {"dt": dt, "rxn_hist": {"nvents": nv, "nbins": nd, "K": K}, "physics": ARMS[side["arm"]]}
    (d / "config.json").write_text(json.dumps(cfg))
    (d / "final_state" / "meta.json").write_text(json.dumps({"b": [[1.0]]}))
    (d / "progress.json").write_text(json.dumps({"status": "done", "step": start_step + nb * steps_per_block}))
    (d / SIDECAR).write_text(json.dumps({**side, "consts": ARMS[side["arm"]], "start_step": start_step,
                                         "steps": nb * steps_per_block}))


STUB_ENGINE = r'''
import json, pathlib, shutil, sys
a = dict(zip(sys.argv[2::2], sys.argv[3::2]))
st, d = pathlib.Path(a["--state"]), pathlib.Path(a["--out"]) / a["--run-id"]
meta = json.loads((st / "meta.json").read_text())
(d / "final_state").mkdir(parents=True, exist_ok=True)
shutil.copyfile(st / "meta.json", d / "final_state" / "meta.json")
(d / "config.json").write_text(json.dumps({"physics": meta["physics"], "dt": 0.001,
                                           "physics_overrides": meta.get("physics_overrides", {})}))
(d / "rxn_hist.jsonl").write_text("")
(d / "progress.json").write_text(json.dumps({"status": "done", "step": meta["step"] + int(a["--steps"])}))
'''


def runner_selftest(check):
    """cmd_run end to end with a stub engine in a temporary runs/ root (the exp-003 states are only read)."""
    global RUNS, EXPORTS, LOG_ROOT, STATUS, BIN
    saved = (RUNS, EXPORTS, LOG_ROOT, STATUS, BIN, X.RUNS)
    with tempfile.TemporaryDirectory() as td:
        td = pathlib.Path(td)
        stub = td / "stub_engine.py"
        stub.write_text(STUB_ENGINE)
        wrapper = td / "ark-engine"
        wrapper.write_text(f"#!/bin/sh\nexec {sys.executable} {stub} \"$@\"\n")
        wrapper.chmod(0o755)
        root = td / "runs"
        root.mkdir()
        for c, _ in X.selection()["pilot"]:      # symlinks to the read-only exp-003 start states
            for cond in ("D", "E"):
                (root / f"exp-003-c{c}-{cond}").symlink_to(saved[0] / f"exp-003-c{c}-{cond}")
        try:
            RUNS, EXPORTS, LOG_ROOT, STATUS, BIN = root, root / "exp-012a-exports", root / "logs", root / "st.json", wrapper
            X.RUNS = root
            with open(os.devnull, "w") as dn:
                so, sys.stdout = sys.stdout, dn
                try:
                    ok1 = cmd_run("pilot", ["A8"], 2, BURNIN_TAU, WINDOW_TAU)
                    runs = plan("pilot", ["A8"])
                    done1 = all(is_done(r) for r in runs)
                    sc = read_sidecar(root / "exp-012a-A8-c1111-D")
                    t_before = (root / "exp-012a-A8-c1111-D" / SIDECAR).stat().st_mtime_ns
                    ok2 = cmd_run("pilot", ["A8"], 2, BURNIN_TAU, WINDOW_TAU)          # resume: nothing to do
                    t_after = (root / "exp-012a-A8-c1111-D" / SIDECAR).stat().st_mtime_ns
                    ok3 = cmd_run("pilot", ["A8"], 2, BURNIN_TAU, 600)                 # stopping rule: rerun
                    sc2 = read_sidecar(root / "exp-012a-A8-c1111-E")
                finally:
                    sys.stdout = so
            check("runner: pilot A8 completes with sidecars (arm, constants, burn-in 200 τ, window 300 τ)",
                  ok1 and done1 and sc["consts"] == ARMS["A8"] and sc["burnin_steps"] == 200_000
                  and sc["window_steps"] == 300_000 and sc["lam_scale"] == 7 / 3)
            check("runner: resume skips completed runs", ok2 and t_before == t_after)
            check("runner: a window change reruns the runs (E now 600 τ)",
                  ok3 and sc2["window_steps"] == 600_000 and sc2["steps"] == 600_000)
            check("runner: set log written", (root / "exp-012a-pilot.log").exists())
        finally:
            RUNS, EXPORTS, LOG_ROOT, STATUS, BIN, X.RUNS = saved


def cmd_selftest(quick=False):
    t0 = time.time()
    ok = True

    def check(name, cond, info=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}", flush=True)

    L = X.box_L()
    area = X.bin_areas(L)
    sel = X.selection()
    sizes = sel["sizes"]
    main = sel["main"]

    # ---- exports: λ × κ0/3, constants, files, source untouched (uses a real exp-003 state if present)
    src = RUNS / f"exp-003-c{main[0][0]}-D" / "final_state"
    if (src / "meta.json").exists():
        h0 = {f.name: sha(f) for f in src.iterdir()}
        with tempfile.TemporaryDirectory() as td:
            base_lam = np.array(json.loads((src / "meta.json").read_text())["lam"])
            for arm in ("A8", "B8", "A6"):
                dst = make_export(src, pathlib.Path(td) / f"{arm}", ARMS[arm], arm=arm)
                m = json.loads((dst / "meta.json").read_text())
                good = (np.array_equal(np.array(m["lam"]), base_lam * (ARMS[arm]["kappa0"] / 3.0))
                        and all(m["physics"][k] == ARMS[arm][k] for k in ("G0", "G0s", "kappa0"))
                        and m["physics_overrides"] == ARMS[arm]
                        and all(sha(dst / f) == h0[f] for f in h0 if f != "meta.json"))
                check(f"export {arm}: λ = κ0/3 × base, G0/G0s/κ0 set, data files identical", good)
            dst = make_export(src, pathlib.Path(td) / "base", BASE, arm="base")
            check("export at base constants: λ bit-identical to the source",
                  json.loads((dst / "meta.json").read_text())["lam"] == json.loads((src / "meta.json").read_text())["lam"])
        check("exp-003 source state unchanged by exports", {f.name: sha(f) for f in src.iterdir()} == h0)
    else:
        print(f"[SKIP] export tests: {src} not present")

    # ---- runner mechanics with a stub engine (no GPU): exports, sidecars, resume, rerun on a window change
    if (src / "meta.json").exists() and (RUNS / "exp-003-c1075-E" / "final_state" / "meta.json").exists():
        runner_selftest(check)
    else:
        print("[SKIP] runner test: exp-003 pilot states not present")

    # ---- run plan: ids, lengths, sets (README "Setup", "Pilot", "Compute budget")
    p = plan("pilot", None)
    check("plan pilot: 2 chems × 2 arms × (D, E); D 500 τ, E 300 τ",
          len(p) == 8 and {r["chem"] for r in p} == {1111, 1075}
          and all(r["steps"] == (500_000 if r["cond"] == "D" else 300_000) for r in p)
          and p[0]["id"] == "exp-012a-A8-c1111-D", f"{[r['id'] for r in p[:2]]}")
    p = plan("main", ["B8"], window_tau=600, burnin_tau=400)
    check("plan main with the stopping rule: D 1000 τ, E 600 τ", len(p) == 24 and all(
        r["steps"] == (1_000_000 if r["cond"] == "D" else 600_000) for r in p))
    p = plan("stage2", ["B8"])
    check("plan stage2: 1109, 1015 × (D, E), 4300 τ, long ids",
          len(p) == 4 and all(r["steps"] == 4_300_000 and "-long-" in r["id"] for r in p)
          and {r["chem"] for r in p} == {1109, 1015})
    check("bootstrap seeds 10104, 10105, 10106", [X.BOOT_SEED + ARM_INDEX[a] for a in ("A8", "B8", "A6")] ==
          [10104, 10105, 10106])

    # ---- the windowed analysis recovers a known ℓ, end to end from run directories on disk
    with tempfile.TemporaryDirectory() as td:
        root = pathlib.Path(td)
        rng = np.random.Generator(np.random.PCG64(12012))
        Ss = np.linspace(10.0, 24.0, len(main))
        nb_burn, nb = BURNIN_TAU // BLOCK_TAU, WINDOW_TAU // BLOCK_TAU
        for (c, _), S in zip(main, Ss):
            HD, HE, AD, AE = synth_full(6.0, S, rng, area, L, nb_burn, nb)
            write_synth_run(root / run_id("B8", c, "D"), HD, AD, START_STEP,
                            {"arm": "B8", "burnin_steps": nb_burn * 25_000, "window_steps": nb * 25_000})
            write_synth_run(root / run_id("B8", c, "E"), HE, AE, START_STEP,
                            {"arm": "B8", "burnin_steps": 0, "window_steps": nb * 25_000})
        chems, sz = load_arm("B8", "main", root)
        check("window: 12 blocks after a 200 τ burn-in; D and E blocks aligned",
              all(len(c["D"].tau) == 12 and abs(c["D"].t0[0] - 900.0) < 1e-6 and len(c["E"].tau) == 12
                  for c in chems))
        res, _ = analyze_arm("B8", chems, sz, area, L)
        md = res["median"]
        check("windowed analysis recovers ℓ = 6 (median CI covers 6, |ℓ̂ − 6| < 1.5)",
              md["ell_lo"] <= 6.0 <= md["ell_hi"] and abs(md["ell"] - 6.0) < 1.5,
              f"ℓ̂ {md['ell']:.2f} [{md['ell_lo']:.2f}, {md['ell_hi']:.2f}]")
        Sw = np.array([c["S"] for c in res["per_chem"]])
        Sse = np.array([c["S_se"] for c in res["per_chem"]])
        check("windowed source excludes the burn-in transient (S_burn = 3 S)",
              np.all(np.abs(Sw - Ss) < 4 * Sse + 0.5), f"max |S − S_true|/SE {np.max(np.abs(Sw - Ss) / Sse):.2f}")
        full = [{"seed": c["seed"], "stratum": c["stratum"], "D": c["D_full"].window(800.0, 1100.0),
                 "E": c["E"]} for c in chems]      # 4 burn-in blocks + 8 window blocks
        rf = X.Analysis(full, area=area, L=L, quiet=True).run(sz, seed=1)
        check("control: a window that includes burn-in blocks is biased (S too high)",
              np.median([c["S"] for c in rf["per_chem"]]) > 1.3 * np.median(Ss))
        check("windowed arm status: G1 passes, eligible (≥ 9 detected, median S ≥ 2.5)",
              res["status"]["g1_pass"] and res["status"]["eligible"],
              json.dumps({k: res["status"][k] for k in ("g1_pass", "n_detected", "median_S", "eligible")},
                         default=float))
        with open(os.devnull, "w") as dn:
            so, sys.stdout = sys.stdout, dn
            try:
                doc = cmd_analyze(["B8"], False, root / "an-out", root)
            finally:
                sys.stdout = so
        rj = json.loads((root / "an-out" / "result.json").read_text())
        check("analyze writes result.json and both plots; no decision without A8",
              rj["decision"]["row"] is None and rj["arms"]["B8"]["status"]["eligible"]
              and (root / "an-out" / "media" / "ell_by_arm.png").exists()
              and (root / "an-out" / "media" / "release_profiles.png").exists()
              and len(rj["arms"]["B8"]["comparison_vs_base"]["per_chem"]) == 12
              and "stationarity" in rj["arms"]["B8"]["descriptive"], f"{doc['seconds']} s")
        rep, rule = cmd_pilot(["B8"], root / "pilot-out", root)
        pj = json.loads((root / "pilot-out" / "pilot-diagnostics.json").read_text())
        check("pilot-diagnostics.json holds only sources, their z and the E baseline",
              list(pj["arms"]) == ["B8"] and set(pj["arms"]["B8"]) == {"sources", "E_baseline_h_E_per_atom_tau"}
              and [x["seed"] for x in pj["arms"]["B8"]["sources"]] == [c for c, _ in sel["pilot"]]
              and all(set(x) == {"seed", "S", "S_z"} for x in pj["arms"]["B8"]["sources"]))
        check("pilot: stopping rule evaluated on the pilot z", rule["B8"] == stop_rule(
            x["S_z"] for x in pj["arms"]["B8"]["sources"]), json.dumps([round(x["S_z"], 1) for x in
                                                                       pj["arms"]["B8"]["sources"]]) + f" → {rule['B8']}")

    # ---- synthetic arms (block data in memory, exp010b.synth_chem), then the rows
    strata = [s for _, s in main]

    def synth_arm(name, arm, ells, Ss, e_art=0.0, noise=1.0):
        rng = np.random.Generator(np.random.PCG64(zlib.crc32(name.encode())))
        chems = []
        for i, ((c, s), ell, S) in enumerate(zip(main, ells, Ss)):
            D, E = X.synth_chem(c, ell, S, rng, area, L, e_artefact=e_art, noise=noise)
            chems.append({"seed": c, "stratum": s, "D": D, "E": E})
        res, _ = analyze_arm(arm, chems, sizes, area, L)
        st = res["status"]
        print(f"       {name}: ℓ̂ {st['ell']:.2f} [{st['ell_lo']:.2f}, {st['ell_hi']:.2f}] G1 {st['g1_pass']} "
              f"det {st['n_detected']} medS {st['median_S']:.2f} elig {st['eligible']} qual {st['qualifies']} "
              f"amb {st['ambiguous']}")
        return st

    n = len(main)
    Sr = list(np.linspace(6.0, 20.0, n))
    Sh = list(np.linspace(10.0, 24.0, n))
    short = synth_arm("A8 short ℓ = 2", "A8", [2.0] * n, Sh)
    longA = synth_arm("A8 long ℓ = 14, ½ noise", "A8", [14.0] * n, Sh, noise=0.5)
    shortB = synth_arm("B8 short ℓ = 2", "B8", [2.0] * n, Sh)
    longB = synth_arm("B8 long ℓ = 14, ½ noise", "B8", [14.0] * n, Sh, noise=0.5)
    check("long ℓ = 14 qualifies in both arms", longA["qualifies"] and longB["qualifies"])
    check("short ℓ = 2 is eligible, not qualifying, not ambiguous",
          all(x["eligible"] and not x["qualifies"] and not x["ambiguous"] for x in (short, shortB)))
    nullG1 = synth_arm("null arm (no drive, null E)", "B8", [2.0] * n, [0.0] * n)
    check("null arm: G1 passes", nullG1["g1_pass"])
    check("null arm: not eligible (no sources)", not nullG1["eligible"] and nullG1["n_detected"] < 9)
    artA = synth_arm("A8 E artefact 30 %", "A8", [14.0] * n, Sr, e_art=0.3)
    check("E artefact: G1 fails", not artA["g1_pass"])
    weakS = synth_arm("A8 ℓ = 14, small sources (S ≈ 1.5)", "A8", [14.0] * n, list(np.linspace(1.0, 2.0, n)), noise=0.02)
    check("small sources: detected but median S < 2.5 → not eligible",
          weakS["n_detected"] >= 9 and weakS["median_S"] < MIN_MEDIAN_S and not weakS["eligible"])
    few = synth_arm("A8 ℓ = 14, 4 of 12 without a source", "A8", [14.0] * n, [0.0] * 4 + Sh[4:], noise=0.5)
    check("4 undetected sources → 8/12 < 9 → not eligible", few["n_detected"] == 8 and not few["eligible"])
    amb = synth_arm("B8 ℓ = 4.5, 3× noise, strong sources", "B8", [4.5] * n, [2 * x for x in Sh], noise=3.0)
    check("ℓ = 4.5 with 3× noise is ambiguous (eligible, ℓ_lo < ℓ_S ≤ ℓ_hi)", amb["ambiguous"])

    def row(name, st, expect, a6=None, ext=None, **kw):
        d = decide(st, a6, ext)
        good = d["row"] == expect and all(d.get(k) == v for k, v in kw.items())
        check(f"row {expect}: {name}", good, json.dumps({k: d.get(k) for k in ("row", "adopt", "arm", "arms", "note",
                                                                                 "best_arm")}))
        return d

    d = row("A8 G1 fails", {"A8": artA, "B8": shortB}, 1, arms=["A8"])
    check("row 1: provisional decision treats the failing arm as not qualifying",
          d["provisional_if_unfixable"]["row"] == 4)
    d = row("A8 G1 fails, B8 qualifies", {"A8": artA, "B8": longB}, 1)
    check("row 1 provisional → row 3 (B8)", d["provisional_if_unfixable"]["row"] == 3)
    row("A8 qualifies, A6 not yet run", {"A8": longA, "B8": shortB}, 2, adopt=None)
    row("A8 qualifies, A6 qualifies → adopt A6", {"A8": longA, "B8": longB}, 2, a6=longA, adopt="A6")
    row("A8 qualifies, A6 does not → adopt A8", {"A8": longA, "B8": shortB}, 2, a6=short, adopt="A8")
    row("A8 does not, B8 qualifies → adopt B8", {"A8": short, "B8": longB}, 3, adopt="B8")
    row("both short", {"A8": short, "B8": shortB}, 4)
    row("long reach with small sources does not qualify", {"A8": weakS, "B8": shortB}, 4)
    row("long reach with 8/12 sources does not qualify", {"A8": few, "B8": shortB}, 4)
    row("best arm (B8) ambiguous → extension for B8", {"A8": short, "B8": amb}, 5, arm="B8")
    row("extension: B8 still ambiguous on 24 → row 4", {"A8": short, "B8": amb}, 4, ext={"B8": amb})
    row("extension: B8 qualifies on 24 → row 3", {"A8": short, "B8": amb}, 3, ext={"B8": longB}, adopt="B8")
    row("extension: A8 qualifies on 24 → row 2", {"A8": {**amb}, "B8": short}, 2, ext={"A8": longA})
    # a non-best ambiguous arm: row 5 looks at the best arm only (README as written); flagged in the decision
    hiA = {**short, "eligible": True, "ambiguous": False, "qualifies": False, "ell": 4.4, "ell_lo": 4.2, "ell_hi": 4.6}
    loB = {**short, "eligible": True, "ambiguous": True, "qualifies": False, "ell": 3.0, "ell_lo": 1.5, "ell_hi": 5.0}
    d = row("non-best arm ambiguous, best arm not → row 4 (gap noted)", {"A8": hiA, "B8": loB}, 4)
    check("row 4 records the ambiguous non-best arm", "B8" in d.get("note", ""))

    # ---- tie-break (README "Tie-break"): medians within < 0.1σ → larger ℓ_hi; ℓ_hi within < 0.1σ → A8
    def st_(ell, lo, hi, elig=True):
        return {"g1_pass": True, "eligible": elig, "qualifies": elig and lo >= X.ELL_S,
                "ambiguous": elig and lo < X.ELL_S <= hi, "ell": ell, "ell_lo": lo, "ell_hi": hi}
    check("best arm: larger median wins (B8 by 0.5σ)", best_arm({"A8": st_(3.0, 2, 5), "B8": st_(3.5, 2, 4)}) == "B8")
    check("tie-break: medians within 0.1σ → larger ℓ_hi (B8)",
          best_arm({"A8": st_(3.0, 2, 5.0), "B8": st_(3.05, 2, 5.5)}) == "B8")
    check("tie-break: medians within 0.1σ → larger ℓ_hi (A8, smaller median)",
          best_arm({"A8": st_(3.0, 2, 5.5), "B8": st_(3.09, 2, 5.0)}) == "A8")
    check("tie-break: ℓ_hi also within 0.1σ → A8",
          best_arm({"A8": st_(3.0, 2, 5.0), "B8": st_(3.05, 2, 5.05)}) == "A8")
    check("best arm: only eligible arms count", best_arm({"A8": st_(1.0, 0.5, 2), "B8": st_(9, 2, 20, False)}) == "A8")
    check("best arm: none eligible → None", best_arm({"A8": st_(1, 0.5, 2, False), "B8": st_(9, 2, 20, False)}) is None)
    d = decide({"A8": st_(3.0, 2.0, 5.0), "B8": st_(3.05, 2.5, 5.05)})
    check("row 5 with a tie → the A8 extension", d["row"] == 5 and d["arm"] == "A8", json.dumps(d)[:80])
    d = decide({"A8": st_(3.0, 2.0, 4.6), "B8": st_(3.05, 2.5, 5.5)})
    check("tie on medians, B8 larger ℓ_hi but A8 not ambiguous → B8 extension (row 5)",
          d["row"] == 5 and d["arm"] == "B8")

    # ---- the pilot stopping rule
    check("stop rule: z ≥ 5 → unchanged", stop_rule([9.0, 6.0]) == {"window_tau": 300, "burnin_tau": 200})
    check("stop rule: z < 5 → 600 τ", stop_rule([9.0, 4.0])["window_tau"] == 600)
    check("stop rule: z < 2.5 → 1200 τ", stop_rule([2.0, 7.0])["window_tau"] == 1200)
    check("stop rule: z < −3 → burn-in 400 τ", stop_rule([-4.0, 7.0]) == {"window_tau": 1200, "burnin_tau": 400})

    # ---- Stage 2 flag: both |z| > 3 and the effect-size floor
    lc = {"org": {"mean_size": {"z": -3.9, "growth": -0.028}, "n_distinct": {"z": 0.5, "growth": 0.3},
                  "largest_molecule": {"z": 1.0, "growth": 1.0}}}
    check("Stage 2: exp-010b D2 case (z = −3.9, |Δ| = 0.028 < 0.25) does not flag", not any(stage2_flags(lc).values()))
    lc["org"]["n_distinct"] = {"z": 4.0, "growth": 1.5}
    check("Stage 2: |z| > 3 and |Δ| ≥ 1 distinct molecule flags", stage2_flags(lc)["n_distinct"])
    lc["org"]["largest_molecule"] = {"z": 2.0, "growth": 5.0}
    check("Stage 2: big effect with |z| ≤ 3 does not flag", not stage2_flags(lc)["largest_molecule"])
    # the Stage 2 windows and block count through exp010b.long_check, on exp-010b's own (base) long runs
    dD, dE = RUNS / "exp-010b-long-c1015-D", RUNS / "exp-010b-long-c1015-E"
    if X.run_done(dD, START_STEP + STAGE2_STEPS) and X.run_done(dE, START_STEP + STAGE2_STEPS):
        an = X.Analysis([], area=area, L=L, quiet=True)
        lc = X.long_check(dD, dE, an, early=STAGE2_EARLY, late=STAGE2_LATE, nblocks=STAGE2_NBLOCKS)
        z = lc["org"]["mean_size"]
        check("Stage 2 rule on exp-010b's c1015 long run (base constants): D2's mean-size change is below the floor",
              not stage2_flags(lc)["mean_size"],
              f"Δ {z['growth']:+.3f}, z {z['z']:+.2f}; flags {stage2_flags(lc)}; ℓ̂ early "
              f"{lc['ell']['early']['ell']:.2f} late {lc['ell']['late']['ell']:.2f}")

    # ---- G1 calibration on null twins under the arm seeds (full mode)
    if not quick:
        fails = 0
        for k in range(20):
            rng = np.random.Generator(np.random.PCG64(4242 + k))
            chems = []
            for (c, s), S in zip(main, Sh):
                D, E = X.synth_chem(c, 3.0, S, rng, area, L)
                chems.append({"seed": c, "stratum": s, "D": D, "E": E})
            fails += not analyze_arm("A8", chems, sizes, area, L)[0]["status"]["g1_pass"]
        check("G1 false-fail rate on null twins ≤ 10 % (20 trials)", fails <= 2, f"{fails}/20")
    print(f"selftest {'PASSED' if ok else 'FAILED'} ({time.time() - t0:.0f}s)")
    return ok


# ============================================================================ CLI
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("precheck")
    p.add_argument("--out", default=str(RUNS / "exp-012a-precheck"))
    p.add_argument("--chem", type=int, default=1111)
    p = sub.add_parser("selftest")
    p.add_argument("--quick", action="store_true", help="skip the G1 calibration loop")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=["pilot", "main", "a6", "extension", "stage2"])
    p.add_argument("--arm", action="append", choices=list(ARMS))
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--window-tau", type=int, default=WINDOW_TAU, help="D window and E length (stopping rule)")
    p.add_argument("--burnin-tau", type=int, default=BURNIN_TAU, help="D burn-in (stopping rule)")
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--arm", action="append", choices=list(ARMS))
    p.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "precheck":
        sys.exit(0 if cmd_precheck(a.out, a.chem) else 1)
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest(a.quick) else 1)
    elif a.cmd == "run":
        sys.exit(0 if cmd_run(a.set, a.arm, a.jobs, a.burnin_tau, a.window_tau) else 1)
    elif a.cmd == "status":
        print(STATUS.read_text() if STATUS.exists() else "no runner status")
    elif a.cmd == "analyze":
        cmd_analyze(a.arm, a.pilot, a.out)


if __name__ == "__main__":
    main()
