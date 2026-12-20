"""exp-012b "Track A existence proof: does the excited-state carrier deliver vent energy beyond the vents?" on the GPU
engine, as preregistered in lab/experiments/exp-012b-carrier-trackA/README.md (spec v0.3-draft, ADR-0022 + A1 law on).

    PY=oracle/.venv/bin/python        # build and smoke need the oracle (numba); run/analyze/selftest only numpy
    $PY engine/tools/exp012b.py build                       # Track A exports, 3 arms × run seeds 1–4 (oracle; CPU)
    $PY engine/tools/exp012b.py smoke                       # GPU: 20 τ D seed 1, export + histogram parse, steps/s
    $PY engine/tools/exp012b.py selftest [--quick]          # synthetic known-answer tests (no GPU)
    $PY engine/tools/exp012b.py run --set pilot|main|extend [--jobs 4] [--window-tau 600]   # GPU, resumable
    $PY engine/tools/exp012b.py status
    $PY engine/tools/exp012b.py analyze [--pilot] [--no-extension] [--out DIR]             # result.json + media/
    $PY engine/tools/exp012b.py analyze --components     # README Deviation D1 → result_components.json, components.png
    $PY engine/tools/exp012b.py analyze --use-flux       # README Deviation D2 → result_useflux.json, use_flux.png

GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox, under `caffeinate -i`.

Reuse (README "Measurements": "exactly as exp-010b"): the K0 model and fit (exp010b.model_matrix, fit_ell), the bin
geometry (bin_edges, bin_areas, fit_bins), ℓ_S, the plain-reaction histogram reader (load_run: nominal bond heat
Σ B·(Form − Break − Swap lost + Swap gained) per bin, atom/degree/bond-energy profiles), the G1 construction (E-twin
vent uptake and near release against their bootstrap SE, |z| ≤ z_0.995) and the job runner (run_jobs).

Runs (README "Setup"): designed chemistry "exp-012b carrier" (K = 3: X, A, C), N = 10⁴, L = 158.11, 4 vents R_v = 8 at
the quarter points, G_x = 10 set explicitly (ADR-0022 A1), every other constant v0.2.3. Start: the oracle's own initial
state (world.initial_state: INIT-stream site permutation of a jittered square lattice; all ground, no bonds).
  D   law on,  T_v = 3   runs/exp-012b-exports/D-s<seed>   -> runs/exp-012b-D-s<seed>
  E   law on,  T_v = 1   runs/exp-012b-exports/E-s<seed>   -> runs/exp-012b-E-s<seed>
  D0  law off, T_v = 3   runs/exp-012b-exports/D0-s<seed>  -> runs/exp-012b-D0-s<seed>
  burn-in 400 τ + window 600 τ (24 × 25 τ histogram blocks); sidecar exp012b-run.json records both.
  extend (row 4): every run continued from its final state by one more window -> runs/exp-012b-<arm>-s<seed>-ext
  D_X (descriptive): 50 τ motion-only (--no-reactions) continuation of each D final state with a position snapshot
  every τ -> runs/exp-012b-D-s<seed>-msd. (README: "the motion-only rerun of the last 50 τ"; there is no saved state 50 τ
  before the end, so the 50 τ after it are used; free X atoms only.)

Observable (README "Measurements"), per 25 τ block and 0.4 σ distance bin:
  H = Σ_pairs B_ab·(net bond change)_ab + Σ_t E*_t·(net excitation change)_t
    plain §6.2 Form/Break/Swap: exp010b.load_run (pair-resolved, exact)
    excitation term: Σ_kinds xes (flip up, flip down, coupled Form, coupled Break): Δ(Σ e·E*), exact fixed point
    coupled-move bond term: + B_bj per coupled Form, − B_bj per coupled Break, from the engine's "xpair" field
      ([2][K·K][bin], cumulative coupled Form/Break counts by the bonded pair's types lo·K+hi): exact.
      Fallback for runs without xpair (engines before 2026-12-20; not used by exp-012b): "pair-mix" mode, each run's
      own coupled-event pair mix from final_state/events.json applied to every bin (exact in total, approximate per
      bin), with the ℓ at the two extremes (every coupled bond at min B, at max B) as a sensitivity bracket.
  Excited atom-time (τ_eff, excited fraction): the profile's "exc" field ([vent][type][bin] excited atoms summed over
  the profile samples, like "atoms"): exact. Fallback without it: inferred from the X flip-down counts and the §6.7
  flip rate k↓(T) = k_att·½·e^{−G_x/T}. Cross-checks: metrics.csv n_excited_t0 (global) and the final snapshots.
  X-type split of each kind's counts from xes (E*_X = 5, E*_A = E*_C = 20).
  X–A bonds per bin from the profile: with B_XA = 3 and every other B = 4 and valence 1, Σ_t∈{X,A} (4·deg_t − ebond_t)
  counts X–A bond ends exactly.

Statistics (README "Pooling over seeds"): one baseline h_E = Σ H_E / Σ (atoms · τ) over the 4 E windows; S, release
profile p(d), K0 fit ℓ from the sums over the 4 D seeds; 10 000 bootstrap replicates (PCG64 seed 12021) resampling
(seed, 100 τ block) pairs jointly for D and E; ℓ_lo, ℓ_hi = 2.5 / 97.5 % percentiles; G1 from E as exp-010b.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
import zlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp010b as X  # noqa: E402  (the measurement, reused unchanged)

REPO, BIN = X.REPO, X.BIN
RUNS = X.RUNS
EXP_DIR = REPO / "lab" / "experiments" / "exp-012b-carrier-trackA"
EXPORTS = RUNS / "exp-012b-exports"
LOG_ROOT = RUNS / "exp-012b-logs"
STATUS = RUNS / "exp-012b-runner.json"
SMOKE_DIR = RUNS / "exp-012b-smoke"
SIDECAR = "exp012b-run.json"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ============================================================================ preregistered constants (one block)
# README "Setup", "Measurements", "Pass / fail thresholds", "Pilot and stopping rule". Edit here only.
N_ATOMS = 10_000
DENSITY = 0.4                              # L = sqrt(N / density) rounded to f32 = 158.11
TYPES = ("X", "A", "C")                    # type index 0 carrier, 1 acceptor, 2 catalyst
FRACTIONS = (0.4, 0.4, 0.2)
VALENCE = (1, 1, 1)
ESTAR = (5.0, 20.0, 20.0)                  # kT0
B_XA, B_OTHER = 3.0, 4.0                   # every pair other than X–A: +4
LAM_C_XA = 3.0                             # λ_C(X, A) = λ_C(A, X); every other λ = 0
EPS = 0.0                                  # all contact ε
LABEL = "exp-012b carrier"
G_X = 10.0                                 # ADR-0022 A1, set explicitly in every export (physics_overrides)
PHYS_V023 = {"k_att": 100.0, "dt": 0.001, "G0": 4.0, "G0s": 3.0, "kappa0": 3.0}   # asserted, not set
R_V = 8.0
VENT_AT = ((0.25, 0.25), (0.75, 0.25), (0.25, 0.75), (0.75, 0.75))
ARMS = ("D", "E", "D0")
T_V = {"D": 3.0, "E": 1.0, "D0": 3.0}
LAW = {"D": True, "E": True, "D0": False}
SEEDS = (1, 2, 3, 4)
PILOT_RUNS = (("D", 1), ("E", 1))
BURNIN_TAU = 400
WINDOW_TAU = 600                           # 1200 if the pilot stopping rule fires (run --window-tau 1200)
HIST_BLOCK_TAU = X.HIST_EVERY // 1000      # 25 τ histogram blocks
BOOT_BLOCK_TAU = 100                       # bootstrap unit: (seed, 100 τ block)
N_BOOT = 10_000
BOOT_SEED = 12021
ELL_S = X.ELL_S                            # 4.7 σ
SOURCE_Z = 3.0
Z_G1 = 2.5758293035489004                  # 99 % two-sided
PILOT_Z_DOUBLE = 5.0                       # z < 5 for pilot seed 1 → the window doubles
PILOT_TAU_EFF_MIN = 20.0                   # τ_eff < 20 τ: noted, the experiment still runs
TAU_EFF_PRED = 70.0                        # README "Hypothesis"
BULK_D = 15.0                              # bulk: d > 15 σ
USE_BANDS = ((5.0, 15.0), (2.0, 8.0))      # X–A excess bands in d (the first is the README's secondary)
VENT_CORE_R = 0.8 * R_V                    # "in the vent": r ≤ 0.8 R_v, where T = T_v exactly (§7.1)
MSD_TAU = 50
MSD_EVERY = 1000                           # steps between snapshots (1 τ)
MSD_FIT_LAGS = (5, 25)                     # τ, linear fit of MSD(lag)
SMOKE_TAU = 20
SMOKE_HIST_EVERY = 5000                    # smoke only: 4 histogram blocks in 20 τ
TAU_X_FLIP = 2.0 / (PHYS_V023["k_att"] * math.exp(-G_X))   # flip-only lifetime 1/(k_att·½·e^{−G_x}) ≈ 440 τ
Q32 = 2.0 ** 32
KIND_NAMES = ("form", "break", "swap", "flip_up", "flip_down", "coupled_form", "coupled_break")

ACTIONS = {
    1: "G1 fails: fix the pipeline once and re-analyse (Deviations). If it can't be fixed, the result is "
       "uninterpretable: report it and redesign.",
    2: "Reach: ADR-0022 accepted (spec v0.3 written; Ember review of the acceptance). Next: preregister exp-012c, "
       "Track B reach and organisation at ≥ 5000 τ (exp-010b modifier).",
    3: "Short: not accepted as is. Diagnose with the descriptive split (τ_eff against 70 τ, D_X, flip against coupled "
       "loss), then 3a / 3b / 3c by hand as in the README (not automated).",
    4: "Ambiguous: double the window, same seeds continued (run --set extend), and apply the same table once. "
       "Still ambiguous → row 3.",
}


# ============================================================================ chemistry, world, exports
def designed_chemistry():
    """README "Setup": the Track A chemistry dict in oracle Chemistry.from_config's "designed" format."""
    K = len(TYPES)
    B = [[B_OTHER] * K for _ in range(K)]
    B[0][1] = B[1][0] = B_XA
    lam = [[[0.0] * K for _ in range(K)] for _ in range(K)]
    lam[2][0][1] = lam[2][1][0] = LAM_C_XA
    return {"designed": {"valence": list(VALENCE), "fractions": list(FRACTIONS), "eps": [[EPS] * K for _ in range(K)],
                         "B": B, "lam": lam, "Estar": list(ESTAR), "label": LABEL}}


def box_L():
    return float(np.float32(math.sqrt(N_ATOMS / DENSITY)))


def vents_for(T, L):
    return [{"x": a * L, "y": b * L, "R": R_V, "T": float(T)} for a, b in VENT_AT]


def export_dir(arm, seed):
    return EXPORTS / f"{arm}-s{seed}"


def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def min_pair_distance(pos, L, chunk=500):
    best = np.inf
    for i in range(0, len(pos), chunk):
        d = pos[i:i + chunk, None, :] - pos[None, :, :]
        d -= L * np.round(d / L)
        r2 = (d ** 2).sum(-1)
        for k in range(r2.shape[0]):
            r2[k, i + k] = np.inf
        best = min(best, float(r2.min()))
    return math.sqrt(best)


def build_export(arm, seed, out):
    """README "Setup", "Start": oracle Simulation with the designed chemistry, G_x = 10 in physics_overrides, the
    arm's vents and law flag; the oracle's initial state (INIT stream; no bonds; all ground); f32-exact positions."""
    import ark_export as ax
    from ark_oracle.simulation import Simulation
    L = ax.f32_box(N_ATOMS, DENSITY)
    assert L == box_L() and abs(L - 158.11) < 0.005, L
    vents = vents_for(T_V[arm], L)
    cfg = ax.make_config(N_ATOMS, L, 0, seed, vents, chemistry=designed_chemistry(), overrides={"G_x": G_X},
                         law_excitation=LAW[arm])
    sim = Simulation(cfg)
    ph = sim.phys
    assert ph.G_x == G_X, ph.G_x
    for k, v in PHYS_V023.items():
        assert getattr(ph, k) == v, (k, getattr(ph, k))
    assert abs(ph.p_att_eff - 0.1) < 1e-15
    assert sim.chem.track == "A" and LABEL in sim.chem.label
    assert list(sim.initial_counts) == [4000, 4000, 2000], sim.initial_counts
    Bt = np.full((3, 3), B_OTHER)
    Bt[0, 1] = Bt[1, 0] = B_XA
    assert np.array_equal(sim.Btab, Bt) and np.all(sim.eps == EPS)
    lam = np.zeros((3, 3, 3))
    lam[2, 0, 1] = lam[2, 1, 0] = LAM_C_XA
    assert np.array_equal(sim.lam, lam)
    assert bool(sim.law_x) == LAW[arm]
    if LAW[arm]:
        assert list(sim.Estar) == list(ESTAR) and abs(sim.p_x - 0.1) < 1e-15
        assert not np.any(sim.e)
    assert np.all(sim.bonds < 0)
    sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
    sim._refresh()
    sim.U0 = sim.recompute_U()
    dmin = min_pair_distance(sim.pos, L)
    assert dmin > 1.0, f"overlap: min distance {dmin}"
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    ax.write_bin(tmp / "pos.f64", sim.pos, "<f8")
    ax.write_bin(tmp / "types.i32", sim.types, "<i4")
    ax.write_bin(tmp / "bonds.i32", sim.bonds, "<i4")
    ax.write_excited(tmp, sim)
    meta = ax.export_meta(sim, 0, vents, {"density": DENSITY, "pre_steps": 0, "has_forces": False, "traj": [],
                                          "experiment": "exp-012b", "arm": arm, "condition": arm,
                                          "track": "A (designed, labelled)", "min_pair_distance": dmin})
    assert meta["physics"]["G_x"] == G_X and meta["physics_overrides"]["G_x"] == G_X
    assert meta["Estar"] == list(ESTAR)
    ax.write_meta(tmp / "meta.json", meta)
    out = pathlib.Path(out)
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    return {"arm": arm, "seed": seed, "dir": str(out), "L": L, "min_pair_distance": dmin,
            "pos_sha256": sha(out / "pos.f64"), "law": LAW[arm], "T_v": T_V[arm]}


def cmd_build(arms=ARMS, seeds=SEEDS, force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep = []
    for s in seeds:
        ref = None
        for arm in arms:
            d = export_dir(arm, s)
            if (d / "meta.json").exists() and not force:
                r = {"arm": arm, "seed": s, "dir": str(d), "pos_sha256": sha(d / "pos.f64"), "existing": True}
            else:
                t0 = time.time()
                r = build_export(arm, s, d)
                r["seconds"] = round(time.time() - t0, 1)
            # D, E and D0 of one run seed start from the same state (README "Start")
            st = (sha(d / "pos.f64"), sha(d / "types.i32"), sha(d / "bonds.i32"))
            if ref is None:
                ref = st
            elif st != ref:
                raise SystemExit(f"seed {s}: {arm} initial state differs from the other arms")
            rep.append(r)
            print(json.dumps(r), flush=True)
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "chemistry": designed_chemistry(), "G_x": G_X, "exports": rep},
                                                   indent=1))
    return rep


# ============================================================================ runs
def run_id(arm, seed, kind="main"):
    return {"main": f"exp-012b-{arm}-s{seed}", "ext": f"exp-012b-{arm}-s{seed}-ext",
            "msd": f"exp-012b-{arm}-s{seed}-msd"}[kind]


def plan(which, window_tau=WINDOW_TAU, burnin_tau=BURNIN_TAU):
    """README "Setup", "Pilot", row 4. main/pilot runs: burn-in + window from step 0; extend: one more window."""
    if which == "pilot":
        pairs = list(PILOT_RUNS)
    elif which in ("main", "extend"):
        pairs = [(a, s) for s in SEEDS for a in ARMS]
    else:
        raise SystemExit(f"unknown set {which}")
    burn, win = int(burnin_tau * 1000), int(window_tau * 1000)
    out = []
    for arm, s in pairs:
        if which == "extend":
            out.append({"id": run_id(arm, s, "ext"), "arm": arm, "seed": s, "set": which, "kind": "ext",
                        "start_step": burn + win, "steps": win, "burnin_steps": 0, "window_steps": win,
                        "state": str(RUNS / run_id(arm, s) / "final_state"), "parent": run_id(arm, s)})
        else:
            out.append({"id": run_id(arm, s), "arm": arm, "seed": s, "set": which, "kind": "main",
                        "start_step": 0, "steps": burn + win, "burnin_steps": burn, "window_steps": win,
                        "state": str(export_dir(arm, s))})
    return out


def msd_plan(seeds=SEEDS, root=None):
    root = root or RUNS
    out = []
    for s in seeds:
        parent = root / run_id("D", s)
        sc = read_sidecar(parent)
        if sc is None:
            continue
        out.append({"id": run_id("D", s, "msd"), "arm": "D", "seed": s, "set": "msd", "kind": "msd",
                    "start_step": sc["start_step"] + sc["steps"], "steps": MSD_TAU * 1000, "burnin_steps": 0,
                    "window_steps": MSD_TAU * 1000, "state": str(parent / "final_state"), "parent": run_id("D", s)})
    return out


def engine_cmd(r, out=None, run_id_=None, hist_every=None):
    """exp-010b's observation flags plus the excitation histogram (README "Observation"); msd: motion only."""
    cmd = [str(BIN), "run", "--state", r["state"], "--steps", str(r["steps"]), "--n-obs", str(X.N_OBS),
           "--run-id", run_id_ or r["id"], "--experiment", "exp-012b", "--out", str(out or RUNS)]
    if r["kind"] == "msd":
        return cmd + ["--no-reactions", "--snapshot-every", str(MSD_EVERY), "--no-molecules"]
    return cmd + ["--rxn-hist-width", str(X.HIST_W), "--rxn-hist-bins", str(X.HIST_BINS),
                  "--hist-every", str(hist_every or X.HIST_EVERY), "--profile-every", str(X.PROFILE_EVERY)]


def read_sidecar(rdir):
    try:
        return json.loads((pathlib.Path(rdir) / SIDECAR).read_text())
    except Exception:
        return None


def msd_done(rdir, steps_total):
    p = pathlib.Path(rdir) / "progress.json"
    try:
        pr = json.loads(p.read_text())
    except Exception:
        return False
    return (pr.get("status") == "done" and int(pr.get("step", -1)) == steps_total
            and (pathlib.Path(rdir) / "final_state" / "meta.json").exists()
            and len(glob.glob(str(pathlib.Path(rdir) / "snapshots" / "pos_*.f32"))) >= MSD_TAU)


def is_done(r, root=None):
    rdir = (root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    if sc is None:
        return False
    end = r["start_step"] + r["steps"]
    ok = msd_done(rdir, end) if r["kind"] == "msd" else X.run_done(rdir, end)
    return ok and all(sc.get(k) == r[k] for k in ("arm", "seed", "kind", "start_step", "steps", "burnin_steps",
                                                  "window_steps")) and sc.get("G_x") == G_X


def check_config(r, rdir):
    """The engine must have used the arm's law flag, G_x, E* and vent temperature (README "Setup", "Arms")."""
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    ex = cfg.get("excitation") or {}
    errs = []
    if bool(ex.get("on")) != LAW[r["arm"]]:
        errs.append(f"excitation on = {ex.get('on')}, arm law {LAW[r['arm']]}")
    if LAW[r["arm"]]:
        if ex.get("G_x") != G_X:
            errs.append(f"G_x = {ex.get('G_x')}")
        if [float(v) for v in ex.get("Estar", [])] != list(ESTAR):
            errs.append(f"Estar = {ex.get('Estar')}")
        if abs(float(ex.get("p_x_effective", -1)) - 0.1) > 1e-12 and r["kind"] != "msd":
            errs.append(f"p_x = {ex.get('p_x_effective')}")
    temps = {float(v["T"]) for v in cfg["vents"]}
    if temps != {T_V[r["arm"]]} or len(cfg["vents"]) != 4:
        errs.append(f"vents {cfg['vents']}")
    if cfg.get("type_counts") not in (None, [4000, 4000, 2000]):
        errs.append(f"type_counts {cfg.get('type_counts')}")
    return errs


def cmd_run(which, jobs, window_tau=WINDOW_TAU):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    if window_tau % BOOT_BLOCK_TAU or BURNIN_TAU % HIST_BLOCK_TAU:
        raise SystemExit(f"the window must be a multiple of {BOOT_BLOCK_TAU} τ")
    if which == "extend":
        # one more window: the main runs' own window (read from their sidecars)
        wins = set()
        for a, s in [(a, s) for s in SEEDS for a in ARMS]:
            sc = read_sidecar(RUNS / run_id(a, s))
            if sc is None or not X.run_done(RUNS / run_id(a, s), sc["start_step"] + sc["steps"]):
                raise SystemExit(f"extend: main run {run_id(a, s)} not done")
            wins.add((sc["burnin_steps"], sc["window_steps"]))
        if len(wins) != 1:
            raise SystemExit(f"extend: main runs differ in burn-in/window {wins}")
        burn, win = wins.pop()
        runs = plan("extend", win // 1000, burn // 1000)
    else:
        runs = plan(which, window_tau)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    logf = RUNS / f"exp-012b-{which}.log"
    RUNS.mkdir(parents=True, exist_ok=True)

    def log(msg):
        print(msg, flush=True)
        with open(logf, "a") as f:
            f.write(msg + "\n")

    log(f"[{X.now_iso()}] exp-012b run --set {which} window {window_tau} τ jobs {jobs}: {len(runs)} runs")

    def finish(r):
        rdir = RUNS / r["id"]
        errs = check_config(r, rdir)
        if errs:
            log(f"{r['id']}: config.json does not match the arm ({'; '.join(errs)}); not marked done")
            return
        (rdir / SIDECAR).write_text(json.dumps({
            **{k: r[k] for k in ("arm", "seed", "kind", "set", "start_step", "steps", "burnin_steps", "window_steps",
                                 "state")},
            "parent": r.get("parent"), "G_x": G_X, "law": LAW[r["arm"]], "T_v": T_V[r["arm"]],
            "state_meta_sha256": sha(pathlib.Path(r["state"]) / "meta.json"), "git_commit": X.git_commit(),
            "completed": X.now_iso()}, indent=1))

    ok = X.run_jobs(runs, jobs, engine_cmd, is_done, LOG_ROOT, STATUS, "exp-012b", which, finish=finish, log=log)
    if which in ("pilot", "main"):
        seeds = sorted({r["seed"] for r in runs if r["arm"] == "D"})
        ms = [m for m in msd_plan(seeds) if X.run_done(RUNS / m["parent"], m["start_step"])]
        if ms:
            log(f"[{X.now_iso()}] D_X continuations (motion only, {MSD_TAU} τ): {len(ms)}")
            ok &= X.run_jobs(ms, jobs, engine_cmd, is_done, LOG_ROOT, STATUS, "exp-012b", "msd", finish=finish,
                             log=log)
    return ok


# ============================================================================ loading (README "Measurements")
class MissingRun(Exception):
    pass


class Run12:
    """Block increments of one run (first axis = 25 τ block). H: nominal chemical energy absorbed [b, bin] (kT);
    Hk [b, kind, bin] by KIND_NAMES; xc, xnX, xdu [b, 4, bin] coupled/flip counts (all types; X only) and booked ΔU;
    exc [b, K, bin] mean excited atoms (None unless the profile carries it); A [b, bin]; At, deg, ebond [b, K, bin];
    Hlo/Hhi: H with every coupled bond at min B / max B (pair-mix sensitivity)."""
    ARR = ("H", "Hx", "Hb", "Hk", "xp", "Hlo", "Hhi", "bondc", "xc", "xnX", "xdu", "exc", "A", "At", "deg", "ebond", "tau", "t0")

    def __init__(self, **kw):
        for f in self.ARR:
            setattr(self, f, kw.get(f))
        self.info = kw.get("info", {})

    def select(self, m):
        return Run12(info=self.info, **{f: (None if getattr(self, f) is None else getattr(self, f)[m])
                                        for f in self.ARR})

    def window(self, a, b):
        return self.select((self.t0 >= a - 1e-9) & (self.t0 + self.tau <= b + 1e-9))

    @staticmethod
    def concat(rs):
        out = {}
        for f in Run12.ARR:
            vals = [getattr(r, f) for r in rs]
            out[f] = None if any(v is None for v in vals) else np.concatenate(vals)
        return Run12(info={"parts": [r.info for r in rs]}, **out)


def pair_weights(Bt, K):
    return np.array([Bt[a][b] if a <= b else 0.0 for a in range(K) for b in range(K)])


def coupled_pair_mix(rdir, Bt):
    """B̄ of coupled Forms / Breaks from the run's own events.json (excitation xform_cnt / xbreak_cnt [t_b][t_j][r])."""
    ev = json.loads((pathlib.Path(rdir) / "final_state" / "events.json").read_text()).get("excitation")
    out = {}
    K = len(Bt)
    for name, key in (("form", "xform_cnt"), ("break", "xbreak_cnt")):
        c = np.array(ev[key], dtype=np.float64).reshape(K, K, -1).sum(-1) if ev else np.zeros((K, K))
        n = c.sum()
        out[name] = {"n": int(n), "B_mean": float((c * np.array(Bt)).sum() / n) if n else B_XA,
                     "frac_XA": float((c[0, 1] + c[1, 0]) / n) if n else None,
                     "by_pair": c.astype(int).tolist()}
    return out


def load_run12(rdir):
    """README "Measurements": the observable H per 25 τ block and bin, plus the descriptive fields."""
    rdir = pathlib.Path(rdir)
    R = X.load_run(rdir)                      # plain §6.2 events (nominal B, pair-resolved) + profiles
    cfg = json.loads((rdir / "config.json").read_text())
    h = cfg["rxn_hist"]
    nv, nd, K = h["nvents"], h["nbins"], h["K"]
    lines = [json.loads(s) for s in (rdir / "rxn_hist.jsonl").read_text().splitlines()]
    nl = len(lines)
    meta = json.loads((rdir / "final_state" / "meta.json").read_text())
    Bt = np.array(meta["b"], float)
    wB = pair_weights(Bt, K)
    dpair = np.diff(np.array([x["pair"] for x in lines], dtype=np.int64).reshape(nl, 4, K * K, nd), axis=0)
    nb = nl - 1
    Hk = np.zeros((nb, 7, nd))
    Hk[:, 0] = (wB[None, :, None] * dpair[:, 0]).sum(1)
    Hk[:, 1] = -(wB[None, :, None] * dpair[:, 1]).sum(1)
    Hk[:, 2] = (wB[None, :, None] * (dpair[:, 3] - dpair[:, 2])).sum(1)
    if not np.allclose(Hk[:, :3].sum(1), R.H):
        raise ValueError(f"{rdir}: plain-event split does not add up to exp010b.load_run's H")
    info = {"rdir": str(rdir), "mode_bond": "law off", "mode_exc": "law off"}
    xc = np.zeros((nb, 4, nd))
    xnX = np.zeros((nb, 4, nd))
    xdu = np.zeros((nb, 4, nd))
    Hlo = Hhi = None
    bond_c = np.zeros((nb, nd))
    Hx = np.zeros((nb, nd))
    xp = None                                # [b, Form/Break, pair lo·K + hi, bin] coupled counts (README D2)
    if "xcnt" in lines[0]:
        f = lambda key: np.diff(np.array([x[key] for x in lines], dtype=np.int64).reshape(nl, 4, nv, nd),
                                axis=0).sum(2)
        xc = f("xcnt").astype(float)
        xes = f("xes") / Q32
        xdu = f("xdu") / Q32
        Es = np.array(meta.get("Estar") or cfg["excitation"]["Estar"], float)
        if "xpair" in lines[0]:
            xp = np.diff(np.array([x["xpair"] for x in lines], dtype=np.int64).reshape(nl, 2, K * K, nd), axis=0)
            bF = (wB[None, :, None] * xp[:, 0]).sum(1)
            bB = (wB[None, :, None] * xp[:, 1]).sum(1)
            info["mode_bond"] = "exact (xpair)"
        else:
            mix = coupled_pair_mix(rdir, Bt)
            bF = mix["form"]["B_mean"] * xc[:, 2]
            bB = mix["break"]["B_mean"] * xc[:, 3]
            info["mode_bond"] = "pair-mix (events.json)"
            info["coupled_pair_mix"] = mix
            bmin, bmax = float(Bt.min()), float(Bt.max())
            Hlo, Hhi = bmin * (xc[:, 2] - xc[:, 3]), bmax * (xc[:, 2] - xc[:, 3])
        Hk[:, 3:7] = xes
        Hk[:, 5] += bF
        Hk[:, 6] -= bB
        bond_c = bF - bB
        Hx = xes.sum(1)          # README D1: carrier energy Σ E*·Δe (flips + the E* part of coupled moves)
        # X-type split of every kind from its Δ(Σ e·E*): |es| = E*_X·n_X + E*_hi·n_hi (E*_A = E*_C). Kinds 1, 2
        # (flip down, coupled Form) feed τ_eff and must split into integers; the others are informational.
        if not (len(Es) == 3 and Es[1] == Es[2] and Es[1] != Es[0]):
            raise ValueError(f"{rdir}: the X-type split needs E*_A = E*_C ≠ E*_X, got {Es}")
        n_hi = (np.abs(xes) - Es[0] * xc) / (Es[1] - Es[0])
        frac = np.abs(n_hi - np.round(n_hi))
        if np.any(frac[:, 1:3] > 1e-6) or np.any(np.round(n_hi[:, 1:3]) < 0):
            raise ValueError(f"{rdir}: xes of flip-down / coupled Form inconsistent with the E* of the counted types")
        info["xes_type_split_integer_all_kinds"] = bool(np.all(frac < 1e-6))
        xnX = xc - np.round(n_hi)
        info["mode_exc"] = "inferred (flip-down counts, §6.7 flip rate)"
    exc = None
    prof = [x.get("profile") for x in lines[1:]]
    if "exc" in (prof[0] or {}):
        ns = np.array([p["samples"] for p in prof], float)
        exc = np.array([p["exc"] for p in prof], float).reshape(nb, nv, K, nd).sum(1) / ns[:, None, None]
        info["mode_exc"] = "exact (profile exc)"
    H = Hk.sum(1)
    Hb = Hk[:, :3].sum(1) + bond_c   # README D1: bond energy (plain events + the B part of coupled moves)
    if Hlo is not None:                       # pair-mix sensitivity: H with the coupled bond term at min / max B
        Hlo, Hhi = H - bond_c + Hlo, H - bond_c + Hhi
    info["k_att"] = float(cfg["physics"]["k_att"])
    info["G_x"] = float((cfg.get("excitation") or {}).get("G_x", G_X))
    info["dt"] = float(cfg["dt"])
    return Run12(H=H, Hx=Hx, Hb=Hb, Hk=Hk, xp=xp, Hlo=Hlo, Hhi=Hhi, bondc=bond_c, xc=xc, xnX=xnX, xdu=xdu, exc=exc, A=R.A, At=R.atoms_t, deg=R.deg,
                 ebond=R.ebond, tau=R.tau, t0=R.t0, info=info)


def nominal_energy(state_dir, Bt, Es):
    """Σ_bonds B + Σ e·E* of an export / final_state directory (README "Measurements": nominal chemical energy)."""
    d = pathlib.Path(state_dir)
    ty = np.fromfile(d / "types.i32", "<i4")
    bo = np.fromfile(d / "bonds.i32", "<i4").reshape(len(ty), 4)
    i, k = np.nonzero(bo >= 0)
    j = bo[i, k]
    m = i < j
    eb = float(np.array(Bt)[ty[i[m]], ty[j[m]]].sum())
    e = np.fromfile(d / "e.i8", "i1") if (d / "e.i8").exists() else np.zeros(len(ty), np.int8)
    return eb + float((e * np.array(Es)[ty]).sum())


def closure(rdir, run, state_dir):
    """Σ_blocks Σ_bins H over the whole run vs the nominal chemical energy change start → final state (exact in the
    pair-mix mode too: B̄ comes from the same run's events)."""
    rdir = pathlib.Path(rdir)
    if not ((rdir / "final_state" / "types.i32").exists() and state_dir
            and (pathlib.Path(state_dir) / "types.i32").exists()):
        return None
    meta = json.loads((rdir / "final_state" / "meta.json").read_text())
    Es = meta.get("Estar") or list(ESTAR)
    d_nom = nominal_energy(rdir / "final_state", meta["b"], Es) - nominal_energy(state_dir, meta["b"], Es)
    tot = float(run.H.sum())
    return {"sum_H_kT": tot, "nominal_change_kT": d_nom, "abs_diff": abs(tot - d_nom), "ok": abs(tot - d_nom) < 1e-3}


def load_side(arm, seed, root=None, extended=False):
    """One run's window (README: burn-in then window), optionally followed by its extension's blocks (row 4)."""
    root = root or RUNS
    d = root / run_id(arm, seed)
    sc = read_sidecar(d)
    if sc is None or not X.run_done(d, sc["start_step"] + sc["steps"]):
        raise MissingRun(str(d))
    full = load_run12(d)
    dt = full.info["dt"]
    a = (sc["start_step"] + sc["burnin_steps"]) * dt
    b = a + sc["window_steps"] * dt
    w = full.window(a, b)
    if abs(w.tau.sum() - sc["window_steps"] * dt) > 1e-6:
        raise ValueError(f"{d}: window ({a}, {b}] covers {w.tau.sum()} τ")
    parts = [w]
    info = {"window": [a, b], "burnin_tau": sc["burnin_steps"] * dt, "window_tau": sc["window_steps"] * dt,
            "closure": closure(d, full, sc.get("state")), "extended": False}
    if extended:
        de = root / run_id(arm, seed, "ext")
        se = read_sidecar(de)
        if se is None or not X.run_done(de, se["start_step"] + se["steps"]):
            raise MissingRun(str(de))
        ext = load_run12(de)
        parts.append(ext)
        info["extended"] = True
        info["window"] = [a, b + se["window_steps"] * dt]
        info["closure_ext"] = closure(de, ext, se.get("state"))
    run = Run12.concat(parts) if len(parts) > 1 else w
    run.info = {**full.info, **info}
    return run


def extension_available(root=None, arms=("D", "E")):
    root = root or RUNS
    for a in arms:
        for s in SEEDS:
            de = root / run_id(a, s, "ext")
            se = read_sidecar(de)
            if se is None or not X.run_done(de, se["start_step"] + se["steps"]):
                return False
    return True


# ============================================================================ geometry
def geometry(L=None):
    L = L or X.box_L()
    e = X.bin_edges()
    c = 0.5 * (e[:-1] + e[1:])
    d = c - X.R_E
    area = X.bin_areas(L)
    g = {"L": L, "edges": e, "centre": c, "d": d, "area": area, "G": X.model_matrix(L), "ks": X.fit_bins(),
         "inner": np.where(e[1:] <= X.R_E + 1e-9)[0],
         "near": np.where((e[:-1] >= X.R_E - 1e-9) & (e[1:] <= X.R_E + X.NEAR_D + 1e-9))[0],
         "bulk": np.where(d > BULK_D + 1e-9)[0],
         "core": np.where(e[1:] <= VENT_CORE_R + 1e-9)[0]}
    g["w"] = area[g["ks"]]
    for lo, hi in USE_BANDS:
        g[f"use_{lo:g}_{hi:g}"] = np.where((d >= lo - 1e-9) & (d < hi - 1e-9))[0]
    return g


def T_of_r(r, T_v):
    """§7.1 single-vent profile T0 + (T_v − T0) s(r / R_v) (the other vents are > 39 σ away)."""
    q = np.asarray(r, float) / R_V
    t = np.clip((q - 0.8) / 0.4, 0.0, 1.0)
    s = 1.0 - (3 * t * t - 2 * t ** 3)
    return 1.0 + (T_v - 1.0) * s


def kdown_bins(geo, T_v, k_att, g_x, nsub=40):
    """Area-weighted mean over each bin of the §6.7 flip-down rate k_att·½·e^{−G_x/T(r)} (per τ)."""
    e = geo["edges"]
    u = (np.arange(nsub) + 0.5) / nsub
    out = np.empty(len(e) - 1)
    for k in range(len(e) - 1):
        r = np.sqrt(e[k] ** 2 + u * (e[k + 1] ** 2 - e[k] ** 2))
        out[k] = np.mean(0.5 * k_att * np.exp(-g_x / T_of_r(r, T_v)))
    return out


# ============================================================================ statistics (README "Pooling over seeds")
def to_units(x, per):
    """Sum consecutive groups of `per` 25 τ blocks: (nb, ...) → (nb/per, ...)."""
    x = np.asarray(x)
    if len(x) % per:
        raise ValueError(f"{len(x)} blocks are not a multiple of {per}")
    return x.reshape(len(x) // per, per, *x.shape[1:]).sum(1)


def boot_weights(rng, n_units, nboot=N_BOOT):
    idx = rng.integers(0, n_units, size=(nboot, n_units))
    W = np.zeros((nboot, n_units))
    np.add.at(W, (np.arange(nboot)[:, None], idx), 1.0)
    return W


def lag1(series_by_seed):
    """Pooled lag-1 autocorrelation (each seed's series centred on its own mean)."""
    num = den = 0.0
    for x in series_by_seed:
        x = np.asarray(x, float) - np.mean(x)
        num += float((x[:-1] * x[1:]).sum())
        den += float((x * x).sum())
    return num / den if den > 0 else None


def pooled(D, E, geo, nboot=N_BOOT, seed=BOOT_SEED, H_attr="H"):
    """README "Pooling over seeds": D, E lists of Run12 windows (same seeds, same blocks). Baseline h_E from all E;
    S, p(d), ℓ from the sums over the D seeds; (seed, 100 τ block) bootstrap jointly for D and E; G1 from E."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU
    for d_, e_ in zip(D, E):
        if len(d_.tau) != len(e_.tau) or not np.allclose(d_.tau, e_.tau):
            raise ValueError("D and E windows have different blocks")
    HDl = [getattr(r, H_attr) for r in D]
    HEl = [getattr(r, H_attr) for r in E]
    h = sum(x.sum() for x in HEl) / sum((r.A * r.tau[:, None]).sum() for r in E)
    HDs = [x - h * r.A * r.tau[:, None] for x, r in zip(HDl, D)]
    HEs = [x - h * r.A * r.tau[:, None] for x, r in zip(HEl, E)]
    inner, ks, near, area = geo["inner"], geo["ks"], geo["near"], geo["area"]
    s_series = [x[:, inner].sum(1) / r.tau for x, r in zip(HDs, D)]
    UD = np.concatenate([to_units(x, per) for x in HDs])
    UE = np.concatenate([to_units(x, per) for x in HEs])
    Ut = np.concatenate([to_units(r.tau, per) for r in D])
    T = Ut.sum()
    S = UD[:, inner].sum() / T
    p = -UD[:, ks].sum(0) / (T * area[ks]) / S if S != 0 else np.full(len(ks), np.nan)
    ell, amp = X.fit_ell(p, geo["w"], geo["G"]) if S > 0 else (np.array([0.0]), np.array([0.0]))
    rng = np.random.Generator(np.random.PCG64(seed))
    W = boot_weights(rng, len(Ut), nboot)
    Tb = W @ Ut
    Sb = (W @ UD[:, inner].sum(1)) / Tb
    relb = (W @ -UD[:, ks]) / (Tb[:, None] * area[ks])
    se_S = float(Sb.std(ddof=1))
    z = S / se_S if se_S > 0 else np.inf
    with np.errstate(invalid="ignore", divide="ignore"):
        pb = relb / Sb[:, None]
    ellb, _ = X.fit_ell(np.where(Sb[:, None] > 0, pb, -1.0), geo["w"], geo["G"])
    lo, hi = (float(v) for v in np.quantile(ellb, [X.ALPHA / 2, 1 - X.ALPHA / 2]))
    detected = bool(S > 0 and z >= SOURCE_Z)
    good = Sb > 0
    # G1 (exp-010b): E's baseline-corrected vent uptake and near release, |z| ≤ z_0.995 against the bootstrap SE
    g1 = {}
    for name, x in (("E_vent_uptake", UE[:, inner].sum(1)), ("E_near_release", -UE[:, near].sum(1))):
        pt = x.sum() / T
        se = float(((W @ x) / Tb).std(ddof=1))
        zz = pt / se if se > 0 else 0.0
        g1[name] = {"point_kT_per_tau": float(pt), "se": se, "z": float(zz),
                    "ci99": [float(pt - Z_G1 * se), float(pt + Z_G1 * se)], "pass": bool(abs(zz) <= Z_G1),
                    "relative_to_S": float(pt / S) if S else None}
    g1["pass"] = all(v["pass"] for k, v in g1.items() if isinstance(v, dict))
    return {"h_E_per_atom_tau": float(h), "S": float(S), "S_se": se_S, "S_z": float(z), "source_detected": detected,
            "ell_fit": float(ell[0]), "amp": float(amp[0]),
            "ell": float(ell[0]) if detected else 0.0, "ell_lo": lo if detected else 0.0,
            "ell_hi": hi if detected else 0.0, "ell_ci95_raw": [lo, hi],
            "profile": p.tolist(), "profile_ci95": np.quantile(pb[good], [0.025, 0.975], 0).tolist() if good.sum() > 10
            else None,
            "n_units": int(len(Ut)), "unit_tau": BOOT_BLOCK_TAU, "n_seeds": len(D), "window_tau_per_seed": float(T / len(D)),
            "lag1_autocorr_25tau_source": lag1(s_series), "G1": g1,
            "boot": {"Sb_frac_positive": float(good.mean()), "ell_boot_median": float(np.median(ellb))}}


def decide(st, extended):
    """README "Outcome → action" rows 1–4 (row 3's sub-cases are reported, not automated)."""
    if not st["G1"]["pass"]:
        return {"row": 1, "action": ACTIONS[1]}
    lo, hi = st["ell_lo"], st["ell_hi"]
    if lo >= ELL_S:
        return {"row": 2, "action": ACTIONS[2]}
    if hi < ELL_S:
        why = "source not detected (z < 3): ℓ = 0" if not st["source_detected"] else "ℓ_hi < ℓ_S"
        return {"row": 3, "action": ACTIONS[3], "why": why}
    if extended:
        return {"row": 3, "action": ACTIONS[3], "why": "still ambiguous after the window doubling (row 4 → row 3)"}
    return {"row": 4, "action": ACTIONS[4], "next": "run --set extend, then analyze"}


# ============================================================================ descriptive (not decision inputs)
def excited_time(r, kd):
    """Excited X atom-time per block and bin (atom·τ): exact from the profile, else inferred from flip-downs."""
    if r.exc is not None:
        return r.exc[:, 0] * r.tau[:, None], "exact (profile exc)"
    with np.errstate(divide="ignore", invalid="ignore"):
        return r.xnX[:, 1] / kd[None, :], "inferred: X flip-downs / k↓(T)"


def tau_eff(runs, geo, kd, rng, nboot=N_BOOT):
    """README: τ_eff in the bulk (d > 15 σ) = excited X atom-time / (X flips down + X coupled Forms), split."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU
    b = geo["bulk"]
    et, how = zip(*[excited_time(r, kd) for r in runs])
    Ue = np.concatenate([to_units(x[:, b].sum(1), per) for x in et])
    Ud = np.concatenate([to_units(r.xnX[:, 1][:, b].sum(1), per) for r in runs])
    Uc = np.concatenate([to_units(r.xnX[:, 2][:, b].sum(1), per) for r in runs])
    Ub = np.concatenate([to_units(r.xnX[:, 3][:, b].sum(1), per) for r in runs])
    E_, nd, nc = Ue.sum(), Ud.sum(), Uc.sum()
    out = {"method": how[0], "excited_X_atom_time": float(E_), "n_flip_down_X": int(nd), "n_coupled_form_X": int(nc),
           "n_coupled_break_X": int(Ub.sum()), "tau_eff_pred": TAU_EFF_PRED, "tau_flip_law": TAU_X_FLIP}
    if E_ <= 0 or nd + nc <= 0:
        return {**out, "tau_eff": None}
    W = boot_weights(rng, len(Ue), nboot)
    with np.errstate(divide="ignore", invalid="ignore"):
        tb = (W @ Ue) / (W @ (Ud + Uc))
    tb = tb[np.isfinite(tb)]
    out.update({"tau_eff": float(E_ / (nd + nc)), "tau_eff_ci95": np.quantile(tb, [0.025, 0.975]).tolist(),
                "k_flip_per_tau": float(nd / E_), "k_coupled_per_tau": float(nc / E_),
                "loss_split": {"flip": float(nd / (nd + nc)), "coupled": float(nc / (nd + nc))}})
    return out


def excited_profile(runs, kd):
    et = sum(excited_time(r, kd)[0].sum(0) for r in runs)
    xt = sum((r.At[:, 0] * r.tau[:, None]).sum(0) for r in runs)
    with np.errstate(divide="ignore", invalid="ignore"):
        return et / xt, et, xt


def xa_ends(r):
    """X–A bond ends per block and bin: Σ_{t ∈ X, A} (B_other·deg_t − ebond_t) / (B_other − B_XA) (valence 1)."""
    return ((B_OTHER * r.deg[:, 0] - r.ebond[:, 0]) + (B_OTHER * r.deg[:, 1] - r.ebond[:, 1])) / (B_OTHER - B_XA)


def xa_use(arms, geo, rng, nboot=N_BOOT):
    """README "Secondary (use)": X–A bonds per atom against d for D, E, D0; excess D − E and D0 − E in each band,
    with an independent (seed, 100 τ block) bootstrap per arm."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU
    out = {"profile": {}, "bands": {}}
    boots = {}
    for a, runs in arms.items():
        num = sum(xa_ends(r).sum(0) / 2 for r in runs)
        den = sum(r.A.sum(0) for r in runs)
        with np.errstate(invalid="ignore", divide="ignore"):
            out["profile"][a] = (num / den).tolist()
        Un = np.concatenate([to_units(xa_ends(r) / 2, per) for r in runs])
        Ua = np.concatenate([to_units(r.A, per) for r in runs])
        boots[a] = (Un, Ua, boot_weights(rng, len(Un), nboot))
    for lo, hi in USE_BANDS:
        bins = geo[f"use_{lo:g}_{hi:g}"]
        pt, bs = {}, {}
        for a, (Un, Ua, W) in boots.items():
            pt[a] = Un[:, bins].sum() / Ua[:, bins].sum()
            bs[a] = (W @ Un[:, bins].sum(1)) / (W @ Ua[:, bins].sum(1))
        band = {"d_range": [lo, hi], "per_atom": {a: float(v) for a, v in pt.items()}}
        for a in ("D", "D0"):
            if a in pt and "E" in pt:
                x = bs[a] - bs["E"]
                band[f"{a}_minus_E"] = {"point": float(pt[a] - pt["E"]),
                                        "ci95": np.quantile(x, [0.025, 0.975]).tolist()}
        out["bands"][f"[{lo:g},{hi:g})"] = band
    return out


def flux_profiles(runs, geo):
    """Per-kind nominal heat absorbed per σ² per τ (pooled), and the exact booked ΔU of the excitation kinds."""
    T = sum(r.tau.sum() for r in runs)
    with np.errstate(invalid="ignore", divide="ignore"):      # bins beyond the farthest point have zero area
        Hk = sum(r.Hk.sum(0) for r in runs) / (T * geo["area"])
        xdu = sum(r.xdu.sum(0) for r in runs) / (T * geo["area"])
    Hk, xdu = np.where(geo["area"] > 0, Hk, 0.0), np.where(geo["area"] > 0, xdu, 0.0)
    return {"kinds": {k: Hk[i].tolist() for i, k in enumerate(KIND_NAMES)},
            "excitation_booked_dU": {k: xdu[i].tolist() for i, k in enumerate(KIND_NAMES[3:])},
            "units": "kT per σ² per τ, by bin (r = distance to the nearest vent centre)"}


def snapshot_check(arm, seed, geo, root=None):
    """Final-state snapshot of one run: excited X counts in the vent core and the bulk (independent of the inference)."""
    d = (root or RUNS) / run_id(arm, seed) / "final_state"
    if not (d / "e.i8").exists():
        return None
    meta = json.loads((d / "meta.json").read_text())
    ty = np.fromfile(d / "types.i32", "<i4")
    pos = np.fromfile(d / "pos.f64", "<f8").reshape(len(ty), 2)
    e = np.fromfile(d / "e.i8", "i1")
    L = meta["l"]
    r = np.full(len(ty), np.inf)
    for v in meta["vents"]:
        dx = pos[:, 0] - v[0]
        dy = pos[:, 1] - v[1]
        dx -= L * np.round(dx / L)
        dy -= L * np.round(dy / L)
        r = np.minimum(r, np.hypot(dx, dy))
    x = ty == 0
    core = r <= VENT_CORE_R
    bulk = r - X.R_E > BULK_D
    return {"core_X": int((x & core).sum()), "core_X_excited": int((x & core & (e != 0)).sum()),
            "bulk_X": int((x & bulk).sum()), "bulk_X_excited": int((x & bulk & (e != 0)).sum()),
            "all_X_excited": int((x & (e != 0)).sum()), "excited_non_X": int((~x & (e != 0)).sum())}


def metrics_check(arm, seed, run, kd, root=None):
    """Global check of the excited-time inference: window mean of metrics.csv n_excited_t0 against Σ_bins inferred."""
    import csv
    p = (root or RUNS) / run_id(arm, seed) / "metrics.csv"
    if not p.exists():
        return None
    rows = list(csv.DictReader(open(p)))
    if not rows or "n_excited_t0" not in rows[0]:
        return None
    a, b = run.info["window"]
    t = np.array([float(x["time"]) for x in rows])
    n = np.array([float(x["n_excited_t0"]) for x in rows])
    m = (t > a + 1e-9) & (t <= b + 1e-9)
    et, how = excited_time(run, kd)
    inferred = float(et.sum() / run.tau.sum())
    return {"metrics_mean_excited_X": float(n[m].mean()) if m.any() else None, "profile_mean_excited_X": inferred,
            "method": how, "ratio": float(inferred / n[m].mean()) if m.any() and n[m].mean() > 0 else None}


def d_x(seed, root=None):
    """D_X (README "Descriptive"): MSD of the free X atoms over the 50 τ motion-only continuation, linear fit of
    MSD(lag) = 4 D lag + c over lags 5–25 τ, all time origins."""
    root = root or RUNS
    d = root / run_id("D", seed, "msd")
    sc = read_sidecar(d)
    if sc is None or not msd_done(d, sc["start_step"] + sc["steps"]):
        return None
    files = sorted(glob.glob(str(d / "snapshots" / "pos_*.f32")), key=lambda f: int(f.split("_")[-1][:-4]))
    P = np.array([np.fromfile(f, "<f4").reshape(-1, 2).astype(np.float64) for f in files])
    st = pathlib.Path(sc["state"])
    ty = np.fromfile(st / "types.i32", "<i4")
    b0 = np.fromfile(st / "bonds.i32", "<i4").reshape(len(ty), 4)
    b1 = np.fromfile(d / "final_state" / "bonds.i32", "<i4").reshape(len(ty), 4)
    free = (ty == 0) & np.all(b0 < 0, 1) & np.all(b1 < 0, 1)
    L = json.loads((st / "meta.json").read_text())["l"]
    steps = np.array([int(f.split("_")[-1][:-4]) for f in files])
    dtau = np.diff(steps) / 1000.0
    if not np.allclose(dtau, MSD_EVERY / 1000.0):
        raise ValueError(f"{d}: snapshots not every {MSD_EVERY} steps")
    inc = np.diff(P[:, free], axis=0)
    inc -= L * np.round(inc / L)
    U = np.concatenate([np.zeros((1, free.sum(), 2)), np.cumsum(inc, 0)])
    lags = np.arange(1, len(U) // 2 + 1)
    msd = np.array([((U[k:] - U[:-k]) ** 2).sum(-1).mean() for k in lags])
    tl = lags * MSD_EVERY / 1000.0
    m = (tl >= MSD_FIT_LAGS[0]) & (tl <= MSD_FIT_LAGS[1])
    slope, icpt = np.polyfit(tl[m], msd[m], 1)
    return {"seed": seed, "n_free_X": int(free.sum()), "D_X": float(slope / 4), "intercept": float(icpt),
            "msd_over_4t_at_1tau": float(msd[0] / 4 / tl[0]), "lags_tau": tl.tolist(), "msd": msd.tolist()}


# ============================================================================ analyze
def load_arms(arms, seeds, root, extended):
    out = {}
    for a in arms:
        try:
            out[a] = [load_side(a, s, root, extended and (a in ("D", "E") or extension_available(root, ("D0",))))
                      for s in seeds]
        except MissingRun as e:
            print(f"arm {a}: incomplete ({e})")
    return out


def cmd_pilot(out_dir, root=None):
    """README "Pilot": seed 1, D and E. Only: S and its z, the E baseline, the excited fraction in the vent and in the
    bulk, τ_eff in the bulk with its flip / coupled split. The stopping rule is evaluated on these."""
    geo = geometry()
    try:
        D = [load_side("D", 1, root)]
        E = [load_side("E", 1, root)]
    except MissingRun as e:
        raise SystemExit(f"pilot incomplete: {e}")
    st = pooled(D, E, geo)
    kd = kdown_bins(geo, T_V["D"], D[0].info["k_att"], D[0].info["G_x"])
    prof, et, xt = excited_profile(D, kd)
    core, bulk = geo["core"], geo["bulk"]
    te = tau_eff(D, geo, kd, np.random.Generator(np.random.PCG64(BOOT_SEED + 1)))
    rep = {"id": "exp-012b", "pilot": "seed 1, D and E", "window": D[0].info["window"],
           "source": {"S_kT_per_tau": st["S"], "S_se": st["S_se"], "S_z": st["S_z"], "n_units": st["n_units"]},
           "E_baseline_h_E_per_atom_tau": st["h_E_per_atom_tau"],
           "excited_fraction_X": {"vent_core_r_le_6.4": float(et[core].sum() / xt[core].sum()),
                                  "bulk_d_gt_15": float(et[bulk].sum() / xt[bulk].sum()),
                                  "method": excited_time(D[0], kd)[1],
                                  "equilibrium_T_v": 1 / (1 + math.exp(ESTAR[0] / T_V["D"])),
                                  "equilibrium_T0": 1 / (1 + math.exp(ESTAR[0]))},
           "tau_eff_bulk": te,
           "cross_checks": {"final_snapshot": snapshot_check("D", 1, geo, root),
                            "metrics_global": metrics_check("D", 1, D[0], kd, root),
                            "observable_mode": {k: D[0].info[k] for k in ("mode_bond", "mode_exc")}},
           "stopping_rule": {"double_window": bool(st["S_z"] < PILOT_Z_DOUBLE),
                             "tau_eff_below_20": bool(te.get("tau_eff") is not None
                                                      and te["tau_eff"] < PILOT_TAU_EFF_MIN),
                             "rule": "S z < 5 → window doubles for all runs before the main set "
                                     "(run --set main --window-tau 1200); τ_eff < 20 τ: noted, still runs"}}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps(rep, indent=1, default=float))
    return rep


def cmd_analyze(pilot=False, out_dir=None, root=None, use_extension=True):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    if pilot:
        return cmd_pilot(out_dir, root)
    root = root or RUNS
    geo = geometry()
    extended = bool(use_extension and extension_available(root))
    arms = load_arms(ARMS, SEEDS, root, extended)
    if "D" not in arms or "E" not in arms:
        raise SystemExit("D or E main set incomplete")
    D, E = arms["D"], arms["E"]
    st = pooled(D, E, geo)
    dec = decide(st, extended)
    sens = None
    if all(r.Hlo is not None for r in D + E):
        sens = {}
        for nm in ("Hlo", "Hhi"):
            s2 = pooled(D, E, geo, H_attr=nm)
            sens[nm] = {k: s2[k] for k in ("S", "S_z", "ell", "ell_lo", "ell_hi")}
            sens[nm]["row"] = decide(s2, extended)["row"]
        sens["note"] = ("pair-mix mode: every coupled Form/Break bond priced at min B (Hlo) or max B (Hhi) instead of "
                        "the run's mean B̄; the decision is robust to the per-bin pair mix if both rows agree")
    rng = np.random.Generator(np.random.PCG64(BOOT_SEED + 1))
    kdD = kdown_bins(geo, T_V["D"], D[0].info["k_att"], D[0].info["G_x"])
    kdE = kdown_bins(geo, T_V["E"], E[0].info["k_att"], E[0].info["G_x"])
    te = tau_eff(D, geo, kdD, rng)
    dxs = [x for x in (d_x(s, root) for s in SEEDS) if x is not None]
    DX = float(np.mean([x["D_X"] for x in dxs])) if dxs else None
    fD, _, _ = excited_profile(D, kdD)
    fE, _, _ = excited_profile(E, kdE)
    use = xa_use({a: arms[a] for a in ("D", "E", "D0") if a in arms}, geo, rng)
    diag = {"tau_eff_bulk": te, "D_X": {"mean": DX, "per_seed": [{k: v for k, v in x.items() if k not in ("msd",
                                                                                                         "lags_tau")}
                                                               for x in dxs]},
            "sqrt_DX_tau_eff": math.sqrt(DX * te["tau_eff"]) if DX and te.get("tau_eff") else None,
            "sqrt_DX_tau_eff_ge_ell_S": (math.sqrt(DX * te["tau_eff"]) >= ELL_S) if DX and te.get("tau_eff") else None,
            "note": "row 3 sub-cases (3a/3b/3c) are judged by hand from these (README row 3); not automated"}
    desc = {"excited_fraction_X": {"D": fD.tolist(), "E": fE.tolist(),
                                   "method": {"D": excited_time(D[0], kdD)[1], "E": excited_time(E[0], kdE)[1]}},
            "xa_use": use, "flux_profiles": {"D": flux_profiles(D, geo), "E": flux_profiles(E, geo)},
            "snapshots": {a: [snapshot_check(a, s, geo, root) for s in SEEDS] for a in ("D", "E")},
            "metrics_check": {a: [metrics_check(a, s, r, kdD if a == "D" else kdE, root)
                                  for s, r in zip(SEEDS, arms[a])] for a in ("D", "E")},
            "closure": {a: [r.info.get("closure") for r in arms[a]] for a in arms},
            "observable_mode": {a: [{k: r.info.get(k) for k in ("mode_bond", "mode_exc", "coupled_pair_mix")}
                                    for r in arms[a]] for a in arms},
            "pair_mix_sensitivity": sens}
    doc = {"id": "exp-012b", "title": "Track A existence proof: excited-state carrier reach",
           "spec_version": "v0.3-draft (ADR-0022 + A1)", "analysis_git_commit": X.git_commit(),
           "constants": {"G_x": G_X, "ESTAR": ESTAR, "B_XA": B_XA, "B_OTHER": B_OTHER, "LAM_C_XA": LAM_C_XA,
                         "ELL_S": ELL_S, "R_E": X.R_E, "FIT_R": X.FIT_R, "HIST_W": X.HIST_W, "SOURCE_Z": SOURCE_Z,
                         "Z_G1": Z_G1, "N_BOOT": N_BOOT, "BOOT_SEED": BOOT_SEED, "BOOT_BLOCK_TAU": BOOT_BLOCK_TAU,
                         "BULK_D": BULK_D, "USE_BANDS": USE_BANDS, "VENT_CORE_R": VENT_CORE_R},
           "extended": extended, "windows": {a: [r.info["window"] for r in arms[a]] for a in arms},
           "decision": dec, "primary": st, "diagnostics": diag, "descriptive": desc,
           "bins": {"edges": geo["edges"].tolist(), "area": geo["area"].tolist(), "fit_bins": geo["ks"].tolist()},
           "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(doc, indent=1, default=float))
    try:
        plots(doc, out_dir / "media")
    except Exception as e:      # plots are not decision inputs
        print(f"plots failed: {e}")
    print(json.dumps({"decision": dec, "S": st["S"], "S_z": st["S_z"], "ell": st["ell"], "ell_lo": st["ell_lo"],
                      "ell_hi": st["ell_hi"], "G1": st["G1"]["pass"], "tau_eff": te.get("tau_eff"), "D_X": DX,
                      "extended": extended}, indent=1, default=float))
    return doc


def plots(doc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    e = np.array(doc["bins"]["edges"])
    c = 0.5 * (e[:-1] + e[1:])
    d = c - X.R_E
    ks = np.array(doc["bins"]["fit_bins"])
    st = doc["primary"]
    # release_profile.png
    fig, ax = plt.subplots(figsize=(6, 4))
    if st["profile_ci95"]:
        lo, hi = np.array(st["profile_ci95"])
        ax.fill_between(d[ks], lo, hi, color="0.85", label="95% CI ((seed, 100 τ block) bootstrap)")
    ax.plot(d[ks], st["profile"], "k.-", ms=3, label="pooled D release / source")
    if st["ell_fit"] > 0:
        G = X.model_matrix()
        i = int(np.argmin(abs(X.ELL_GRID - st["ell_fit"])))
        ax.plot(d[ks], st["amp"] * G[i], "r-", label=f"K0 fit, ℓ = {st['ell_fit']:.2f} σ "
                                                     f"[{st['ell_lo']:.2f}, {st['ell_hi']:.2f}]")
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_xlabel("d = r − r_e (σ)")
    ax.set_ylabel("nominal energy released per σ² per τ / S")
    ax.set_title(f"exp-012b row {doc['decision']['row']}", fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "release_profile.png", dpi=120)
    plt.close(fig)
    # excited_fraction.png
    ef = doc["descriptive"]["excited_fraction_X"]
    fig, ax = plt.subplots(figsize=(6, 4))
    for a, col in (("D", "tab:red"), ("E", "tab:blue")):
        ax.plot(c, ef[a], ".-", ms=2, lw=0.8, color=col, label=f"{a} ({ef['method'][a]})")
    for T, ls in ((T_V["D"], ":"), (1.0, "--")):
        ax.axhline(1 / (1 + math.exp(ESTAR[0] / T)), color="0.4", ls=ls, lw=0.8, label=f"equilibrium at T = {T:g}")
    ax.axvline(X.R_E, color="0.6", lw=0.5)
    ax.axvline(X.R_E + BULK_D, color="0.6", lw=0.5, ls="--")
    ax.set_yscale("log")
    ax.set_xlabel("r, distance to the nearest vent centre (σ)")
    ax.set_ylabel("excited fraction of X")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "excited_fraction.png", dpi=120)
    plt.close(fig)
    # xa_excess.png
    use = doc["descriptive"]["xa_use"]
    fig, ax = plt.subplots(figsize=(6, 4))
    for a, col in (("D", "tab:red"), ("E", "tab:blue"), ("D0", "tab:green")):
        if a in use["profile"]:
            ax.plot(d, use["profile"][a], ".-", ms=2, lw=0.8, color=col, label=a)
    for lo, hi in USE_BANDS:
        ax.axvspan(lo, hi, color="0.9" if lo == USE_BANDS[0][0] else "0.95", zorder=0)
    b = use["bands"][f"[{USE_BANDS[0][0]:g},{USE_BANDS[0][1]:g})"]
    if "D_minus_E" in b:
        ax.set_title(f"D − E at d ∈ [5, 15): {b['D_minus_E']['point']:.2e} "
                     f"[{b['D_minus_E']['ci95'][0]:.1e}, {b['D_minus_E']['ci95'][1]:.1e}]", fontsize=8)
    ax.set_xlabel("d = r − r_e (σ)")
    ax.set_ylabel("X–A bonds per atom")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "xa_excess.png", dpi=120)
    plt.close(fig)


# ============================================================================ README Deviation D1: component re-analysis
def corrected_units(D, E, attr):
    """pooled()'s preprocessing for one attribute: baseline h_E from E's own attribute, then (seed, 100 τ) units."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU
    h = sum(getattr(r, attr).sum() for r in E) / sum((r.A * r.tau[:, None]).sum() for r in E)
    UD = np.concatenate([to_units(getattr(r, attr) - h * r.A * r.tau[:, None], per) for r in D])
    UE = np.concatenate([to_units(getattr(r, attr) - h * r.A * r.tau[:, None], per) for r in E])
    Ut = np.concatenate([to_units(r.tau, per) for r in D])
    return UD, UE, Ut, h


def p_far(D, E, geo, W):
    """D1: fraction of the total source S (H) released at d ≥ ℓ_S (bin centres), and the same release split into the
    H_x and H_b parts (each baseline-corrected with its own h_E), as fractions of the total S; bootstrap with W."""
    far = np.where(geo["d"] >= ELL_S - 1e-9)[0]
    UD, _, _, _ = corrected_units(D, E, "H")
    src = UD[:, geo["inner"]].sum(1)
    out = {"far_bins_from_r": float(geo["edges"][far[0]]), "far_bins_n": int(len(far))}
    srcb = W @ src
    for name, attr in (("H", "H"), ("H_x", "Hx"), ("H_b", "Hb")):
        U = UD if attr == "H" else corrected_units(D, E, attr)[0]
        rel = -U[:, far].sum(1)
        pt = float(rel.sum() / src.sum())
        b = (W @ rel) / srcb
        out[name] = {"P_far": pt, "ci95": np.quantile(b, [0.025, 0.975]).tolist()}
    return out


def efold_fit(d, y):
    """Least-squares fit of log(y) = a − d/λ over the bins with y > 0 (rows of y = replicates)."""
    y = np.atleast_2d(y)
    m = (y > 0) & np.isfinite(y)
    ly = np.where(m, np.log(np.where(m, y, 1.0)), 0.0)
    n = m.sum(1)
    sx, sy = (m * d).sum(1), ly.sum(1)
    sxx, sxy = (m * d * d).sum(1), (ly * d).sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
        lam = -1.0 / slope
    return lam, n


def excess_efold(D, E, geo, W, kdD, kdE):
    """D1: e-folding length of the excess excited fraction of X (D − E) over bin centres d ∈ [2, 25) σ; CI from the
    (seed, 100 τ) units (W, joint for D and E), plus the per-seed values."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU
    bins = np.where((geo["d"] >= 2.0 - 1e-9) & (geo["d"] < 25.0 - 1e-9))[0]
    d = geo["d"][bins]

    def units(runs, kd):
        et = np.concatenate([to_units(excited_time(r, kd)[0][:, bins], per) for r in runs])
        xt = np.concatenate([to_units((r.At[:, 0] * r.tau[:, None])[:, bins], per) for r in runs])
        return et, xt
    eD, xD = units(D, kdD)
    eE, xE = units(E, kdE)
    exc = eD.sum(0) / xD.sum(0) - eE.sum(0) / xE.sum(0)
    lam, n = efold_fit(d, exc)
    with np.errstate(divide="ignore", invalid="ignore"):
        exb = (W @ eD) / (W @ xD) - (W @ eE) / (W @ xE)
    lb, nb = efold_fit(d, exb)
    ok = np.isfinite(lb) & (lb > 0)
    ns = len(D[0].tau) // per
    seeds = []
    for i in range(len(D)):
        sl = slice(i * ns, (i + 1) * ns)
        ex_s = eD[sl].sum(0) / xD[sl].sum(0) - eE[sl].sum(0) / xE[sl].sum(0)
        seeds.append(float(efold_fit(d, ex_s)[0][0]))
    return {"d_range": [2.0, 25.0], "n_bins": int(len(bins)), "n_bins_positive": int(n[0]),
            "lambda": float(lam[0]), "ci95": np.quantile(lb[ok], [0.025, 0.975]).tolist() if ok.sum() > 100 else None,
            "boot_valid_frac": float(ok.mean()), "min_bins_positive_in_boot": int(nb.min()),
            "per_seed": seeds, "per_seed_mean": float(np.mean(seeds)), "per_seed_sd": float(np.std(seeds, ddof=1)),
            "excess_profile": exc.tolist(), "d": d.tolist(), "method": excited_time(D[0], kdD)[1]}


def cmd_components(out_dir=None, root=None, use_extension=True):
    """README Deviation D1 (the single 3a re-analysis): the identical pipeline on H_x and H_b; P_far; the e-folding
    length of the excess excited fraction. Writes result_components.json and media/components.png (not result.json)."""
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = root or RUNS
    geo = geometry()
    extended = bool(use_extension and extension_available(root))
    D = [load_side("D", s, root, extended) for s in SEEDS]
    E = [load_side("E", s, root, extended) for s in SEEDS]
    split = max(float(np.abs(r.Hx + r.Hb - r.H).max()) for r in D + E)
    scale = max(float(np.abs(r.H).max()) for r in D + E)
    comps = {}
    for name, attr in (("H", "H"), ("H_x", "Hx"), ("H_b", "Hb")):
        st = pooled(D, E, geo, H_attr=attr)
        comps[name] = {k: st[k] for k in ("S", "S_se", "S_z", "source_detected", "ell_fit", "amp", "ell", "ell_lo",
                                          "ell_hi", "ell_ci95_raw", "h_E_per_atom_tau", "lag1_autocorr_25tau_source",
                                          "n_units", "profile", "profile_ci95")}
        comps[name]["G1"] = st["G1"]
    W = boot_weights(np.random.Generator(np.random.PCG64(BOOT_SEED)), len(D) * (len(D[0].tau) * HIST_BLOCK_TAU
                                                                          // BOOT_BLOCK_TAU))
    pf = p_far(D, E, geo, W)
    kdD = kdown_bins(geo, T_V["D"], D[0].info["k_att"], D[0].info["G_x"])
    kdE = kdown_bins(geo, T_V["E"], E[0].info["k_att"], E[0].info["G_x"])
    ef = excess_efold(D, E, geo, W, kdD, kdE)
    cx = comps["H_x"]
    doc = {"id": "exp-012b", "analysis": "Deviation D1: component re-analysis (3a), README 'Deviations'",
           "analysis_git_commit": X.git_commit(), "extended": extended,
           "check_Hx_plus_Hb_equals_H": {"max_abs_diff_kT": split, "max_abs_H_kT": scale,
                                         "ok": bool(split <= 1e-9 * max(1.0, scale))},
           "constants": {"ELL_S": ELL_S, "FIT_R": X.FIT_R, "BOOT_SEED": BOOT_SEED, "N_BOOT": N_BOOT,
                         "BOOT_BLOCK_TAU": BOOT_BLOCK_TAU, "Z_G1": Z_G1, "SOURCE_Z": SOURCE_Z},
           "components": comps,
           "source_shares": {"S_x_over_S": cx["S"] / comps["H"]["S"], "S_b_over_S": comps["H_b"]["S"] / comps["H"]["S"]},
           "D1_rule_inputs": {"ell_x_lo_ge_ell_S": bool(cx["ell_lo"] >= ELL_S), "ell_x_hi_lt_ell_S": bool(cx["ell_hi"] < ELL_S),
                              "G1_x_pass": bool(cx["G1"]["pass"])},
           "P_far": pf, "excess_excited_fraction_efold": ef,
           "bins": {"edges": geo["edges"].tolist(), "fit_bins": geo["ks"].tolist()},
           "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result_components.json").write_text(json.dumps(doc, indent=1, default=float))
    try:
        plot_components(doc, out_dir / "media")
    except Exception as e:      # not a decision input
        print(f"plot failed: {e}")
    brief = {"check": doc["check_Hx_plus_Hb_equals_H"], "source_shares": doc["source_shares"],
             "components": {n: {k: c[k] for k in ("S", "S_se", "S_z", "ell", "ell_lo", "ell_hi")} |
                            {"G1_pass": c["G1"]["pass"], "G1_z_uptake": c["G1"]["E_vent_uptake"]["z"],
                             "G1_z_near": c["G1"]["E_near_release"]["z"]} for n, c in comps.items()},
             "P_far": {k: v for k, v in pf.items()}, "efold": {k: ef[k] for k in ("lambda", "ci95", "n_bins_positive",
                                                                                 "per_seed", "boot_valid_frac")},
             "D1_rule_inputs": doc["D1_rule_inputs"]}
    print(json.dumps(brief, indent=1, default=float))
    return doc


def plot_components(doc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    e = np.array(doc["bins"]["edges"])
    ks = np.array(doc["bins"]["fit_bins"])
    d = 0.5 * (e[ks] + e[ks + 1]) - X.R_E
    G = X.model_matrix()
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for ax, name, lab in ((axs[0], "H_x", "carrier energy H_x = Σ E*·Δe"),
                          (axs[1], "H_b", "bond energy H_b = H − H_x")):
        c = doc["components"][name]
        if c["profile_ci95"]:
            lo, hi = np.array(c["profile_ci95"])
            ax.fill_between(d, lo, hi, color="0.85", label="95% CI ((seed, 100 τ) bootstrap)")
        ax.plot(d, c["profile"], "k.-", ms=3, lw=0.8, label="pooled D release / own S")
        if c["ell_fit"] > 0:
            i = int(np.argmin(abs(X.ELL_GRID - c["ell_fit"])))
            ax.plot(d, c["amp"] * G[i], "r-", label=f"K0 fit ℓ = {c['ell_fit']:.2f} σ [{c['ell_lo']:.2f}, "
                                                     f"{c['ell_hi']:.2f}]")
        ax.axvline(ELL_S, color="0.5", ls="--", lw=0.8)
        ax.axhline(0, color="0.5", lw=0.5)
        ax.set_title(f"{lab}; S = {c['S']:.2f} kT/τ (z {c['S_z']:.1f})", fontsize=9)
        ax.set_xlabel("d = r − r_e (σ)")
        ax.set_ylabel("released per σ² per τ / S")
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "components.png", dpi=120)
    plt.close(fig)


# ============================================================================ README Deviation D2: use flux
PAIR_NAMES = {0: "X-X", 1: "X-A", 2: "X-C", 4: "A-A", 5: "A-C", 8: "C-C"}   # bonded type pair index lo·K + hi


def useflux_units(runs, bins):
    """Per (seed, 100 τ) unit, the coupled Form and Break counts by pair [U, 9] and the X atom-time [U] over `bins`."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU
    for r in runs:
        if r.xp is None:
            raise ValueError(f"{r.info.get('rdir')}: no xpair field; D2 needs the exact coupled pair counts")
    F = np.concatenate([to_units(r.xp[:, 0][:, :, bins].sum(-1), per) for r in runs]).astype(float)
    B = np.concatenate([to_units(r.xp[:, 1][:, :, bins].sum(-1), per) for r in runs]).astype(float)
    Xt = np.concatenate([to_units((r.At[:, 0] * r.tau[:, None])[:, bins].sum(-1), per) for r in runs])
    return F, B, Xt


def useflux_stats(D, E, bins, W):
    """U = Σ(coupled Form − coupled Break) / Σ X atom-time over `bins`, for D, E and D − E, per pair and all pairs;
    bootstrap CIs with W (unit u of D and of E share a weight, as in D1)."""
    FD, BD, XD = useflux_units(D, bins)
    FE, BE, XE = useflux_units(E, bins)
    q = lambda b: np.quantile(b, [0.025, 0.975]).tolist()
    out = {"X_atom_time_D": float(XD.sum()), "X_atom_time_E": float(XE.sum())}
    sel = [("all", slice(None))] + [(n, [p]) for p, n in PAIR_NAMES.items()]
    for name, p in sel:
        nD, nE = (FD - BD)[:, p].sum(1), (FE - BE)[:, p].sum(1)
        uD, uE = nD.sum() / XD.sum(), nE.sum() / XE.sum()
        bD, bE = (W @ nD) / (W @ XD), (W @ nE) / (W @ XE)
        out[name] = {"U_D_minus_E": float(uD - uE), "ci95": q(bD - bE), "se": float(np.std(bD - bE, ddof=1)) if len(bD) > 1 else None,
                     "U_D": float(uD), "U_D_ci95": q(bD), "U_E": float(uE), "U_E_ci95": q(bE),
                     "form_D": int(FD[:, p].sum()), "break_D": int(BD[:, p].sum()),
                     "form_E": int(FE[:, p].sum()), "break_E": int(BE[:, p].sum())}
    return out


def useflux_profile(D, E, geo, W, pair):
    """Net coupled flux per X atom per τ in every bin (pair index, or None for all pairs): D, E, D − E with CI."""
    per = BOOT_BLOCK_TAU // HIST_BLOCK_TAU

    def u(runs):
        net = np.concatenate([to_units((r.xp[:, 0] - r.xp[:, 1]).sum(1) if pair is None
                                       else r.xp[:, 0, pair] - r.xp[:, 1, pair], per) for r in runs]).astype(float)
        xt = np.concatenate([to_units(r.At[:, 0] * r.tau[:, None], per) for r in runs])
        return net, xt
    nD, xD = u(D)
    nE, xE = u(E)
    with np.errstate(divide="ignore", invalid="ignore"):
        pD, pE = nD.sum(0) / xD.sum(0), nE.sum(0) / xE.sum(0)
        b = (W @ nD) / (W @ xD) - (W @ nE) / (W @ xE)
        ci = np.full((2, b.shape[1]), np.nan)        # bins without X atoms (beyond the box corners) stay NaN
        ok = np.isfinite(b).all(0)
        ci[:, ok] = np.quantile(b[:, ok], [0.025, 0.975], axis=0)
        return {"D": pD.tolist(), "E": pE.tolist(), "D_minus_E": (pD - pE).tolist(), "D_minus_E_ci95": ci.tolist()}


def cmd_useflux(out_dir=None, root=None, use_extension=True):
    """README Deviation D2: U_far, the net coupled X–A flux per X atom per τ at d ≥ ℓ_S (bin centres), D − E;
    also all pairs, per pair, the E arm alone and the profile against d. Writes result_useflux.json and
    media/use_flux.png only."""
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = root or RUNS
    geo = geometry()
    extended = bool(use_extension and extension_available(root))
    D = [load_side("D", s, root, extended) for s in SEEDS]
    E = [load_side("E", s, root, extended) for s in SEEDS]
    far = np.where(geo["d"] >= ELL_S - 1e-9)[0]
    nU = len(D) * (len(D[0].tau) * HIST_BLOCK_TAU // BOOT_BLOCK_TAU)
    W = boot_weights(np.random.Generator(np.random.PCG64(BOOT_SEED)), nU)
    st = useflux_stats(D, E, far, W)
    xa = st["X-A"]
    per_seed = {}
    for i, s in enumerate(SEEDS):
        one = useflux_stats([D[i]], [E[i]], far, np.ones((1, nU // len(SEEDS))))
        per_seed[str(s)] = {"X-A": one["X-A"]["U_D_minus_E"], "all": one["all"]["U_D_minus_E"],
                            "X-A_E": one["X-A"]["U_E"], "X_atom_time_D": one["X_atom_time_D"]}
    doc = {"id": "exp-012b", "analysis": "Deviation D2: use flux (README 'Deviations')",
           "analysis_git_commit": X.git_commit(), "extended": extended,
           "definition": "U = Σ_far (coupled Form − coupled Break) / Σ_far X atom-time (profile atoms, type X); "
                         "far = bins with centre d ≥ ℓ_S; U_far = U(D) − U(E); per X atom per τ",
           "constants": {"ELL_S": ELL_S, "BOOT_SEED": BOOT_SEED, "N_BOOT": N_BOOT, "BOOT_BLOCK_TAU": BOOT_BLOCK_TAU},
           "far_bins_from_r": float(geo["edges"][far[0]]), "far_bins_n": int(len(far)), "n_units": nU,
           "mode_bond": sorted({r.info["mode_bond"] for r in D + E}),
           "U_far_XA": xa["U_D_minus_E"], "U_far_XA_ci95": xa["ci95"],
           "D2_rule_input_ci_excludes_0_positive": bool(xa["ci95"][0] > 0),
           "far": st, "per_seed": per_seed,
           "profile": {"d": geo["d"].tolist(), "X-A": useflux_profile(D, E, geo, W, 1),
                       "all": useflux_profile(D, E, geo, W, None)},
           "seconds": round(time.time() - t0, 1)}
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result_useflux.json").write_text(json.dumps(doc, indent=1, default=float))
    try:
        plot_useflux(doc, out_dir / "media")
    except Exception as e:      # not a decision input
        print(f"plot failed: {e}")
    print(json.dumps({k: doc[k] for k in ("U_far_XA", "U_far_XA_ci95", "D2_rule_input_ci_excludes_0_positive",
                                          "far_bins_from_r", "far_bins_n", "mode_bond", "per_seed")} |
                     {"far": {k: ({kk: vv for kk, vv in v.items()} if isinstance(v, dict) else v)
                              for k, v in st.items()}}, indent=1, default=float))
    return doc


def plot_useflux(doc, media):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    d = np.array(doc["profile"]["d"])
    m = d >= -2
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for ax, key, lab in ((axs[0], "X-A", "X–A pair"), (axs[1], "all", "all pairs")):
        p = doc["profile"][key]
        lo, hi = np.array(p["D_minus_E_ci95"])
        ax.fill_between(d[m], lo[m], hi[m], color="0.85", label="D − E 95% CI ((seed, 100 τ) bootstrap)")
        ax.plot(d[m], np.array(p["D"])[m], "-", color="tab:red", lw=0.8, label="D (driven)")
        ax.plot(d[m], np.array(p["E"])[m], "-", color="tab:blue", lw=0.8, label="E (null twin)")
        ax.plot(d[m], np.array(p["D_minus_E"])[m], "k.", ms=2.5, label="D − E")
        ax.axvline(ELL_S, color="0.5", ls="--", lw=0.8)
        ax.axhline(0, color="0.5", lw=0.5)
        f = doc["far"][key]
        ax.set_title(f"net coupled flux, {lab}; d ≥ ℓ_S: {f['U_D_minus_E']:.2e} "
                     f"[{f['ci95'][0]:.2e}, {f['ci95'][1]:.2e}]", fontsize=8)
        ax.set_xlabel("d = r − r_e (σ)")
        ax.set_ylabel("(coupled Form − Break) per X atom per τ")
        ax.set_ylim(np.nanquantile(lo[m], 0.02) * 1.5, np.nanquantile(hi[m], 0.98) * 1.5)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "use_flux.png", dpi=120)
    plt.close(fig)


# ============================================================================ smoke (GPU)
def engine_sps(rdir):
    """Median of metrics.csv steps_per_sec (the engine's own rate between rows; first row excluded)."""
    import csv
    v = [float(r["steps_per_sec"]) for r in csv.DictReader(open(pathlib.Path(rdir) / "metrics.csv"))][1:]
    return round(float(np.median(v)), 1) if v else None


def cmd_smoke():
    """20 τ D run of seed 1 with the real observation flags (histogram every 5 τ here): export, config, histogram
    parse, totals against events.json, the closure of H, steps/s single and with 4 concurrent jobs, a 5 τ motion-only
    continuation and its MSD parse."""
    exp = export_dir("D", 1)
    if not (exp / "meta.json").exists():
        build_export("D", 1, exp)
    out = SMOKE_DIR
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    steps = SMOKE_TAU * 1000
    r = {"id": "smoke-D-s1", "arm": "D", "seed": 1, "kind": "main", "state": str(exp), "steps": steps,
         "start_step": 0, "burnin_steps": 0, "window_steps": steps, "set": "smoke"}
    rep = {"export": str(exp), "steps": steps, "checks": {}}
    t0 = time.time()
    subprocess.run(engine_cmd(r, out=out, hist_every=SMOKE_HIST_EVERY), check=True, stdout=subprocess.DEVNULL)
    wall = time.time() - t0
    rd = out / r["id"]
    rep["single"] = {"wall_s": round(wall, 2), "steps_per_s_wall": round(steps / wall, 1),
                     "steps_per_s_engine_median": engine_sps(rd)}
    rep["checks"]["config matches the arm (law on, G_x = 10, E*, T_v = 3)"] = not check_config(r, rd)
    cfg = json.loads((rd / "config.json").read_text())
    rep["config_excitation"] = cfg.get("excitation")
    run = load_run12(rd)
    ev = json.loads((rd / "final_state" / "events.json").read_text())
    xt = ev["excitation"]["totals"]
    tot = ev["totals"]
    rep["checks"]["histogram blocks: 4 × 5 τ"] = len(run.tau) == 4 and np.allclose(run.tau, 5.0)
    xs = run.xc.sum((0, 2))
    rep["checks"]["xcnt totals = events.json excitation totals (up, down, xform, xbreak)"] = \
        [int(v) for v in xs] == [xt["flip_up"], xt["flip_down"], xt["xform"], xt["xbreak"]]
    cl = closure(rd, run, str(exp))
    rep["closure"] = cl
    rep["checks"]["Σ H = nominal chemical energy change (exact)"] = bool(cl and cl["ok"])
    rep["checks"]["plain Form − Break − ... in H = load_run"] = True        # asserted inside load_run12
    meta_f = json.loads((rd / "final_state" / "meta.json").read_text())
    e = np.fromfile(rd / "final_state" / "e.i8", "i1")
    ty = np.fromfile(rd / "final_state" / "types.i32", "<i4")
    rep["checks"]["final excited count = up − down − xform + xbreak"] = \
        int(e.sum()) == xt["flip_up"] - xt["flip_down"] - xt["xform"] + xt["xbreak"]
    rep["checks"]["xes X split consistent (integer)"] = bool(np.all(run.xnX >= 0))
    rep["checks"]["H priced exactly: xpair and profile exc present"] = (run.info["mode_bond"] == "exact (xpair)"
                                                                       and run.info["mode_exc"] == "exact (profile exc)")
    lines = [json.loads(x) for x in (rd / "rxn_hist.jsonl").read_text().splitlines()]
    xp = np.array(lines[-1]["xpair"], dtype=np.int64).reshape(2, 9, -1).sum((1, 2))
    rep["checks"]["Σ xpair = coupled Form / Break counters"] = [int(v) for v in xp] == [xt["xform"], xt["xbreak"]]
    # profile exc against metrics.csv: both read the state at the same steps (every 1000)
    import csv
    mrows = {int(x["step"]): sum(int(x[f"n_excited_t{t}"]) for t in range(3))
             for x in csv.DictReader(open(rd / "metrics.csv"))}
    ok_exc = True
    for a_, b_ in zip(lines[:-1], lines[1:]):
        want = sum(v for st_, v in mrows.items() if a_["step"] < st_ <= b_["step"])
        ok_exc &= sum(b_["profile"]["exc"]) == want and b_["profile"]["samples"] == (b_["step"] - a_["step"]) // 1000
    rep["checks"]["profile exc = metrics.csv n_excited summed over the same samples"] = bool(ok_exc)
    mix = coupled_pair_mix(rd, json.loads((rd / "final_state" / "meta.json").read_text())["b"])
    approx = mix["form"]["B_mean"] * run.xc[:, 2] - mix["break"]["B_mean"] * run.xc[:, 3]
    rep["pair_mix_vs_exact"] = {"max_abs_bin_block_kT": float(np.abs(run.bondc - approx).max()),
                                "sum_abs_kT": float(np.abs(run.bondc - approx).sum()),
                                "total_diff_kT": float((run.bondc - approx).sum())}
    rep["final"] = {"excited_by_type": np.bincount(ty[e != 0], minlength=3).tolist(),
                    "n_bonds": meta_f["observables"]["n_bonds"] if "observables" in meta_f else None,
                    "events_totals": tot, "excitation_totals": xt}
    rep["observable"] = {"mode_bond": run.info["mode_bond"], "mode_exc": run.info["mode_exc"],
                         "coupled_pair_mix": run.info.get("coupled_pair_mix"),
                         "H_by_kind_total_kT": dict(zip(KIND_NAMES, run.Hk.sum((0, 2)).round(3).tolist())),
                         "xcnt_by_kind": dict(zip(KIND_NAMES[3:], xs.astype(int).tolist())),
                         "X_share_by_kind": dict(zip(KIND_NAMES[3:], (run.xnX.sum((0, 2)) /
                                                                      np.maximum(xs, 1)).round(4).tolist()))}
    xe = B_OTHER * run.deg[:, 0] - run.ebond[:, 0]
    ae = B_OTHER * run.deg[:, 1] - run.ebond[:, 1]
    rep["checks"]["X–A ends from the profile: Σ X-side = Σ A-side per block; 0 ≤ X-side ≤ X atoms per bin"] = bool(
        np.allclose(xe.sum(1), ae.sum(1)) and np.all(xe > -1e-9) and np.all(xe <= run.At[:, 0] + 1e-9))
    rep["xa_bonds_mean_per_block"] = (xe.sum(1)).round(2).tolist()
    # 4 concurrent jobs
    t0 = time.time()
    procs = [subprocess.Popen(engine_cmd(r, out=out, run_id_=f"smoke-tp4-{j}"), stdout=subprocess.DEVNULL,
                              stderr=subprocess.PIPE) for j in range(4)]
    errs = [p.communicate()[1] for p in procs]
    wall4 = time.time() - t0
    if any(p.returncode for p in procs):
        raise SystemExit(f"engine failed: {errs}")
    rep["jobs4"] = {"wall_s": round(wall4, 2), "aggregate_steps_per_s_wall": round(4 * steps / wall4, 1),
                    "per_process_engine_median": [engine_sps(out / f"smoke-tp4-{j}") for j in range(4)]}
    same = all(sha(out / f"smoke-tp4-{j}" / "final_state" / "pos.f64") == sha(rd / "final_state" / "pos.f64")
               for j in range(4))
    rep["checks"]["4 concurrent copies reproduce the single run bit for bit"] = same
    # 5 τ motion-only continuation + MSD parse (the D_X path)
    m = {"id": "smoke-D-s1-msd", "arm": "D", "seed": 1, "kind": "msd", "state": str(rd / "final_state"),
         "steps": 5000, "start_step": steps}
    subprocess.run(engine_cmd(m, out=out), check=True, stdout=subprocess.DEVNULL)
    md = out / m["id"]
    rep["checks"]["msd continuation: law flag kept, vents T_v = 3"] = not check_config(m, md)
    files = sorted(glob.glob(str(md / "snapshots" / "pos_*.f32")))
    P = np.array([np.fromfile(f, "<f4").reshape(-1, 2).astype(np.float64) for f in files])
    free = (ty == 0) & np.all(np.fromfile(rd / "final_state" / "bonds.i32", "<i4").reshape(-1, 4) < 0, 1)
    inc = np.diff(P[:, free], axis=0)
    inc -= box_L() * np.round(inc / box_L())
    U = np.cumsum(inc, 0)
    rep["msd_smoke"] = {"snapshots": len(files), "n_free_X": int(free.sum()),
                        "msd_over_4t": [float((U[k] ** 2).sum(-1).mean() / (4 * (k + 1))) for k in range(len(U))]}
    rep["pass"] = all(rep["checks"].values())
    (out / "smoke.json").write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps(rep, indent=1, default=float))
    return rep["pass"]


# ============================================================================ selftest (synthetic, no GPU)
def synth_H(ell, S, rng, area, L, nb, tau=25.0, noise=1.0, f_out=0.8, h=0.0003, e_art=0.0):
    """exp-010b's synthetic noise structure (exp010b.synth_chem): vent uptake S inside r_e, a fraction f_out
    released beyond with the K0 profile of length ℓ, bounded stored-energy fluctuation + white noise."""
    e = X.bin_edges()
    rc = 0.5 * (e[:-1] + e[1:])
    nd = X.HIST_BINS
    A = 0.4 * area
    cen = X.layout(2, L)
    pts = np.column_stack([cen[0, 0] + rc, np.full(nd, cen[0, 1])]) % L
    up = np.where(e[1:] <= X.R_E + 1e-9, area, 0.0)
    up = up / up.sum()
    if ell > 0:
        rel = np.where(rc >= X.R_E, X.field(pts, cen, L, ell, X.R_E), 0.0)
        rel = rel * area / (rel * area).sum()
    else:
        rel = np.zeros(nd)
    mu = S * tau * (up - f_out * rel)
    Y = rng.normal(0, 1, (nb + 1, nd)) * np.sqrt(noise * X.VAR_Y_PER_ATOM * A)
    Wn = rng.normal(0, 1, (nb, nd)) * np.sqrt(noise * X.VAR_W_PER_ATOM_TAU * A * tau)
    H = mu + h * A * tau + np.diff(Y, axis=0) + Wn
    if e_art:
        H = H + e_art * S * tau * up
    return H, np.tile(A, (nb, 1))


def synth_run(H, A, rng, exc_X=None, xa_pa=None, kd=None, tau=25.0):
    """In-memory Run12 from a target H: plain and excitation parts as in write_synth_run (descriptive fields)."""
    nb, nd = H.shape
    At = np.stack([A * f for f in FRACTIONS], 1)
    exc = None if exc_X is None else np.stack([exc_X, np.zeros_like(exc_X), np.zeros_like(exc_X)], 1)
    xnX = np.zeros((nb, 4, nd))
    if exc_X is not None and kd is not None:
        xnX[:, 1] = rng.poisson(exc_X * kd[None, :] * tau)
        xnX[:, 2] = rng.poisson(exc_X * 0.012 * tau)
    xa = np.zeros((nb, nd)) if xa_pa is None else xa_pa * A
    deg = np.zeros((nb, 3, nd))
    eb = np.zeros((nb, 3, nd))
    deg[:, 0] = deg[:, 1] = xa
    eb[:, 0] = eb[:, 1] = B_XA * xa
    Hk = np.zeros((nb, 7, nd))
    Hk[:, 0] = H
    return Run12(H=H, Hk=Hk, xc=xnX.copy(), xnX=xnX, xdu=np.zeros((nb, 4, nd)), exc=exc, A=A, At=At, deg=deg,
                 ebond=eb, tau=np.full(nb, tau), t0=np.arange(nb) * tau, info={"k_att": 100.0, "G_x": G_X, "dt": 1e-3})


def write_synth_run(d, H, A, start_step, side, rng, law=True, exc_X=None, with_exc_profile=False, xpair=False,
                    xa_pa=0.0, kd=None, steps_per_block=25_000, dt=0.001):
    """A run directory in the engine's format (config.json, rxn_hist.jsonl with cnt/du/pair/xcnt/xes/xdu/profile,
    final_state/meta.json + events.json, progress.json, sidecar) whose observable H equals the target H (to 2^-32 kT):
    0.3 of it as X–A Form/Break counts (B = 3, rounded), coupled Form/Break counts priced with the events.json pair mix
    (90 % X–A, 10 % X–X for Forms; all X–A for Breaks) or xpair, X flip-downs drawn from the excited profile exc_X, and
    the remainder in the flip-up kind's xes."""
    d = pathlib.Path(d)
    (d / "final_state").mkdir(parents=True, exist_ok=True)
    nb, nd = H.shape
    nv, K = 4, 3
    Bt = np.full((K, K), B_OTHER)
    Bt[0, 1] = Bt[1, 0] = B_XA
    f = np.maximum(np.rint(0.1 * H), 0).astype(np.int64)
    br = np.maximum(np.rint(-0.1 * H), 0).astype(np.int64)
    Hp = B_XA * (f - br)
    pair = np.zeros((nb, 4, K * K, nd), np.int64)
    pair[:, 0, 1], pair[:, 1, 1] = f, br                         # pair index lo·K + hi = 0·3 + 1 (X–A)
    lines = []
    cum = lambda x: np.concatenate([np.zeros((1,) + x.shape[1:], x.dtype), np.cumsum(x, 0)])
    xcnt = np.zeros((nb, 4, nd), np.int64)
    xes = np.zeros((nb, 4, nd), np.int64)
    xp = np.zeros((nb, 2, K * K, nd), np.int64)
    if law:
        cF = rng.poisson(2.0, (nb, nd))
        cB = rng.poisson(1.0, (nb, nd))
        nXX = rng.binomial(cF, 0.1)
        xp[:, 0, 0], xp[:, 0, 1], xp[:, 1, 1] = nXX, cF - nXX, cB
        down = rng.poisson((exc_X if exc_X is not None else np.zeros((nb, nd))) * kd[None, :] * 25.0)
        BF = (B_XA * (cF - nXX) + B_OTHER * nXX).sum() / max(cF.sum(), 1)
        bond_c = (B_XA * (cF - nXX) + B_OTHER * nXX - B_XA * cB) if xpair else BF * cF - B_XA * cB
        rest = H - Hp - bond_c - (-ESTAR[0] * cF + ESTAR[0] * cB - ESTAR[0] * down)
        xcnt[:, 0] = np.maximum(np.rint(rest / ESTAR[0]), 0)
        xcnt[:, 1], xcnt[:, 2], xcnt[:, 3] = down, cF, cB
        xes[:, 1] = np.rint(-ESTAR[0] * down * Q32)
        xes[:, 2] = np.rint(-ESTAR[0] * cF * Q32)
        xes[:, 3] = np.rint(ESTAR[0] * cB * Q32)
        xes[:, 0] = np.rint(rest * Q32)
    At = np.stack([A * fr for fr in FRACTIONS], 1)
    xa = xa_pa * A
    other = 0.02 * At[:, 0]
    deg = np.zeros((nb, K, nd))
    eb = np.zeros((nb, K, nd))
    deg[:, 0] = xa + other
    eb[:, 0] = B_XA * xa + B_OTHER * other
    deg[:, 1] = xa
    eb[:, 1] = B_XA * xa
    C = {k: cum(v) for k, v in (("pair", pair), ("xcnt", xcnt), ("xes", xes), ("xp", xp))}
    for i in range(nb + 1):
        cnt = np.zeros((3, nv, nd), np.int64)
        line = {"step": start_step + i * steps_per_block, "cnt": cnt.ravel().tolist(),
                "du": np.zeros(3 * nv * nd, np.int64).tolist(), "pair": C["pair"][i].ravel().tolist()}
        if law:
            z = lambda x: np.concatenate([x[:, None, :], np.zeros((4, nv - 1, nd), np.int64)], 1).ravel().tolist()
            line["xcnt"], line["xes"], line["xdu"] = z(C["xcnt"][i]), z(C["xes"][i]), z(C["xes"][i])
            if xpair:
                line["xpair"] = C["xp"][i].ravel().tolist()
        if i > 0:
            ns = 25
            pad = lambda x: np.concatenate([x[None], np.zeros((nv - 1,) + x.shape)], 0).ravel().tolist()
            prof = {"samples": ns, "atoms": pad(At[i - 1] * ns), "deg": pad(deg[i - 1] * ns),
                    "ebond": pad(eb[i - 1] * ns)}
            if with_exc_profile:
                ex = np.zeros((K, nd))
                ex[0] = exc_X[i - 1] * ns
                prof["exc"] = pad(ex)
            line["profile"] = prof
        lines.append(json.dumps(line))
    (d / "rxn_hist.jsonl").write_text("\n".join(lines) + "\n")
    cfg = {"dt": dt, "rxn_hist": {"nvents": nv, "nbins": nd, "K": K}, "physics": {"k_att": 100.0},
           "excitation": {"on": law, "G_x": G_X, "Estar": list(ESTAR)} if law else {"on": False},
           "vents": vents_for(T_V[side["arm"]], X.box_L()), "type_counts": [4000, 4000, 2000]}
    (d / "config.json").write_text(json.dumps(cfg))
    (d / "final_state" / "meta.json").write_text(json.dumps({"b": Bt.tolist(), "Estar": list(ESTAR)}))
    xf = np.zeros((K, K, 1), np.int64)
    xb = np.zeros((K, K, 1), np.int64)
    if law:
        xf[0, 0, 0], xf[0, 1, 0], xb[0, 1, 0] = xp[:, 0, 0].sum(), xp[:, 0, 1].sum(), xp[:, 1, 1].sum()
    (d / "final_state" / "events.json").write_text(json.dumps({"totals": {}, "excitation": {
        "xform_cnt": xf.tolist(), "xbreak_cnt": xb.tolist()} if law else None}))
    (d / "progress.json").write_text(json.dumps({"status": "done", "step": start_step + nb * steps_per_block}))
    (d / SIDECAR).write_text(json.dumps({**side, "start_step": start_step, "steps": nb * steps_per_block,
                                         "G_x": G_X, "state": None}))
    return xes.sum(1) / Q32                  # the injected carrier-energy component H_x


STUB_ENGINE = r'''
import json, pathlib, sys
a, t = {}, sys.argv[2:]
for i, x in enumerate(t):
    if x.startswith("--"):
        a[x] = t[i + 1] if i + 1 < len(t) and not t[i + 1].startswith("--") else True
st, d = pathlib.Path(a["--state"]), pathlib.Path(a["--out"]) / a["--run-id"]
meta = json.loads((st / "meta.json").read_text())
(d / "final_state").mkdir(parents=True, exist_ok=True)
end = meta["step"] + int(a["--steps"])
(d / "final_state" / "meta.json").write_text(json.dumps({**meta, "step": end}))
law = bool(meta.get("law_excitation"))
ex = {"on": True, "G_x": meta["physics"]["G_x"], "Estar": meta["Estar"], "p_x_effective": 0.1} if law else {"on": False}
(d / "config.json").write_text(json.dumps({"physics": meta["physics"], "dt": 0.001, "excitation": ex,
                                           "vents": meta["vents_cfg"], "type_counts": [4000, 4000, 2000]}))
(d / "rxn_hist.jsonl").write_text("")
if "--snapshot-every" in a:
    (d / "snapshots").mkdir(exist_ok=True)
    k = int(a["--snapshot-every"])
    for s in range(meta["step"], end + 1, k):
        (d / "snapshots" / f"pos_{s}.f32").write_bytes(b"")
(d / "progress.json").write_text(json.dumps({"status": "done", "step": end}))
'''


def runner_selftest(check):
    """cmd_run's plumbing with a stub engine in a temporary runs/ root: sidecars, config checks, resume."""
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
        try:
            RUNS, EXPORTS, LOG_ROOT, STATUS, BIN = root, root / "exp-012b-exports", root / "logs", root / "st.json", wrapper
            X.RUNS = root
            for arm in ARMS:
                for s in SEEDS:
                    dd = export_dir(arm, s)
                    dd.mkdir(parents=True)
                    vg = G_X if arm != "E" or s != 2 else 8.0          # one wrong export: must not be marked done
                    meta = {"step": 0, "physics": {"G_x": vg}, "Estar": list(ESTAR), "law_excitation": LAW[arm],
                            "vents_cfg": vents_for(T_V[arm], X.box_L())}
                    (dd / "meta.json").write_text(json.dumps(meta))
            with open(os.devnull, "w") as dn:
                so, sys.stdout = sys.stdout, dn
                try:
                    ok1 = cmd_run("pilot", 2)
                    done1 = all(is_done(r) for r in plan("pilot"))
                    sc = read_sidecar(root / run_id("D", 1))
                    t1 = (root / run_id("D", 1) / SIDECAR).stat().st_mtime_ns
                    ok2 = cmd_run("main", 2)
                    t2 = (root / run_id("D", 1) / SIDECAR).stat().st_mtime_ns
                    bad = is_done(next(r for r in plan("main") if r["id"] == run_id("E", 2)))
                finally:
                    sys.stdout = so
            check("runner: pilot D/E s1 complete with sidecars (G_x 10, burn-in 400 τ, window 600 τ)",
                  ok1 and done1 and sc["G_x"] == G_X and sc["burnin_steps"] == 400_000 and sc["window_steps"] == 600_000
                  and sc["law"] is True and sc["T_v"] == 3.0)
            msd = read_sidecar(root / run_id("D", 1, "msd"))
            check("runner: D_X continuation after the pilot (50 τ from step 1 000 000, motion only)",
                  msd is not None and msd["start_step"] == 1_000_000 and msd["steps"] == 50_000
                  and "--no-reactions" in engine_cmd(msd_plan((1,), root)[0]))
            check("runner: main resumes (pilot runs untouched), a run whose config has G_x = 8 is not marked done",
                  t1 == t2 and not ok2 and not bad)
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
    geo = geometry(L)
    area = geo["area"]
    # ---- constants, chemistry, plan
    ch = designed_chemistry()["designed"]
    check("chemistry: B_XA = 3, others 4; λ_C(X,A) = λ_C(A,X) = 3 only; E* 5/20/20; ε = 0; valence 1",
          ch["B"] == [[4, 3, 4], [3, 4, 4], [4, 4, 4]] and np.count_nonzero(ch["lam"]) == 2
          and ch["lam"][2][0][1] == ch["lam"][2][1][0] == 3 and ch["Estar"] == [5, 20, 20]
          and not np.any(ch["eps"]) and ch["valence"] == [1, 1, 1])
    v = vents_for(3.0, L)
    check("vents: 4 × R_v = 8 at the quarter points", len(v) == 4 and all(x["R"] == 8 for x in v)
          and abs(v[3]["x"] - 0.75 * L) < 1e-9 and abs(L - 158.11) < 0.005, f"L = {L}")
    p = plan("pilot")
    check("plan pilot: D-s1, E-s1, 1000 τ (burn-in 400 τ)", [r["id"] for r in p] == ["exp-012b-D-s1", "exp-012b-E-s1"]
          and all(r["steps"] == 1_000_000 and r["burnin_steps"] == 400_000 for r in p))
    pm = plan("main")
    check("plan main: 12 runs, ids exp-012b-<arm>-s<seed>", len(pm) == 12 and {r["id"] for r in pm} ==
          {f"exp-012b-{a}-s{s}" for a in ARMS for s in SEEDS})
    pe = plan("extend")
    check("plan extend: 12 continuations of 600 τ from the main final states",
          len(pe) == 12 and all(r["steps"] == 600_000 and r["start_step"] == 1_000_000 and r["state"].endswith(
              "final_state") and r["id"].endswith("-ext") for r in pe))
    check("plan main with the stopping rule: 1600 τ", all(r["steps"] == 1_600_000 for r in plan("main", 1200)))
    cm = engine_cmd(pm[0])
    check("engine flags: exp-010b observation + histogram", all(f in cm for f in ("--rxn-hist-width", "0.4",
                                                                                  "--rxn-hist-bins", "141",
                                                                                  "--hist-every", "25000",
                                                                                  "--profile-every", "1000")))
    check("τ_flip at G_x = 10 = 1/(k_att·½·e^{−10}) ≈ 440 τ", abs(TAU_X_FLIP - 440.53) < 0.1, f"{TAU_X_FLIP:.2f}")
    check("bands: bulk d > 15 σ, use [5,15) and [2,8) (25 and 15 bins), vent core r ≤ 6.4 (16 bins)",
          geo["bulk"][0] == 62 and len(geo["use_5_15"]) == 25 and len(geo["use_2_8"]) == 15 and len(geo["core"]) == 16,
          f"bulk from bin {geo['bulk'][0]} (r ≥ {geo['edges'][geo['bulk'][0]]:.1f})")
    kd = kdown_bins(geo, 3.0, 100.0, G_X)
    check("k↓(T): 50 e^{−10} in the bulk, 50 e^{−10/3} in the vent core",
          abs(kd[-1] - 50 * math.exp(-10)) < 1e-12 and abs(kd[0] - 50 * math.exp(-10 / 3)) < 1e-12)
    runner_selftest(check)

    # ---- end to end from run directories: known ℓ with the new observable (pair-mix and exact modes)
    nb_burn, nb = BURNIN_TAU // HIST_BLOCK_TAU, WINDOW_TAU // HIST_BLOCK_TAU
    kdE = kdown_bins(geo, 1.0, 100.0, G_X)
    nX = 0.4 * 0.4 * area                                             # X atoms per bin
    f_true = np.where(geo["d"] > 0, 0.0067 + 0.2 * np.exp(-np.maximum(geo["d"], 0) / 20.0), 0.16)
    exc_prof = nX * f_true                                            # mean excited X per bin (D)
    Ss = (16.0, 18.0, 20.0, 22.0)
    for mode in ("pair-mix", "exact"):
        with tempfile.TemporaryDirectory() as td:
            root = pathlib.Path(td)
            rng = np.random.Generator(np.random.PCG64(12012 + (mode == "exact")))
            target, target_x = {}, {}
            for s, S in zip(SEEDS, Ss):
                for arm in ARMS:
                    if arm == "D":
                        Hb, Ab = synth_H(1.0, 3 * S, rng, area, L, nb_burn)
                        Hw, Aw = synth_H(6.0, S, rng, area, L, nb)
                        xa = np.where((geo["d"] >= 0) & (geo["d"] < 20), 0.004, 0.0)
                        exc, kdd = exc_prof, kd
                    else:
                        Hb, Ab = synth_H(0.0, 0.0, rng, area, L, nb_burn)
                        Hw, Aw = synth_H(0.0, 0.0, rng, area, L, nb)
                        xa = np.zeros(len(area))
                        exc, kdd = nX * 0.0067, kdE
                    H, A = np.vstack([Hb, Hw]), np.vstack([Ab, Aw])
                    target[(arm, s)] = H
                    target_x[(arm, s)] = write_synth_run(root / run_id(arm, s), H, A, 0,
                                    {"arm": arm, "seed": s, "kind": "main", "burnin_steps": nb_burn * 25_000,
                                     "window_steps": nb * 25_000}, rng, law=LAW[arm],
                                    exc_X=np.tile(exc, (len(H), 1)), with_exc_profile=(mode == "exact"),
                                    xpair=(mode == "exact"), xa_pa=xa + 0.001, kd=kdd)
            err = max(float(np.abs(load_run12(root / run_id(a, 2)).H - target[(a, 2)]).max()) for a in ("D", "E"))
            check(f"[{mode}] the loader rebuilds the injected H (D, E) from pair + xes + coupled bond term (< 1e-6 kT)",
                  err < 1e-6, f"max |ΔH| {err:.1e}")
            rr = {a: load_run12(root / run_id(a, 3)) for a in ("D", "E")}
            e_split = max(float(np.abs(rr[a].Hx + rr[a].Hb - rr[a].H).max()) for a in rr)
            e_x = max(float(np.abs(rr[a].Hx - target_x[(a, 3)]).max()) for a in rr)
            check(f"[{mode}] D1 split: H_x + H_b = H per bin and block (< 1e-9 kT); H_x = the injected Σ E*·Δe",
                  e_split < 1e-9 and e_x < 1e-9, f"{e_split:.1e}, {e_x:.1e}")
            r1 = load_side("D", 1, root)
            check(f"[{mode}] window: 24 blocks after the 400 τ burn-in ({r1.info['mode_bond']}; {r1.info['mode_exc']})",
                  len(r1.tau) == 24 and abs(r1.t0[0] - 400.0) < 1e-9)
            with open(os.devnull, "w") as dn:
                so, sys.stdout = sys.stdout, dn
                try:
                    doc = cmd_analyze(False, root / "out", root)
                    cmd_analyze(True, root / "out", root)
                finally:
                    sys.stdout = so
            st = doc["primary"]
            check(f"[{mode}] recovers ℓ = 6 (CI covers 6, |ℓ̂ − 6| < 1.5), source detected, G1 passes, row 2",
                  st["ell_lo"] <= 6.0 <= st["ell_hi"] and abs(st["ell"] - 6.0) < 1.5 and st["source_detected"]
                  and st["G1"]["pass"] and doc["decision"]["row"] == 2,
                  f"ℓ̂ {st['ell']:.2f} [{st['ell_lo']:.2f}, {st['ell_hi']:.2f}] S {st['S']:.2f} z {st['S_z']:.1f}")
            check(f"[{mode}] the window excludes the burn-in transient (S_burn = 3 S): |S − S_true| < 4 SE",
                  abs(st["S"] - np.mean(Ss)) < 4 * st["S_se"], f"S {st['S']:.2f} vs {np.mean(Ss)}")
            check(f"[{mode}] bootstrap units: 4 seeds × 6 × 100 τ; lag-1 autocorrelation reported",
                  st["n_units"] == 24 and st["lag1_autocorr_25tau_source"] is not None,
                  f"r1 = {st['lag1_autocorr_25tau_source']:.2f}")
            te = doc["diagnostics"]["tau_eff_bulk"]
            if mode == "exact":
                et = float(exc_prof[geo["bulk"]].sum() * 25.0 * nb * len(SEEDS))
                want = et / (te["n_flip_down_X"] + te["n_coupled_form_X"])
                ok_m = te["method"].startswith("exact") and abs(te["excited_X_atom_time"] / et - 1) < 1e-9
            else:
                want = te["n_flip_down_X"] / (50 * math.exp(-G_X)) / (te["n_flip_down_X"] + te["n_coupled_form_X"])
                ok_m = te["method"].startswith("inferred")
            check(f"[{mode}] τ_eff = excited X time / (X flips down + X coupled Forms) in the bulk, loss split reported",
                  ok_m and abs(te["tau_eff"] / want - 1) < 1e-9 and abs(sum(te["loss_split"].values()) - 1) < 1e-12,
                  f"τ_eff {te['tau_eff']:.1f} [{te['tau_eff_ci95'][0]:.1f}, {te['tau_eff_ci95'][1]:.1f}] "
                  f"split {te['loss_split']}")
            ef = np.array(doc["descriptive"]["excited_fraction_X"]["D"])
            bb = geo["bulk"][:20]
            rel = abs((ef[bb] * nX[bb]).sum() / exc_prof[bb].sum() - 1)
            check(f"[{mode}] excited fraction of X in the near bulk recovers the injected profile (< 15 %)",
                  rel < (1e-9 if mode == "exact" else 0.15), f"rel err {rel:.3f}")
            u = doc["descriptive"]["xa_use"]["bands"]
            check(f"[{mode}] X–A excess: D − E = 0.004 per atom at [5,15) (CI covers), D0 − E CI covers 0, [2,8) too",
                  u["[5,15)"]["D_minus_E"]["ci95"][0] - 1e-12 <= 0.004 <= u["[5,15)"]["D_minus_E"]["ci95"][1] + 1e-12
                  and u["[5,15)"]["D0_minus_E"]["ci95"][0] - 1e-12 <= 0 <= u["[5,15)"]["D0_minus_E"]["ci95"][1] + 1e-12
                  and "[2,8)" in u, f"{u['[5,15)']['D_minus_E']['point']:.5f}")
            sens = doc["descriptive"]["pair_mix_sensitivity"]
            check(f"[{mode}] pair-mix sensitivity bracket present only in pair-mix mode",
                  (sens is not None) == (mode == "pair-mix"),
                  "" if sens is None else f"rows (min B, max B) {sens['Hlo']['row']}, {sens['Hhi']['row']}")
            check(f"[{mode}] result.json and the three plots written",
                  (root / "out" / "result.json").exists() and all((root / "out" / "media" / f).exists() for f in
                                                                  ("release_profile.png", "excited_fraction.png",
                                                                   "xa_excess.png")))
            with open(os.devnull, "w") as dn:
                so, sys.stdout = sys.stdout, dn
                try:
                    cd = cmd_components(root / "out", root)
                finally:
                    sys.stdout = so
            ef = cd["excess_excited_fraction_efold"]
            if mode == "exact":
                rc0 = (root / "out" / "result_components.json").read_bytes()
                with open(os.devnull, "w") as dn:
                    so, sys.stdout = sys.stdout, dn
                    try:
                        ud = cmd_useflux(root / "out", root)
                    finally:
                        sys.stdout = so
                # independent count: X–A coupled Form − Break straight from the rxn_hist lines of the analysed window
                r3 = load_side("E", 3, root)
                fb = np.where(geometry()["d"] >= ELL_S - 1e-9)[0]
                lines = [json.loads(x) for x in (root / run_id("E", 3) / "rxn_hist.jsonl").read_text().splitlines()]
                xpr = np.diff(np.array([x["xpair"] for x in lines], np.int64).reshape(len(lines), 2, 9, -1), axis=0)
                keep = [i for i in range(len(lines) - 1) if lines[i]["step"] * 0.001 >= r3.t0[0] - 1e-6
                        and lines[i]["step"] * 0.001 <= r3.t0[-1] + 1e-6]
                net3 = int((xpr[keep, 0, 1][:, fb] - xpr[keep, 1, 1][:, fb]).sum())
                got3 = ud["per_seed"]["3"]["X-A_E"] * float((r3.At[:, 0] * r3.tau[:, None])[:, fb].sum())
                check("[exact] D2 use flux: result_useflux.json + use_flux.png; the E-arm net X–A count matches the raw "
                      "xpair lines; Σ pairs = all; result.json and result_components.json untouched",
                      (root / "out" / "result_useflux.json").exists() and (root / "out" / "media" / "use_flux.png").exists()
                      and abs(got3 - net3) < 1e-6 and len(keep) == len(r3.tau)
                      and ud["far"]["all"]["form_D"] == sum(ud["far"][n]["form_D"] for n in PAIR_NAMES.values())
                      and (root / "out" / "result_components.json").read_bytes() == rc0
                      and json.loads((root / "out" / "result.json").read_text())["decision"] == doc["decision"],
                      f"net {net3} vs {got3:.3f}; U_far {ud['U_far_XA']:.2e}")
            check(f"[{mode}] D1 components: result_components.json + components.png, split check ok, P_far in [0, 1], "
                  f"result.json untouched",
                  (root / "out" / "result_components.json").exists() and (root / "out" / "media" / "components.png").exists()
                  and cd["check_Hx_plus_Hb_equals_H"]["ok"] and 0 <= cd["P_far"]["H"]["P_far"] <= 1
                  and json.loads((root / "out" / "result.json").read_text())["decision"] == doc["decision"],
                  f"P_far {cd['P_far']['H']['P_far']:.3f} ℓ_x {cd['components']['H_x']['ell']:.2f}")
            if mode == "exact":
                check("[exact] D1 e-folding of the excess excited fraction recovers the injected 20 σ exactly",
                      abs(ef["lambda"] - 20.0) < 1e-6 and ef["ci95"] is not None, f"{ef['lambda']:.6f} {ef['ci95']}")
            pj = json.loads((root / "out" / "pilot-diagnostics.json").read_text())
            check(f"[{mode}] pilot-diagnostics.json: S/z, E baseline, excited fractions, τ_eff split (+ checks, rule)",
                  set(pj) == {"id", "pilot", "window", "source", "E_baseline_h_E_per_atom_tau", "excited_fraction_X",
                              "tau_eff_bulk", "cross_checks", "stopping_rule"} and pj["source"]["n_units"] == 6
                  and "loss_split" in pj["tau_eff_bulk"])

    # ---- in-memory pooled statistics: rows and G1
    up = np.where(X.bin_edges()[1:] <= X.R_E + 1e-9, area, 0.0)
    up = up / up.sum()

    def pooled_synth(name, ell, Ss_, e_art=0.0, noise=1.0, nboot=2000):
        rng = np.random.Generator(np.random.PCG64(zlib.crc32(name.encode())))
        D, E = [], []
        for S in Ss_:
            HD, AD = synth_H(ell, S, rng, area, L, nb, noise=noise)
            HE, AE = synth_H(0.0, 0.0, rng, area, L, nb, noise=noise)
            HE = HE + e_art * S * 25.0 * up                      # a fake vent uptake in E (fraction of D's S)
            D.append(synth_run(HD, AD, rng))
            E.append(synth_run(HE, AE, rng))
        return pooled(D, E, geo, nboot=nboot)

    # D1 component pipeline in memory: carrier ℓ = 6 plus a bond component ℓ = 1 that dominates the source
    rng = np.random.Generator(np.random.PCG64(4711))
    D, E = [], []
    for S in Ss:
        hx, ax_ = synth_H(6.0, 0.25 * S, rng, area, L, nb, noise=0.3)
        hb, _ = synth_H(1.0, S, rng, area, L, nb, noise=0.3)
        ex_, _ = synth_H(0.0, 0.0, rng, area, L, nb, noise=0.3)
        eb_, _ = synth_H(0.0, 0.0, rng, area, L, nb, noise=0.3)
        for lst, a_, b_ in ((D, hx, hb), (E, ex_, eb_)):
            r = synth_run(a_ + b_, ax_, rng)
            r.Hx, r.Hb = a_, b_
            lst.append(r)
    cx, cb, ct = (pooled(D, E, geo, nboot=2000, H_attr=a) for a in ("Hx", "Hb", "H"))
    check("D1 in memory: H_x recovers ℓ = 6, H_b ℓ = 1, the single fit to H is pulled short",
          cx["ell_lo"] <= 6.0 <= cx["ell_hi"] and cb["ell_lo"] <= 1.0 <= cb["ell_hi"] + 0.1 and ct["ell"] < cx["ell"],
          f"ℓ_x {cx['ell']:.2f} [{cx['ell_lo']:.2f}, {cx['ell_hi']:.2f}] ℓ_b {cb['ell']:.2f} ℓ_H {ct['ell']:.2f}")
    # D2 use flux in memory: injected net X–A flux 1e-3 per X atom per τ at d ≥ ℓ_S in D, 0 in E (and X–X 4e-4 in D)
    nd_ = len(geo["d"])
    farm = geo["d"] >= ELL_S - 1e-9
    W2 = boot_weights(np.random.Generator(np.random.PCG64(99)), 4 * nb // 4, 2000)

    def uf_runs(noise, rng, drive):
        out = []
        for _ in range(4):
            xp = np.zeros((nb, 2, 9, nd_))
            base = rng.poisson(50.0, (nb, nd_)) if noise else np.full((nb, nd_), 50.0)
            extra = (rng.poisson(25.0, (nb, nd_)) if noise else np.full((nb, nd_), 25.0)) * farm * drive
            xp[:, 0, 1] = base + extra
            xp[:, 1, 1] = rng.poisson(50.0, (nb, nd_)) if noise else 50.0
            xp[:, 0, 0] = 10.0 * farm * drive
            At = np.zeros((nb, 3, nd_))
            At[:, 0] = 1000.0
            out.append(Run12(xp=xp, At=At, tau=np.full(nb, 25.0), info={}))
        return out
    rng = np.random.Generator(np.random.PCG64(5))
    u0 = useflux_stats(uf_runs(False, rng, 1), uf_runs(False, rng, 0), np.where(farm)[0], W2)
    check("D2 use flux, deterministic: X–A 1e-3 and all pairs 1.4e-3 recovered exactly; E arm 0",
          abs(u0["X-A"]["U_D_minus_E"] - 1e-3) < 1e-15 and abs(u0["all"]["U_D_minus_E"] - 1.4e-3) < 1e-15
          and u0["X-A"]["U_E"] == 0 and abs(u0["X-X"]["U_D_minus_E"] - 4e-4) < 1e-15,
          f"{u0['X-A']['U_D_minus_E']:.3e} {u0['all']['U_D_minus_E']:.3e}")
    cov = covE = 0
    for _ in range(20):
        u = useflux_stats(uf_runs(True, rng, 1), uf_runs(True, rng, 0), np.where(farm)[0], W2)
        cov += u["X-A"]["ci95"][0] <= 1e-3 <= u["X-A"]["ci95"][1]
        covE += u["X-A"]["U_E_ci95"][0] <= 0 <= u["X-A"]["U_E_ci95"][1]
    check("D2 use flux, Poisson noise: 95% CI covers the injected 1e-3 (≥ 17/20) and the E arm's 0 (≥ 17/20)",
          cov >= 17 and covE >= 17, f"{cov}/20, {covE}/20")
    st = pooled_synth("short ℓ = 2", 2.0, Ss)
    check("short ℓ = 2 → row 3", decide(st, False)["row"] == 3,
          f"ℓ̂ {st['ell']:.2f} [{st['ell_lo']:.2f}, {st['ell_hi']:.2f}]")
    st = pooled_synth("long ℓ = 14", 14.0, Ss, noise=0.5)
    check("long ℓ = 14 → row 2", decide(st, False)["row"] == 2,
          f"ℓ̂ {st['ell']:.2f} [{st['ell_lo']:.2f}, {st['ell_hi']:.2f}]")
    st = pooled_synth("null", 0.0, (0, 0, 0, 0))
    check("null D and E: G1 passes; the undetected source → row 3 with ℓ = 0",
          st["G1"]["pass"] and not st["source_detected"] and st["ell"] == 0 and decide(st, False)["row"] == 3,
          f"z_U {st['G1']['E_vent_uptake']['z']:.2f} z_N {st['G1']['E_near_release']['z']:.2f}")
    st = pooled_synth("E artefact", 6.0, Ss, e_art=0.3)
    check("E artefact (fake vent uptake, 30 % of S) → G1 fails → row 1",
          not st["G1"]["pass"] and decide(st, False)["row"] == 1, f"z {st['G1']['E_vent_uptake']['z']:.1f}")
    mk = lambda lo, hi, g1=True, det=True: {"G1": {"pass": g1}, "ell_lo": lo, "ell_hi": hi, "source_detected": det}
    check("row 1 comes first (G1 fails even with ℓ_lo ≥ ℓ_S)", decide(mk(6, 9, g1=False), False)["row"] == 1)
    check("row 2 at ℓ_lo = ℓ_S exactly", decide(mk(ELL_S, 9), False)["row"] == 2)
    check("row 3 at ℓ_hi just below ℓ_S", decide(mk(1, ELL_S - 1e-9), False)["row"] == 3)
    check("row 4 at ℓ_lo < ℓ_S = ℓ_hi (not yet extended)", decide(mk(3, ELL_S), False)["row"] == 4)
    check("row 4 still ambiguous after the extension → row 3", decide(mk(3, 6), True)["row"] == 3)
    check("extended and qualifying → row 2", decide(mk(5, 8), True)["row"] == 2)
    check("undetected source (ℓ = 0) → row 3", decide(mk(0, 0, det=False), False)["row"] == 3)
    check("lag-1 autocorrelation of four AR(1) φ = 0.5 series ≈ 0.5",
          abs(lag1([ar1(0.5, 4000, s) for s in range(4)]) - 0.5) < 0.05)
    if not quick:
        fails = sum(not pooled_synth(f"null G1 {k}", 3.0, Ss)["G1"]["pass"] for k in range(20))
        check("G1 false-fail rate on null twins ≤ 2/20", fails <= 2, f"{fails}/20")
        hits = 0
        for k in range(20):
            st = pooled_synth(f"ℓ6 {k}", 6.0, Ss)
            hits += st["ell_lo"] <= 6.0 <= st["ell_hi"]
        check("95 % CI coverage at ℓ = 6 ≥ 16/20", hits >= 16, f"{hits}/20")
    print(f"selftest {'PASSED' if ok else 'FAILED'} ({time.time() - t0:.0f}s)")
    return ok


def ar1(phi, n, seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    x = np.zeros(n)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + rng.normal()
    return x


# ============================================================================ CLI
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    sub.add_parser("smoke")
    p = sub.add_parser("selftest")
    p.add_argument("--quick", action="store_true")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=["pilot", "main", "extend"])
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--window-tau", type=int, default=WINDOW_TAU, help="1200 if the pilot stopping rule fires")
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--components", action="store_true", help="README Deviation D1: H_x / H_b re-analysis")
    p.add_argument("--use-flux", action="store_true", help="README Deviation D2: net coupled flux at d ≥ ℓ_S")
    p.add_argument("--no-extension", action="store_true", help="ignore extension runs even if complete")
    p.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "build":
        cmd_build(force=a.force)
    elif a.cmd == "smoke":
        sys.exit(0 if cmd_smoke() else 1)
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest(a.quick) else 1)
    elif a.cmd == "run":
        sys.exit(0 if cmd_run(a.set, a.jobs, a.window_tau) else 1)
    elif a.cmd == "status":
        print(STATUS.read_text() if STATUS.exists() else "no runner status")
    elif a.cmd == "analyze":
        if a.use_flux:
            cmd_useflux(a.out, use_extension=not a.no_extension)
        elif a.components:
            cmd_components(a.out, use_extension=not a.no_extension)
        else:
            cmd_analyze(a.pilot, a.out, use_extension=not a.no_extension)


if __name__ == "__main__":
    main()
