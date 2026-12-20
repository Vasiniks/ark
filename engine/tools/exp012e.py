"""exp-012e "Track A storage proof: do kinetic locks let carrier-delivered energy persist, and with which catalysis
arm?" on the GPU engine, as preregistered in lab/experiments/exp-012e-storage-trackA/README.md (commit 36fb2b6;
pre-run amendments R1–R6, commits c885cd1 and a7ea570). Spec v0.4-draft: ADR-0023 kinetic locks (arms A, F) on top of
v0.3 (ADR-0022 excitation, G_x = 10). Track A, designed chemistry, labelled "exp-012e storage".

    PY=oracle/.venv/bin/python        # build needs the oracle (numba); the rest numpy (+ matplotlib for media)
    $PY engine/tools/exp012e.py build [--force]               # 26 Track A exports (oracle; CPU)
    $PY engine/tools/exp012e.py selftest                      # synthetic known-answer tests + export tables (CPU)
    $PY engine/tools/exp012e.py smoke                         # GPU: nesting, locked run, throughput (scratch dir)
    $PY engine/tools/exp012e.py run --set pilot|main|crowd|control [--jobs 4]   # GPU, resumable, detached-friendly
    $PY engine/tools/exp012e.py status
    $PY engine/tools/exp012e.py analyze --pilot               # pilot-diagnostics.json (README "Pilot") only
    $PY engine/tools/exp012e.py analyze                       # result.json + media/*.png (README "Measurements")

Detached: nohup caffeinate -i $PY engine/tools/exp012e.py run --set main --jobs 4 >/dev/null 2>&1 &
  (the runner writes its own log to runs/exp-012e-<set>.stdout; per-run engine logs in runs/exp-012e-logs/).
GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox. At most 4 GPU jobs (MAX_JOBS).

Configurations (README "Setup"); name = <set>-<arm><G1>-<drive>-s<seed>, export runs/exp-012e-exports/<name>:
  dec    f = (X 0.40, A 0.56, C 0.04); arm {A, F} × G1 {0, 9} × drive {D: T_v = 3, E: T_v = 1} × seeds {1, 2}  16
  crowd  f = (0.40, 0.40, 0.20); the same 8 combinations, seed 1                                             8
  ctl    E* < B control: B_XA = +6, dec fractions, arm F, G1 9, D and E, seed 1                              2
  Every export: K = 3, valence 1, ε = 0, B_XA = +3 (ctl +6), every other B = +4, λ_C(X, A) = 3 = κ0 only,
  E* = (5, 20, 20), excitation law on (p_x = k_att·Δt = 0.1), G_x = 10 set explicitly (physics_overrides),
  kinetic-lock law on with the arm in meta.json and the ΔG table set directly (Track A, ADR-0023 oracle note 2):
  ΔG_XA = 9 in the G1 = 9 arms, all zero in the G1 = 0 twins (physics G1 stays at its §9 value 9; a table that
  is given does not use it). 4 vents R_v = 8 at the quarter points, N = 10⁴, L = 158.11. Start: the oracle's own
  initial_state (no bonds, all ground) with run seed = seed; every arm of one (fractions, seed) shares it.
Runs: 3000 τ from step 0, with exp-012b's observation flags (histogram every 25 τ, profile every τ) plus snapshots
  every τ; snapshots outside {every 10 τ in [1500, 3000]} ∪ {every τ in [2900, 3000]} are pruned while the run goes
  (pilot: every 10 τ in [0, 500] kept). Pilot (README "Pilot"): dec A9-D-s1 and F9-D-s1, 0–500 τ
  (runs/exp-012e-<name>-pilot); `run --set main` continues those two from the pilot's final state for 2500 τ
  (README: "part of the main runs, continued afterwards"); the other main runs go 0–3000 τ.

Analysis (README "Measurements", amendments R1–R6). Snapshot bonds are tracked by atom pair (i < j, key i·N + j).
  zone     bond midpoint (canonical torus midpoint x_lo + ½·minimg(x_hi − x_lo)) at d = distance to the nearest
           vent centre − R_E (R_E = 1.2 R_v = 9.6 σ, exp012c.molecules), far iff d ≥ ℓ_S = 4.7 σ; an X atom by
           its own position. Histogram quantities use exp-012c's bin rule (bin centre d ≥ ℓ_S, i.e. r ≥ 14.4 σ).
  S(100)   R1: windows t = 1500, 1600, …, 2900 τ (15 per run, non-overlapping); a far X–A bond at t survives if
           the same pair is bonded at every 10 τ snapshot t, t+10, …, t+100 (R5: far at t only; "stayed far"
           variant also descriptive). S = Σ survivors / Σ bonds over the (seed, window) units of the arm's
           decisive D G1 = 9 runs; CI = percentile block bootstrap over those units, 10 000, PCG64(12025).
  stock    far X–A bonds / far X atoms per snapshot; block i = snapshots in (1500 + 100i, 1600 + 100i] τ
           (10 each, exp-012c's end-labelled convention), mean per block.
  Δ_k      X_k(G1) = stock(D) − stock(E) per (seed, block); d = X_k(9) − X_k(0) paired within seed and block;
           Δ_k = mean d, t = mean/(sd/√n), df = n − 1 = 29, converted to an equivalent z (exp012c.z_equiv);
           passes iff Δ_k ≥ max(0.05 × mean stock(D, G1 = 0, arm k), 1e-3) and z ≥ 3 (R3).
  rows     1: any run's ledger does not close (ledger_error ≠ 0, atoms_ok/bonds_ok/ledger_ok, nominal Σ H closure),
           or an E arm's near-vs-far X–A gradient has |z| > 3, or the smoke's nesting is not bit-identical;
           2: A and F store; 3: only F; 4: only A; 5: neither.
  R2a      E (G1 = 9) far stock time course; drift = (mean of the last 500 τ − first 500 τ) / mean; Δ_k from the
           last 500 τ alongside (df = 9).
  R2b      far coupled X–A Forms per far X atom per τ in D (rxn_hist xpair, coupled Form, pair X–A, far bins;
           X atom-time from the profile), (seed, 100 τ) bootstrap CI; coupled fraction of far X–A births =
           coupled Forms / (coupled Forms + plain Forms + Swap-gained X–A). Flag if a storing arm's CI includes 0.
  R4       KM survival of far X–A bonds born in (2900, 3000] (absent at the previous 1 τ snapshot), censored at
           3000 τ; event time = first absent snapshot − birth snapshot.
  R6       n = C atoms within r_cat of a far X–A midpoint, Λ = Σ λ (§6.3, participants excluded), pooled over the
           late-window 10 τ snapshots, against Poisson μ = f_C·0.4·π·r_cat² = 0.201 and P(Λ ≥ 2κ0) = 0.018;
           environment baseline at a fixed grid of far points.
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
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
import threading
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp010b as X  # noqa: E402  (bins, run_done, now_iso, git_commit; nothing changed)
import exp012b as Y  # noqa: E402  (geometry, boot_weights, load_run12, closure, min_pair_distance)
import exp012c as E  # noqa: E402  (zone_bins, z_equiv)

REPO, BIN, RUNS = X.REPO, X.BIN, X.RUNS
EXP_DIR = REPO / "lab" / "experiments" / "exp-012e-storage-trackA"
EXPORTS = RUNS / "exp-012e-exports"
LOG_ROOT = RUNS / "exp-012e-logs"
STATUS = RUNS / "exp-012e-runner.json"
SMOKE_DIR = RUNS / "scratch-exp012e-smoke"
SIDECAR = "exp012e-run.json"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ============================================================================ preregistered constants (one block)
# README "Setup", "Measurements", "Outcome → action", "Pre-run amendments". Edit here only.
N_ATOMS = 10_000
DENSITY = 0.4
TYPES = ("X", "A", "C")                     # type index 0 carrier, 1 acceptor, 2 catalyst
VALENCE = (1, 1, 1)
FRACTIONS = {"dec": (0.40, 0.56, 0.04), "crowd": (0.40, 0.40, 0.20), "ctl": (0.40, 0.56, 0.04)}
COUNTS = {"dec": (4000, 5600, 400), "crowd": (4000, 4000, 2000), "ctl": (4000, 5600, 400)}
ESTAR = (5.0, 20.0, 20.0)
B_XA = {"dec": 3.0, "crowd": 3.0, "ctl": 6.0}
B_OTHER = 4.0
LAM_C_XA = 3.0                              # λ_C(X, A) = κ0; every other λ = 0
EPS = 0.0
G1_LOCK = 9.0                               # ΔG_XA in the locked arms (= §9 G1)
G_X = 10.0
KAPPA0 = 3.0
R_CAT = 2.0
PHYS_EXPECTED = {"k_att": 100.0, "dt": 0.001, "G0": 4.0, "G0s": 3.0, "kappa0": KAPPA0, "r_cat": R_CAT, "G1": 9.0}
LABEL = "exp-012e storage"
R_V = 8.0
VENT_AT = ((0.25, 0.25), (0.75, 0.25), (0.25, 0.75), (0.75, 0.75))
T_V = {"D": 3.0, "E": 1.0}
ARMS = ("A", "F")
G1S = (0, 9)
DRIVES = ("D", "E")
SEEDS = {"dec": (1, 2), "crowd": (1,), "ctl": (1,)}
SET_OF = {"main": "dec", "crowd": "crowd", "control": "ctl"}
TOTAL_TAU = 3000
PILOT_TAU = 500
SNAP_EVERY = 1000                           # steps (1 τ); pruned to the keep set below
HIST_EVERY = 25_000                         # 25 τ histogram blocks (exp-012b)
PROFILE_EVERY = 1000
N_OBS = 1000
N_BOOT = 10_000
BOOT_SEED = 12025
ELL_S = X.ELL_S                             # 4.7 σ
R_E = X.R_E                                 # 9.6 σ
S_MIN, S_CI_LO_MIN = 0.5, 0.4               # (i) persistence
REL_FLOOR, ABS_FLOOR, Z_MIN = 0.05, 1e-3, 3.0   # (ii) excess (R3)
CHECK_Z = 3.0                               # row 1: E-arm vent-centred gradient |z| > 3
DRIFT_MAX = 0.10                            # R2a
MU_PRED = {"dec": 0.04 * DENSITY * math.pi * R_CAT ** 2, "crowd": 0.20 * DENSITY * math.pi * R_CAT ** 2}
P_LAM2K0_TARGET = 0.018                     # exp-012d median far-zone P(Λ ≥ 2κ0)
BULK_D = 15.0                               # pilot "bulk" (exp-012b): d > 15 σ
MAX_JOBS = 4
SMOKE_TAU = 20
SMOKE_HIST_EVERY = 5000
POLL_S = 20.0
PAIR_XA = 0 * 3 + 1                         # histogram pair index lo·K + hi of (X, A)

ACTIONS = {
    1: "Check fails: stop and debug. Nothing is interpreted.",
    2: "A and F both store: accept ADR-0023 with arm A (the smaller change that nests v0.3). Spec v0.4. "
       "Next: Track B on v0.4 (exp-013 candidate).",
    3: "Only F stores: accept ADR-0023 with arm F. Spec v0.4, re-labelled kinetics (ADR-0023 oracle note 1). "
       "Next: Track B on v0.4.",
    4: "Only A stores: not expected (F's barriers ≥ A's). Treat as a pipeline error: debug once (Deviations). "
       "If it is confirmed, accept with arm A and record it.",
    5: "Neither stores: reject ADR-0023. Record option D (v0.3, 'drive without storage') as where this law set "
       "stops. STRATEGY turns to the §3.5 prior review.",
}
R2B_FLAG = "stores, but carrier delivery not shown (thermally formed at the vents and exported)"


@dataclasses.dataclass(frozen=True)
class TP:
    """Time plan of the analysis (τ). The README values are the defaults; the smoke uses a scaled copy."""
    late: tuple = (1500.0, 3000.0)
    block: float = 100.0
    coarse: float = 10.0
    fine: tuple = (2900.0, 3000.0)
    fine_dt: float = 1.0
    s_span: float = 100.0
    s_curve: tuple = tuple(float(x) for x in range(10, 1001, 10))
    fine_curve: tuple = tuple(float(x) for x in range(1, 51))
    last_part: float = 500.0
    km_grid: tuple = tuple(float(x) for x in range(0, 101))

    def coarse_times(self):
        n = int(round((self.late[1] - self.late[0]) / self.coarse))
        return [self.late[0] + k * self.coarse for k in range(n + 1)]

    def fine_times(self):
        n = int(round((self.fine[1] - self.fine[0]) / self.fine_dt))
        return [self.fine[0] + k * self.fine_dt for k in range(n + 1)]

    def nblocks(self):
        return int(round((self.late[1] - self.late[0]) / self.block))

    def window_starts(self):
        """R1: non-overlapping windows t = late0 + k·block with t + s_span ≤ late1."""
        return [self.late[0] + k * self.block for k in range(self.nblocks())
                if self.late[0] + k * self.block + self.s_span <= self.late[1] + 1e-9]


TP_MAIN = TP()
TP_SMOKE = TP(late=(0.0, 20.0), block=5.0, coarse=1.0, fine=(10.0, 20.0), fine_dt=1.0, s_span=5.0,
              s_curve=tuple(float(x) for x in range(1, 11)), fine_curve=tuple(float(x) for x in range(1, 6)),
              last_part=10.0, km_grid=tuple(float(x) for x in range(0, 11)))


def tstep(t):
    return int(round(t * 1000))


# ============================================================================ configurations and exports
def cfg_name(c):
    return f"{c['set']}-{c['arm']}{c['g1']}-{c['drive']}-s{c['seed']}"


def configs(set_):
    if set_ in ("dec", "crowd"):
        # README Deviation D1: projected 4.0-4.2 h > 4 h, so the preregistered fallback cuts the crowd set to its
        # arm A/F x G1 = 9 D/E runs (4 runs; 22 in total).
        g1s = (9,) if set_ == "crowd" else G1S
        return [{"set": set_, "arm": a, "g1": g, "drive": d, "seed": s}
                for s in SEEDS[set_] for a in ARMS for g in g1s for d in DRIVES]
    if set_ == "ctl":
        return [{"set": "ctl", "arm": "F", "g1": 9, "drive": d, "seed": 1} for d in DRIVES]
    raise SystemExit(f"unknown set {set_}")


ALL_CFGS = configs("dec") + configs("crowd") + configs("ctl")
PILOT_CFGS = [{"set": "dec", "arm": a, "g1": 9, "drive": "D", "seed": 1} for a in ARMS]


def dG_table(g1):
    t = [[0.0] * 3 for _ in range(3)]
    if g1:
        t[0][1] = t[1][0] = float(G1_LOCK)
    return t


def designed_chemistry(c, with_dG=True):
    """README "Setup" table: exp-012b's carrier chemistry with fractions per set, B_XA per set, the ΔG table."""
    K = 3
    B = [[B_OTHER] * K for _ in range(K)]
    B[0][1] = B[1][0] = B_XA[c["set"]]
    lam = [[[0.0] * K for _ in range(K)] for _ in range(K)]
    lam[2][0][1] = lam[2][1][0] = LAM_C_XA
    d = {"valence": list(VALENCE), "fractions": list(FRACTIONS[c["set"]]), "eps": [[EPS] * K for _ in range(K)],
         "B": B, "lam": lam, "Estar": list(ESTAR), "label": LABEL}
    if with_dG:
        d["dG"] = dG_table(c["g1"])
    return {"designed": d}


def box_L():
    return float(np.float32(math.sqrt(N_ATOMS / DENSITY)))


def vents_for(T, L):
    return [{"x": a * L, "y": b * L, "R": R_V, "T": float(T)} for a, b in VENT_AT]


def export_dir(c):
    return EXPORTS / cfg_name(c)


def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def build_export(c, out, lock=True):
    """Oracle Simulation with the designed chemistry; excitation on (G_x = 10 override), kinetic lock on with the
    arm (lock=False: the v0.3 twin used by the nesting smoke only); the oracle's initial state, f32-exact."""
    import ark_export as ax
    from ark_oracle.simulation import Simulation
    L = ax.f32_box(N_ATOMS, DENSITY)
    assert L == box_L() and abs(L - 158.11) < 0.005, L
    vents = vents_for(T_V[c["drive"]], L)
    cfg = ax.make_config(N_ATOMS, L, 0, c["seed"], vents, chemistry=designed_chemistry(c, with_dG=lock),
                         overrides={"G_x": G_X}, law_excitation=True, law_kinetic_lock=lock,
                         kinetic_lock_arm=c["arm"] if lock else "A")
    sim = Simulation(cfg)
    ph = sim.phys
    assert ph.G_x == G_X
    for k, v in PHYS_EXPECTED.items():
        assert getattr(ph, k) == v, (k, getattr(ph, k))
    assert abs(ph.p_att_eff - 0.1) < 1e-15
    assert sim.chem.track == "A" and LABEL in sim.chem.label
    assert list(sim.initial_counts) == list(COUNTS[c["set"]]), sim.initial_counts
    Bt = np.full((3, 3), B_OTHER)
    Bt[0, 1] = Bt[1, 0] = B_XA[c["set"]]
    assert np.array_equal(sim.Btab, Bt) and np.all(sim.eps == EPS)
    lam = np.zeros((3, 3, 3))
    lam[2, 0, 1] = lam[2, 1, 0] = LAM_C_XA
    assert np.array_equal(sim.lam, lam)
    assert bool(sim.law_x) and list(sim.Estar) == list(ESTAR) and abs(sim.p_x - 0.1) < 1e-15 and not np.any(sim.e)
    assert bool(sim.law_lock) == lock
    if lock:
        assert sim.lock_arm == c["arm"] and np.array_equal(sim.dG, np.array(dG_table(c["g1"])))
    else:
        assert not np.any(sim.dG)
    assert np.all(sim.bonds < 0)
    sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
    sim._refresh()
    sim.U0 = sim.recompute_U()
    dmin = Y.min_pair_distance(sim.pos, L)
    assert dmin > 1.0, f"overlap: min distance {dmin}"
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    ax.write_bin(tmp / "pos.f64", sim.pos, "<f8")
    ax.write_bin(tmp / "types.i32", sim.types, "<i4")
    ax.write_bin(tmp / "bonds.i32", sim.bonds, "<i4")
    ax.write_excited(tmp, sim)
    meta = ax.export_meta(sim, 0, vents, {"density": DENSITY, "pre_steps": 0, "has_forces": False, "traj": [],
                                          "experiment": "exp-012e", "track": "A (designed, labelled)",
                                          "min_pair_distance": dmin,
                                          "exp012e": {**c, "name": cfg_name(c), "lock": lock}})
    assert meta["physics_overrides"]["G_x"] == G_X and meta["Estar"] == list(ESTAR)
    if lock:
        assert meta["law_kinetic_lock"] is True and meta["kinetic_lock_arm"] == c["arm"]
        assert meta["dG"] == dG_table(c["g1"])
    else:
        assert "law_kinetic_lock" not in meta
    ax.write_meta(tmp / "meta.json", meta)
    out = pathlib.Path(out)
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    return {"name": cfg_name(c), "dir": str(out), "L": L, "min_pair_distance": dmin, "lock": lock,
            "pos_sha256": sha(out / "pos.f64")}


def start_hashes(d):
    return tuple(sha(pathlib.Path(d) / f) for f in ("pos.f64", "types.i32", "bonds.i32", "e.i8"))


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep, ref = [], {}
    for c in ALL_CFGS:
        d = export_dir(c)
        if (d / "meta.json").exists() and not force:
            r = {"name": cfg_name(c), "dir": str(d), "existing": True}
        else:
            t0 = time.time()
            r = build_export(c, d)
            r["seconds"] = round(time.time() - t0, 1)
        # README "Start": every arm of one (fractions, seed) starts from the same state
        key = (COUNTS[c["set"]], c["seed"])
        st = start_hashes(d)
        if key not in ref:
            ref[key] = st
        elif st != ref[key]:
            raise SystemExit(f"{cfg_name(c)}: start state differs from the other arms of {key}")
        rep.append(r)
        print(json.dumps(r), flush=True)
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "exports": rep}, indent=1))
    return rep


def check_exports():
    """Selftest: every export's tables, fractions, flags and ΔG against the README; shared start states."""
    out = []
    ref = {}
    L = box_L()
    for c in ALL_CFGS:
        d = export_dir(c)
        name = cfg_name(c)
        if not (d / "meta.json").exists():
            out.append((f"export {name} exists", False, "run `build` first"))
            continue
        m = json.loads((d / "meta.json").read_text())
        errs = []
        ty = np.fromfile(d / "types.i32", "<i4")
        bo = np.fromfile(d / "bonds.i32", "<i4")
        e = np.fromfile(d / "e.i8", "i1") if (d / "e.i8").exists() else None
        if np.bincount(ty, minlength=3).tolist() != list(COUNTS[c["set"]]) or m["type_counts"] != list(COUNTS[c["set"]]):
            errs.append(f"counts {np.bincount(ty).tolist()}")
        fr = np.array(COUNTS[c["set"]]) / N_ATOMS
        if not np.allclose(fr, FRACTIONS[c["set"]], atol=0, rtol=1e-12):
            errs.append(f"fractions {fr}")
        Bt = np.full((3, 3), B_OTHER)
        Bt[0, 1] = Bt[1, 0] = B_XA[c["set"]]
        if not np.array_equal(np.array(m["b"]), Bt):
            errs.append(f"B {m['b']}")
        lam = np.zeros((3, 3, 3))
        lam[2, 0, 1] = lam[2, 1, 0] = LAM_C_XA
        if not np.array_equal(np.array(m["lam"]), lam):
            errs.append("lam")
        if not np.all(np.array(m["eps"]) == EPS):
            errs.append("eps")
        if m.get("Estar") != list(ESTAR) or (c["set"] != "ctl" and B_XA[c["set"]] > ESTAR[0]):
            errs.append(f"Estar {m.get('Estar')}")
        if c["set"] == "ctl" and not ESTAR[0] < B_XA["ctl"]:
            errs.append("control must have E*_X < B_XA")
        want_dG = dG_table(c["g1"])
        if m.get("dG") != want_dG:
            errs.append(f"dG {m.get('dG')} ≠ {want_dG}")
        if not (m.get("law_kinetic_lock") is True and m.get("kinetic_lock_arm") == c["arm"]):
            errs.append(f"lock flags {m.get('law_kinetic_lock')} {m.get('kinetic_lock_arm')}")
        if not m.get("law_excitation"):
            errs.append("excitation law off")
        if (m.get("physics_overrides") or {}).get("G_x") != G_X or m["physics"]["G_x"] != G_X:
            errs.append(f"G_x {m['physics'].get('G_x')} overrides {m.get('physics_overrides')}")
        for k, v in PHYS_EXPECTED.items():
            if m["physics"].get(k) != v:
                errs.append(f"physics {k} = {m['physics'].get(k)}")
        if m["n"] != N_ATOMS or m["l"] != L or m["valence"] != list(VALENCE):
            errs.append(f"N/L/valence {m['n']} {m['l']} {m['valence']}")
        vc = m["vents_cfg"]
        if len(vc) != 4 or any(v["R"] != R_V or v["T"] != T_V[c["drive"]] for v in vc) or \
                sorted((round(v["x"] / L, 6), round(v["y"] / L, 6)) for v in vc) != sorted(VENT_AT):
            errs.append(f"vents {vc}")
        if m["run_seed"] != c["seed"] or m["step"] != 0:
            errs.append(f"run seed / step {m['run_seed']} {m['step']}")
        if np.any(bo >= 0) or e is None or np.any(e != 0):
            errs.append("start state not 'no bonds, all ground'")
        if m.get("spec_version") != "v0.4-draft":
            errs.append(f"spec {m.get('spec_version')}")
        if LABEL not in json.dumps(m.get("chemistry")):
            errs.append("label")
        key = (COUNTS[c["set"]], c["seed"])
        st = start_hashes(d)
        if ref.setdefault(key, st) != st:
            errs.append("start state differs from the other arms of the same set and seed")
        out.append((f"export {name}: README tables, fractions, ΔG, flags", not errs, "; ".join(errs)))
    # decisive and crowd of seed 1 share positions (initial_state depends on N and the run seed only)
    p1 = [export_dir(c) / "pos.f64" for c in ALL_CFGS if c["seed"] == 1]
    if all(p.exists() for p in p1):
        out.append(("all seed-1 exports share positions", len({sha(p) for p in p1}) == 1, ""))
    return out


# ============================================================================ runs
def run_id(c, kind="main"):
    return f"exp-012e-{cfg_name(c)}" + ("-pilot" if kind == "pilot" else "")


def keep_steps(kind):
    if kind == "pilot":
        return set(range(0, tstep(PILOT_TAU) + 1, tstep(10)))
    s = set(range(tstep(TP_MAIN.late[0]), tstep(TP_MAIN.late[1]) + 1, tstep(TP_MAIN.coarse)))
    return s | set(range(tstep(TP_MAIN.fine[0]), tstep(TP_MAIN.fine[1]) + 1, tstep(TP_MAIN.fine_dt)))


def plan(which):
    if which == "pilot":
        return [{"id": run_id(c, "pilot"), "cfg": c, "name": cfg_name(c), "kind": "pilot", "set": which,
                 "start_step": 0, "steps": tstep(PILOT_TAU), "state": str(export_dir(c)), "parent": None}
                for c in PILOT_CFGS]
    if which not in SET_OF:
        raise SystemExit(f"unknown set {which}")
    out = []
    for c in configs(SET_OF[which]):
        r = {"id": run_id(c), "cfg": c, "name": cfg_name(c), "kind": "main", "set": which, "start_step": 0,
             "steps": tstep(TOTAL_TAU), "state": str(export_dir(c)), "parent": None}
        if c in PILOT_CFGS:
            pid = run_id(c, "pilot")
            r.update(start_step=tstep(PILOT_TAU), steps=tstep(TOTAL_TAU - PILOT_TAU),
                     state=str(RUNS / pid / "final_state"), parent=pid)
        out.append(r)
    return out


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None):
    return [str(BIN), "run", "--state", r["state"], "--steps", str(steps or r["steps"]), "--n-obs", str(N_OBS),
            "--run-id", run_id_ or r["id"], "--experiment", "exp-012e", "--out", str(out or RUNS),
            "--rxn-hist-width", str(X.HIST_W), "--rxn-hist-bins", str(X.HIST_BINS),
            "--hist-every", str(hist_every or HIST_EVERY), "--profile-every", str(PROFILE_EVERY),
            "--snapshot-every", str(SNAP_EVERY)]


def read_sidecar(rdir):
    try:
        return json.loads((pathlib.Path(rdir) / SIDECAR).read_text())
    except Exception:
        return None


def prune_snapshots(rdir, keep):
    sd = pathlib.Path(rdir) / "snapshots"
    n = 0
    if not sd.exists():
        return 0
    for f in list(sd.iterdir()):
        try:
            st = int(f.stem.split("_")[1])
        except (IndexError, ValueError):
            continue
        if st not in keep:
            try:
                f.unlink()
                n += 1
            except FileNotFoundError:
                pass
    return n


def kept_complete(rdir, kind):
    sd = pathlib.Path(rdir) / "snapshots"
    return all((sd / f"pos_{s}.f32").exists() and (sd / f"bonds_{s}.i32").exists() for s in keep_steps(kind))


def is_done(r, root=None):
    rdir = (root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    if sc is None:
        return False
    return (X.run_done(rdir, r["start_step"] + r["steps"]) and kept_complete(rdir, r["kind"])
            and all(sc.get(k) == r[k] for k in ("name", "kind", "start_step", "steps")))


def in_progress_elsewhere(r, stale_s=600):
    p = RUNS / r["id"] / "progress.json"
    if not p.exists():
        return False
    try:
        pr = json.loads(p.read_text())
    except Exception:
        return False
    return pr.get("status") != "done" and time.time() - p.stat().st_mtime < stale_s


def check_config(c, rdir):
    """The engine used the config's laws, arm, ΔG, G_x, E*, vents and counts (README "Setup")."""
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    ex = cfg.get("excitation") or {}
    kl = cfg.get("kinetic_lock") or {}
    errs = []
    if not ex.get("on") or ex.get("G_x") != G_X or [float(v) for v in ex.get("Estar", [])] != list(ESTAR) \
            or abs(float(ex.get("p_x_effective", -1)) - 0.1) > 1e-12:
        errs.append(f"excitation {ex}")
    if not cfg.get("law_kinetic_lock") or kl.get("arm") != c["arm"]:
        errs.append(f"lock {cfg.get('law_kinetic_lock')} arm {kl.get('arm')}")
    if kl.get("dG") is None or not np.array_equal(np.array(kl["dG"], float), np.array(dG_table(c["g1"]))):
        errs.append(f"dG {kl.get('dG')}")
    if c["arm"] == "F" and kl.get("kappa0_cap") != KAPPA0:
        errs.append(f"kappa0_cap {kl.get('kappa0_cap')}")
    if cfg.get("spec_version") != "v0.4-draft":
        errs.append(f"spec {cfg.get('spec_version')}")
    if {float(v["T"]) for v in cfg["vents"]} != {T_V[c["drive"]]} or len(cfg["vents"]) != 4:
        errs.append(f"vents {cfg['vents']}")
    if list(cfg.get("type_counts") or []) != list(COUNTS[c["set"]]):
        errs.append(f"type_counts {cfg.get('type_counts')}")
    return errs


class Logger:
    def __init__(self, path):
        self.path = pathlib.Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.tty = sys.stdout.isatty()
        self.lock = threading.Lock()

    def __call__(self, msg):
        with self.lock:
            with open(self.path, "a") as f:
                f.write(msg + "\n")
            if self.tty:
                print(msg, flush=True)


def run_jobs(runs, jobs, log, which):
    """Resumable runner (X.run_jobs plus live snapshot pruning): done runs are skipped, runs in progress in another
    runner are skipped, an incomplete run directory is deleted and restarted from its start state."""
    jobs = max(1, min(int(jobs), MAX_JOBS))
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    todo = [r for r in runs if not is_done(r)]
    busy = [r["id"] for r in todo if in_progress_elsewhere(r)]
    if busy:
        log(f"skipping runs in progress elsewhere: {busy}")
    queue = [r for r in todo if r["id"] not in busy]
    st = {"done": len(runs) - len(todo), "failed": [], "running": [], "skipped_busy": busy}
    lock = threading.Lock()

    def status():
        STATUS.write_text(json.dumps({"experiment": "exp-012e", "set": which, "updated": X.now_iso(), "jobs": jobs,
                                      "total": len(runs), **st}, indent=1))

    def finish(r, rdir):
        errs = check_config(r["cfg"], rdir)
        if errs:
            log(f"{r['id']}: config.json does not match the configuration ({'; '.join(errs)}); not marked done")
            return
        n = prune_snapshots(rdir, keep_steps(r["kind"]))
        (rdir / SIDECAR).write_text(json.dumps({
            **{k: r[k] for k in ("name", "kind", "set", "start_step", "steps", "state", "parent")}, "cfg": r["cfg"],
            "state_meta_sha256": sha(pathlib.Path(r["state"]) / "meta.json"), "git_commit": X.git_commit(),
            "pruned_at_finish": n, "completed": X.now_iso()}, indent=1))

    def worker():
        while True:
            with lock:
                if not queue:
                    return
                r = queue.pop(0)
                st["running"].append(r["id"])
                status()
            rdir = RUNS / r["id"]
            shutil.rmtree(rdir, ignore_errors=True)
            keep = keep_steps(r["kind"])
            t0 = time.time()
            with open(LOG_ROOT / f"{r['id']}.log", "w") as lf:
                p = subprocess.Popen(engine_cmd(r), stdout=lf, stderr=subprocess.STDOUT)
                while p.poll() is None:
                    time.sleep(POLL_S)
                    prune_snapshots(rdir, keep)
                rc = p.returncode
            if rc == 0:
                finish(r, rdir)
            ok = rc == 0 and is_done(r)
            with lock:
                st["running"].remove(r["id"])
                if ok:
                    st["done"] += 1
                else:
                    st["failed"].append(r["id"])
                status()
                log(f"[{X.now_iso()}] {r['id']}: {'done' if ok else f'FAILED rc={rc}'} ({time.time() - t0:.0f}s) "
                    f"{st['done']}/{len(runs)}")

    status()
    ths = [threading.Thread(target=worker) for _ in range(jobs)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    status()
    log(f"[{X.now_iso()}] finished {which}: {st['done']}/{len(runs)}, failed: {st['failed']}, busy: {busy}")
    return not st["failed"] and not busy


def cmd_run(which, jobs):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    runs = plan(which)
    for r in runs:
        if r["parent"] and not is_done({**r, "id": r["parent"], "kind": "pilot", "name": r["name"], "start_step": 0,
                                        "steps": tstep(PILOT_TAU)}):
            raise SystemExit(f"{r['id']} continues the pilot {r['parent']}, which is not done: run --set pilot first")
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    log = Logger(RUNS / f"exp-012e-{which}.stdout")
    log(f"[{X.now_iso()}] exp-012e run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs, git "
        f"{X.git_commit()}")
    return run_jobs(runs, jobs, log, which)


def cmd_status():
    for which in ("pilot", "main", "crowd", "control"):
        for r in plan(which):
            rdir = RUNS / r["id"]
            p = rdir / "progress.json"
            s = "missing"
            if p.exists():
                try:
                    pr = json.loads(p.read_text())
                    s = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
                except Exception:
                    s = "progress.json unreadable"
            print(f"{which:8s} {r['id']:36s} {'DONE' if is_done(r) else '    '} {s}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ snapshot data
def mi(d, L):
    h = 0.5 * L
    return np.where(d > h, d - L, np.where(d < -h, d + L, d))


def wr(x, L):
    x = x - L * np.floor(x / L)
    x = np.where(x >= L, x - L, x)
    return np.where(x < 0.0, 0.0, x)


def midpoints(pos, i, j, L):
    """Canonical torus midpoint of pairs i < j (oracle reactions.pair_midpoint)."""
    assert np.all(i < j)
    return wr(pos[i] + 0.5 * mi(pos[j] - pos[i], L), L)


def vent_d(pts, L, vc):
    """d = torus distance to the nearest vent centre − R_E (exp012c.molecules, exp012d.vent_distance)."""
    r = np.full(len(pts), np.inf)
    for v in vc:
        dv = pts - np.asarray(v)[None, :]
        dv -= L * np.round(dv / L)
        r = np.minimum(r, np.hypot(dv[:, 0], dv[:, 1]))
    return r - R_E


def is_far(d):
    return np.asarray(d) >= ELL_S - 1e-9


def catalysis_at(mid, i, j, pos, types, lam, L, rcat=R_CAT, cat_type=2, chunk=512):
    """§6.3 Λ about each midpoint (atoms c ∉ {i, j}, |x_c − m| < r_cat strict, minimum image) and n = number of
    type-`cat_type` atoms counted the same way. Only atoms whose type has a nonzero λ for the pair's types, or is
    the catalyst type, can contribute, so only those are visited."""
    n = np.zeros(len(mid), np.int64)
    Lam = np.zeros(len(mid))
    if len(mid) == 0:
        return n, Lam
    ti, tj = types[i], types[j]
    rel = np.where((lam[:, ti, tj] != 0).any(1) | (np.arange(lam.shape[0]) == cat_type))[0]
    cand = np.where(np.isin(types, rel))[0]
    for s in range(0, len(mid), chunk):
        m = mid[s:s + chunk]
        dx = mi(pos[cand][None, :, 0] - m[:, None, 0], L)
        dy = mi(pos[cand][None, :, 1] - m[:, None, 1], L)
        inside = (dx * dx + dy * dy < rcat * rcat) & (cand[None, :] != i[s:s + chunk, None]) & \
                 (cand[None, :] != j[s:s + chunk, None])
        tc = types[cand]
        n[s:s + chunk] = (inside & (tc[None, :] == cat_type)).sum(1)
        Lam[s:s + chunk] = np.where(inside, lam[tc[None, :], ti[s:s + chunk, None], tj[s:s + chunk, None]], 0.0).sum(1)
    return n, Lam


def snap_summary(pos, bonds, types, L, vc, lam, K=3):
    """One snapshot: X–A bonds (sorted keys i·N + j, i < j) with midpoint d, far flag, n_C and Λ; far / non-far X
    atom counts and X–A counts; bond counts by type pair (all, and far by midpoint)."""
    N = len(types)
    ii, kk = np.nonzero(bonds >= 0)
    jj = bonds[ii, kk].astype(np.int64)
    m = ii < jj
    i, j = ii[m].astype(np.int64), jj[m]
    ti, tj = types[i], types[j]
    lo, hi = np.minimum(ti, tj), np.maximum(ti, tj)
    pidx = lo * K + hi
    mid_all = midpoints(pos, i, j, L) if len(i) else np.zeros((0, 2))
    d_all = vent_d(mid_all, L, vc) if len(i) else np.zeros(0)
    far_all = is_far(d_all)
    xa = (lo == 0) & (hi == 1)
    keys = i[xa] * N + j[xa]
    o = np.argsort(keys)
    xi, xj = i[xa][o], j[xa][o]
    d = d_all[xa][o]
    n, Lam = catalysis_at(mid_all[xa][o], xi, xj, pos, types, lam, L)
    dX = vent_d(pos[types == 0], L, vc)
    fX = is_far(dX)
    far = is_far(d)
    return {"keys": keys[o], "d": d, "far": far, "n": n, "lam": Lam,
            "nX_far": int(fX.sum()), "nX_near": int((~fX).sum()),
            "xa_far": int(far.sum()), "xa_near": int((~far).sum()),
            "pairs_all": np.bincount(pidx, minlength=K * K), "pairs_far": np.bincount(pidx[far_all], minlength=K * K)}


class RunCtx:
    """Static facts of one run directory (types, L, vents, λ table, B table, dt)."""

    def __init__(self, rdir):
        self.rdir = pathlib.Path(rdir)
        cfg = json.loads((self.rdir / "config.json").read_text())
        self.cfg = cfg
        meta = json.loads((self.rdir / "final_state" / "meta.json").read_text())
        self.N, self.L = int(cfg["N"]), float(cfg["L"])
        self.vc = [[float(v["x"]), float(v["y"])] for v in cfg["vents"]]
        self.lam = np.asarray(meta["lam"], float)
        self.Bt = np.asarray(meta["b"], float)
        self.types = np.fromfile(self.rdir / "final_state" / "types.i32", "<i4").astype(np.int64)
        if float(cfg["dt"]) != 0.001:
            raise ValueError(f"{rdir}: dt {cfg['dt']}")
        if float(cfg["physics"]["r_cat"]) != R_CAT:
            raise ValueError(f"{rdir}: r_cat {cfg['physics']['r_cat']}")
        st = pathlib.Path(cfg["state_dir"]) / "types.i32"
        if st.exists() and not np.array_equal(np.fromfile(st, "<i4"), self.types):
            raise ValueError(f"{rdir}: final types differ from the start state's (atom order)")

    def load(self, step):
        sd = self.rdir / "snapshots"
        pos = np.fromfile(sd / f"pos_{step}.f32", "<f4").astype(np.float64)
        bonds = np.fromfile(sd / f"bonds_{step}.i32", "<i4")
        if pos.size != 2 * self.N or bonds.size != 4 * self.N:
            raise ValueError(f"{self.rdir} step {step}: snapshot size ≠ N")
        return pos.reshape(-1, 2), bonds.reshape(-1, 4).astype(np.int64)

    def series(self, times, check_first=True):
        out = []
        for k, t in enumerate(times):
            pos, bonds = self.load(tstep(t))
            if check_first and k in (0, len(times) - 1):
                errs = snapshot_errors(pos, bonds, self.types, np.array(VALENCE), self.L)
                if errs:
                    raise ValueError(f"{self.rdir} t {t}: {errs}")
            s = snap_summary(pos, bonds, self.types, self.L, self.vc, self.lam)
            s["t"] = float(t)
            out.append(s)
        return out


def snapshot_errors(pos, bonds, types, valence, L):
    """exp012d.snapshot_errors (copied to avoid its numba/oracle imports at load time)."""
    errs = []
    if not (np.all(pos >= 0.0) and np.all(pos < L)):
        errs.append("position outside [0, L)")
    N = len(bonds)
    if not (np.all(bonds >= -1) and np.all(bonds < N)):
        errs.append("bond id out of range")
    i, k = np.nonzero(bonds >= 0)
    j = bonds[i, k]
    if np.any(i == j):
        errs.append("self bond")
    deg = (bonds >= 0).sum(1)
    if np.any(deg > valence[types]):
        errs.append("degree above valence")
    if not np.all((bonds >= 0) == (np.arange(bonds.shape[1])[None, :] < deg[:, None])):
        errs.append("bond row not left-packed")
    a, b = np.minimum(i, j), np.maximum(i, j)
    _, c = np.unique(a * N + b, return_counts=True)
    if np.any(c != 2):
        errs.append("bond table not symmetric")
    return errs


# ============================================================================ tracking statistics
def continuation(keys_list):
    """cont[m][k]: number of consecutive later snapshots m+1, m+2, … in which keys_list[m][k] is present
    (sorted unique int64 keys per snapshot)."""
    M = len(keys_list)
    cont = [None] * M
    cont[M - 1] = np.zeros(len(keys_list[M - 1]), np.int64)
    for m in range(M - 2, -1, -1):
        a, b = keys_list[m], keys_list[m + 1]
        if len(b) == 0 or len(a) == 0:
            cont[m] = np.zeros(len(a), np.int64)
            continue
        idx = np.minimum(np.searchsorted(b, a), len(b) - 1)
        hit = b[idx] == a
        cont[m] = np.where(hit, cont[m + 1][idx] + 1, 0)
    return cont


def tracking(series):
    """cont over all X–A bonds, and contF over far X–A bonds only (for the 'stayed far' variant), both aligned with
    the far subset of each snapshot."""
    keys = [s["keys"] for s in series]
    kf = [s["keys"][s["far"]] for s in series]
    c = continuation(keys)
    cf = continuation(kf)
    return [c[m][series[m]["far"]] for m in range(len(series))], cf


def survival_windows(series, tp, trk=None):
    """R1 primary units: per non-overlapping window start t, (n far X–A bonds at t, survivors continuously bonded at
    every coarse snapshot to t + s_span, survivors that also stayed far), plus counts by n_C class at t."""
    trk = trk or tracking(series)
    cfar, cff = trk
    times = np.array([s["t"] for s in series])
    span = int(round(tp.s_span / tp.coarse))
    rows = []
    for t in tp.window_starts():
        a = int(np.argmin(np.abs(times - t)))
        if abs(times[a] - t) > 1e-6 or a + span > len(series) - 1:
            raise ValueError(f"window start {t}: snapshot missing")
        s = series[a]
        nC = s["n"][s["far"]]
        surv = cfar[a] >= span
        rows.append({"t": float(t), "n": int(len(nC)), "s": int(surv.sum()), "s_far": int((cff[a] >= span).sum()),
                     "by_n": {str(k): [int(((nC == k) if k < 3 else (nC >= 3)).sum()),
                                       int((surv & ((nC == k) if k < 3 else (nC >= 3))).sum())] for k in range(4)}})
    return rows


def s_curve(series, deltas, dt, starts=None, trk=None):
    """S(Δ) over overlapping starts (or the given start times), continuity at every snapshot in between."""
    trk = trk or tracking(series)
    cfar, cff = trk
    times = np.array([s["t"] for s in series])
    M = len(series)
    out = []
    for D in deltas:
        k = int(round(D / dt))
        idx = range(M) if starts is None else [int(np.argmin(np.abs(times - t))) for t in starts]
        n = s = sf = 0
        for a in idx:
            if a + k > M - 1:
                continue
            n += len(cfar[a])
            s += int((cfar[a] >= k).sum())
            sf += int((cff[a] >= k).sum())
        out.append({"delta": float(D), "n": n, "S": s / n if n else None, "S_stayed_far": sf / n if n else None})
    return out


def kaplan_meier(t, ev):
    t = np.asarray(t, float)
    ev = np.asarray(ev, bool)
    times = np.unique(t[ev])
    S = 1.0
    st, risk, dead = [], [], []
    for u in times:
        r = int((t >= u).sum())
        d = int(((t == u) & ev).sum())
        S *= 1.0 - d / r
        st.append(S)
        risk.append(r)
        dead.append(d)
    return times, np.array(st), risk, dead


def km_eval(times, S, grid):
    out = []
    for g in grid:
        k = np.searchsorted(times, g, side="right")
        out.append(1.0 if k == 0 else float(S[k - 1]))
    return out


def km_births(fine, tp):
    """R4: far X–A bonds born in a fine snapshot m ≥ 1 (absent at m − 1, far at m); event time = first absent
    snapshot − birth (×fine_dt); censored at the last snapshot. Births at the last snapshot (censor time 0) drop."""
    keys = [s["keys"] for s in fine]
    cont = continuation(keys)
    M = len(fine)
    dur, ev = [], []
    for m in range(1, M):
        s = fine[m]
        new = ~np.isin(s["keys"], keys[m - 1]) & s["far"]
        c = cont[m][new]
        died = m + c < M - 1
        for ci, di in zip(c, died):
            if di:
                dur.append((ci + 1) * tp.fine_dt)
                ev.append(True)
            elif M - 1 - m > 0:
                dur.append((M - 1 - m) * tp.fine_dt)
                ev.append(False)
    return np.array(dur, float), np.array(ev, bool)


def km_summary(dur, ev, grid):
    if len(dur) == 0:
        return {"n_births": 0}
    times, S, risk, dead = kaplan_meier(dur, ev)
    vals = km_eval(times, S, grid)
    med = next((float(times[k]) for k in range(len(S)) if S[k] <= 0.5), None)
    return {"n_births": int(len(dur)), "n_events": int(ev.sum()), "n_censored": int((~ev).sum()),
            "grid": list(grid), "S": vals, "median": med}


def episodes(series, trk_all=None):
    """Lifetime against Λ (descriptive): every X–A episode first seen far in the coarse series; duration = number
    of consecutive snapshots present × coarse spacing; left-censored if present at the first snapshot, right-censored
    if present at the last; n_C and Λ at first sighting."""
    keys = [s["keys"] for s in series]
    cont = trk_all or continuation(keys)
    M = len(series)
    out = []
    for m in range(M):
        s = series[m]
        new = np.ones(len(s["keys"]), bool) if m == 0 else ~np.isin(s["keys"], keys[m - 1])
        sel = new & s["far"]
        for c, n, lam in zip(cont[m][sel], s["n"][sel], s["lam"][sel]):
            out.append((int(c) + 1, int(n), float(lam), m == 0, m + int(c) == M - 1))
    return out


def stock_blocks(series, tp):
    """Per block (snapshots with t in (late0 + block·i, late0 + block·(i+1)]): mean far X–A per far X atom, mean
    near-minus-far X–A per X (gradient check), mean bond counts by type pair (all)."""
    nb = tp.nblocks()
    st = [[] for _ in range(nb)]
    gr = [[] for _ in range(nb)]
    pa = [[] for _ in range(nb)]
    for s in series:
        b = int(math.ceil((s["t"] - tp.late[0]) / tp.block - 1e-9)) - 1
        if b < 0 or b >= nb:
            continue
        f = s["xa_far"] / s["nX_far"] if s["nX_far"] else 0.0
        nr = s["xa_near"] / s["nX_near"] if s["nX_near"] else 0.0
        st[b].append(f)
        gr[b].append(nr - f)
        pa[b].append(s["pairs_all"])
    if any(len(x) == 0 for x in st):
        raise ValueError("a stock block without snapshots")
    return {"stock": np.array([np.mean(x) for x in st]), "grad": np.array([np.mean(x) for x in gr]),
            "pairs": np.array([np.mean(x, 0) for x in pa])}


def one_sample(d):
    """mean, sd, t = mean/(sd/√n), df = n − 1, equivalent two-sided z with sign (exp012c.z_equiv)."""
    d = np.asarray(d, float)
    n = len(d)
    m = float(d.mean()) if n else float("nan")
    sd = float(d.std(ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 1 else 0.0
    t = m / se if se > 0 else (0.0 if m == 0 else math.copysign(math.inf, m))
    z = E.z_equiv(t, n - 1) if n > 1 else 0.0
    return {"mean": m, "sd": sd, "se": se, "t": float(t), "df": n - 1, "z": float(z), "n": n}


def excess_stat(D9, E9, D0, E0, sel=None):
    """Δ_k from per-seed block arrays (lists over seeds): d = (D9 − E9) − (D0 − E0) per (seed, block); the floors
    use mean stock(D, G1 = 0) over the same blocks (R3)."""
    sel = sel if sel is not None else slice(None)
    dd = np.concatenate([(a[sel] - b[sel]) - (c[sel] - e[sel]) for a, b, c, e in zip(D9, E9, D0, E0)])
    r = one_sample(dd)
    base = float(np.mean(np.concatenate([c[sel] for c in D0])))
    rel = REL_FLOOR * base
    floor = max(rel, ABS_FLOOR)
    r.update({"delta": r["mean"], "X9": float(np.mean(np.concatenate([a[sel] - b[sel] for a, b in zip(D9, E9)]))),
              "X0": float(np.mean(np.concatenate([c[sel] - e[sel] for c, e in zip(D0, E0)]))),
              "base_D_G1_0": base, "rel_floor": rel, "abs_floor": ABS_FLOOR, "floor": floor,
              "pass_floor": bool(r["mean"] >= floor), "pass_z": bool(r["z"] >= Z_MIN)})
    r["pass"] = bool(r["pass_floor"] and r["pass_z"])
    return r


def s_stat(rows, seed=BOOT_SEED, nboot=N_BOOT):
    """Pooled S = Σ s / Σ n over (seed, window) units; percentile block bootstrap of the units, PCG64(seed)."""
    n = np.array([r["n"] for r in rows], float)
    s = np.array([r["s"] for r in rows], float)
    sf = np.array([r["s_far"] for r in rows], float)
    if n.sum() == 0:
        return {"S": None, "ci95": [None, None], "n_bonds": 0, "n_units": len(rows), "pass": False,
                "why": "no far X–A bond at any window start"}
    W = Y.boot_weights(np.random.Generator(np.random.PCG64(seed)), len(rows), nboot)
    with np.errstate(invalid="ignore", divide="ignore"):
        Sb = (W @ s) / (W @ n)
    Sb = Sb[np.isfinite(Sb)]
    lo, hi = (float(v) for v in np.quantile(Sb, [0.025, 0.975]))
    S = float(s.sum() / n.sum())
    return {"S": S, "ci95": [lo, hi], "S_stayed_far": float(sf.sum() / n.sum()), "n_bonds": int(n.sum()),
            "n_survived": int(s.sum()), "n_units": len(rows), "n_boot_valid": int(len(Sb)),
            "pass": bool(S >= S_MIN and lo >= S_CI_LO_MIN)}


def stores(Sres, Dres):
    return bool(Sres.get("pass") and Dres.get("pass"))


def decide(check_ok, stores_A, stores_F):
    if not check_ok:
        return 1
    if stores_A and stores_F:
        return 2
    if stores_F:
        return 3
    if stores_A:
        return 4
    return 5


def r2b_flag(row, flux_A, flux_F):
    """R2b: a row 2/3 'stores' whose adopted arm's far coupled flux CI includes 0 is flagged."""
    arm = {2: "A", 3: "F", 4: "A"}.get(row)
    if arm is None:
        return None
    f = {"A": flux_A, "F": flux_F}[arm]
    if f is None or f.get("ci95") is None or f["ci95"][0] is None or f["ci95"][0] <= 0:
        return R2B_FLAG
    return None


def poisson_pmf(mu, kmax):
    return [math.exp(-mu) * mu ** k / math.factorial(k) for k in range(kmax + 1)]


def census(ns, mu):
    """R6: distribution of n (C atoms within r_cat) and Λ ≥ 2κ0 at far X–A bonds against Poisson(μ)."""
    ns = np.asarray(ns, np.int64)
    if len(ns) == 0:
        return {"n_instances": 0}
    kmax = int(max(ns.max(), 4))
    h = np.bincount(ns, minlength=kmax + 1)
    pm = poisson_pmf(mu, kmax)
    return {"n_instances": int(len(ns)), "hist": h.tolist(), "frac": (h / h.sum()).tolist(), "poisson_mu": mu,
            "poisson": pm, "mean_n": float(ns.mean()), "P_n_ge_2": float((ns >= 2).mean()),
            "P_n_ge_2_poisson": float(1 - pm[0] - pm[1]), "P_Lam_ge_2k0_target": P_LAM2K0_TARGET,
            "tail_ratio_P_n_ge_2_over_poisson": float((ns >= 2).mean() / (1 - pm[0] - pm[1]))}


def env_grid(L, vc, m=64):
    g = (np.arange(m) + 0.5) * L / m
    P = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    return P[is_far(vent_d(P, L, vc))]


def env_counts(ctx, steps, grid):
    """n_C at fixed far grid points (environment baseline for R6)."""
    out = []
    C = ctx.types == 2
    for st in steps:
        pos, _ = ctx.load(st)
        pc = pos[C]
        for s in range(0, len(grid), 512):
            g = grid[s:s + 512]
            dx = mi(pc[None, :, 0] - g[:, None, 0], ctx.L)
            dy = mi(pc[None, :, 1] - g[:, None, 1], ctx.L)
            out.append((dx * dx + dy * dy < R_CAT * R_CAT).sum(1))
    return np.concatenate(out) if out else np.zeros(0, np.int64)


# ============================================================================ histogram data (rxn_hist.jsonl)
class Hist:
    """Block increments: pair [b, 4 (Form, Break, Swap lost, Swap gained), K·K, bin]; xp [b, 2 (coupled Form,
    coupled Break), K·K, bin]; profile means At, deg, ebond, exc [b, K, bin]; tau, t0 [b] (absolute τ)."""

    def __init__(self, rdir):
        rdir = pathlib.Path(rdir)
        cfg = json.loads((rdir / "config.json").read_text())
        h = cfg["rxn_hist"]
        nv, nd, K = h["nvents"], h["nbins"], h["K"]
        lines = [json.loads(s) for s in (rdir / "rxn_hist.jsonl").read_text().splitlines()]
        nl = len(lines)
        step = np.array([x["step"] for x in lines])
        self.pair = np.diff(np.array([x["pair"] for x in lines], np.int64).reshape(nl, 4, K * K, nd), axis=0)
        self.xp = np.diff(np.array([x["xpair"] for x in lines], np.int64).reshape(nl, 2, K * K, nd), axis=0)
        prof = [x["profile"] for x in lines[1:]]
        ns = np.array([p["samples"] for p in prof], float)
        if np.any(ns == 0):
            raise ValueError(f"{rdir}: a histogram block without profile samples")
        f = lambda k: np.array([p[k] for p in prof], float).reshape(nl - 1, nv, K, nd).sum(1) / ns[:, None, None]
        self.At, self.deg, self.ebond, self.exc = f("atoms"), f("deg"), f("ebond"), f("exc")
        self.tau = np.diff(step) * float(cfg["dt"])
        self.t0 = step[:-1] * float(cfg["dt"])
        self.Bt = np.array(json.loads((rdir / "final_state" / "meta.json").read_text())["b"], float)
        self.K = K

    def sel(self, a, b):
        return np.where((self.t0 >= a - 1e-9) & (self.t0 + self.tau <= b + 1e-9))[0]

    def xa_X_ends(self):
        """X-side X–A bond ends per block and bin: X has valence 1 and every non-X–A X pair has B_other, so
        ebond_X − B_other·deg_X = (B_XA − B_other)·(X–A ends)."""
        bxa = self.Bt[0, 1]
        return (self.ebond[:, 0] - B_OTHER * self.deg[:, 0]) / (bxa - B_OTHER)


def zone_bins():
    return E.zone_bins(Y.geometry())


def r2b_units(hs, tp):
    """Per (seed, block) unit over far bins, late window: coupled X–A Forms, coupled X–A Breaks, plain X–A Forms,
    Swap-gained X–A, far X atom-time."""
    far = zone_bins()["far"]
    rows = []
    for h in hs:
        idx = h.sel(*tp.late)
        uid = np.floor((h.t0[idx] - tp.late[0]) / tp.block + 1e-9).astype(int)
        for u in range(tp.nblocks()):
            k = idx[uid == u]
            rows.append({"cf": float(h.xp[k, 0, PAIR_XA][:, far].sum()), "cb": float(h.xp[k, 1, PAIR_XA][:, far].sum()),
                         "pf": float(h.pair[k, 0, PAIR_XA][:, far].sum()),
                         "sg": float(h.pair[k, 3, PAIR_XA][:, far].sum()),
                         "xt": float((h.At[k, 0][:, far] * h.tau[k, None]).sum())})
    return rows


def r2b_stat(rows, seed=BOOT_SEED, nboot=N_BOOT):
    cf = np.array([r["cf"] for r in rows])
    cb = np.array([r["cb"] for r in rows])
    xt = np.array([r["xt"] for r in rows])
    births = cf + np.array([r["pf"] for r in rows]) + np.array([r["sg"] for r in rows])
    if xt.sum() <= 0:
        return {"flux": None, "ci95": None}
    W = Y.boot_weights(np.random.Generator(np.random.PCG64(seed)), len(rows), nboot)
    with np.errstate(invalid="ignore", divide="ignore"):
        fb = (W @ cf) / (W @ xt)
        nb_ = (W @ (cf - cb)) / (W @ xt)
    q = lambda b: [float(v) for v in np.quantile(b[np.isfinite(b)], [0.025, 0.975])]
    return {"flux": float(cf.sum() / xt.sum()), "ci95": q(fb), "net_flux": float((cf - cb).sum() / xt.sum()),
            "net_ci95": q(nb_), "coupled_forms": int(cf.sum()), "coupled_breaks": int(cb.sum()),
            "plain_forms": int(sum(r["pf"] for r in rows)), "swap_gained": int(sum(r["sg"] for r in rows)),
            "coupled_fraction_of_births": float(cf.sum() / births.sum()) if births.sum() else None,
            "far_X_atom_time": float(xt.sum()), "units": len(rows), "definition": "coupled X–A Forms in far bins per far X atom per τ (README R2b)"}


def formation_counts(h, tp):
    """Coupled vs ordinary X–A formation and loss counts per zone (late window)."""
    zb = zone_bins()
    k = h.sel(*tp.late)
    out = {}
    for z, b in zb.items():
        out[z] = {"coupled_form": int(h.xp[k, 0, PAIR_XA][:, b].sum()), "coupled_break": int(h.xp[k, 1, PAIR_XA][:, b].sum()),
                  "plain_form": int(h.pair[k, 0, PAIR_XA][:, b].sum()), "plain_break": int(h.pair[k, 1, PAIR_XA][:, b].sum()),
                  "swap_lost": int(h.pair[k, 2, PAIR_XA][:, b].sum()), "swap_gained": int(h.pair[k, 3, PAIR_XA][:, b].sum())}
    return out


def profiles(h, tp):
    """X–A per X atom (X side) and excited X fraction against d, time-weighted over the late window."""
    k = h.sel(*tp.late)
    w = h.tau[k, None]
    xt = (h.At[k, 0] * w).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        xa = (h.xa_X_ends()[k] * w).sum(0) / xt
        ex = (h.exc[k, 0] * w).sum(0) / xt
    geo = Y.geometry()
    bulk = geo["bulk"]
    return {"xa_per_X": np.where(xt > 0, xa, np.nan).tolist(), "exc_frac_X": np.where(xt > 0, ex, np.nan).tolist(),
            "exc_frac_X_bulk": float((h.exc[k, 0][:, bulk] * w).sum() / (h.At[k, 0][:, bulk] * w).sum())}


# ============================================================================ run checks (row 1)
def ledger_check(rdir, state_dir):
    rdir = pathlib.Path(rdir)
    out = {}
    pr = json.loads((rdir / "progress.json").read_text())
    out["progress_ledger_error_0"] = pr.get("status") == "done" and (pr.get("latest") or {}).get("ledger_error") == 0.0
    rows = list(csv.DictReader(open(rdir / "ledger.csv")))
    out["ledger_csv_rows"] = len(rows)
    out["ledger_csv_all_ok"] = bool(rows) and all(r["ledger_ok"] == "1" and r["atoms_ok"] == "1" and r["bonds_ok"] == "1"
                                                  and float(r["ledger_error"]) == 0.0 for r in rows)
    try:
        run = Y.load_run12(rdir)
        cl = Y.closure(rdir, run, state_dir)
        out["nominal_closure"] = cl
        out["nominal_closure_ok"] = bool(cl and cl["ok"])
    except Exception as e:  # a closure that cannot be computed is a failed check
        out["nominal_closure"] = f"error: {e}"
        out["nominal_closure_ok"] = False
    out["ok"] = bool(out["progress_ledger_error_0"] and out["ledger_csv_all_ok"] and out["nominal_closure_ok"])
    return out


def smoke_nesting_flag(root=None):
    p = (root or SMOKE_DIR) / "smoke.json"
    if not p.exists():
        return None
    try:
        return bool(json.loads(p.read_text())["nesting"]["identical"])
    except Exception:
        return None


# ============================================================================ analysis
class MissingRun(Exception):
    pass


def run_dirs(c, root=None, require=True):
    """The run directories of a configuration in time order (pilot segment first for the pilot configurations)."""
    root = root or RUNS
    r = next((x for which in ("main", "crowd", "control") for x in plan(which) if x["cfg"] == c), None)
    if r is None:
        raise MissingRun(cfg_name(c))
    dirs = []
    if r["parent"]:
        p = {**r, "id": r["parent"], "kind": "pilot", "start_step": 0, "steps": tstep(PILOT_TAU),
             "state": str(export_dir(c))}
        if not is_done(p, root):
            if require:
                raise MissingRun(str(root / p["id"]))
        dirs.append((root / p["id"], p))
    if not is_done(r, root):
        if require:
            raise MissingRun(str(root / r["id"]))
    dirs.append((root / r["id"], r))
    return dirs


def load_cfg_data(rdir, tp, env=False):
    ctx = RunCtx(rdir)
    coarse = ctx.series(tp.coarse_times())
    fine = ctx.series(tp.fine_times())
    h = Hist(rdir)
    out = {"ctx": ctx, "coarse": coarse, "fine": fine, "hist": h, "trk": tracking(coarse)}
    if env:
        grid = env_grid(ctx.L, ctx.vc)
        st = [tstep(t) for t in tp.coarse_times()][::max(1, int(round(tp.block / tp.coarse)))]
        out["env_n"] = env_counts(ctx, st, grid)
    return out


def analyse_set(data, set_, tp, seeds):
    """Everything per arm for one set: data[(arm, g1, drive, seed)] = load_cfg_data(...)."""
    res = {}
    for arm in ARMS:
        have = lambda g, d: all((arm, g, d, s) in data for s in seeds)
        a = {}
        if have(9, "D"):
            rows = sum((survival_windows(data[(arm, 9, "D", s)]["coarse"], tp, data[(arm, 9, "D", s)]["trk"])
                        for s in seeds), [])
            a["S100"] = s_stat(rows)
            a["S100_units"] = rows
            byn = {}
            for k in range(4):
                nn = sum(r["by_n"][str(k)][0] for r in rows)
                ss = sum(r["by_n"][str(k)][1] for r in rows)
                byn["n>=3" if k == 3 else f"n={k}"] = {"bonds": nn, "S100": ss / nn if nn else None}
            a["S100_by_n_at_t"] = byn
        if all(have(g, d) for g in G1S for d in DRIVES):
            sb = {(g, d): [stock_blocks(data[(arm, g, d, s)]["coarse"], tp) for s in seeds] for g in G1S for d in DRIVES}
            St = {k: [b["stock"] for b in v] for k, v in sb.items()}
            a["excess"] = excess_stat(St[(9, "D")], St[(9, "E")], St[(0, "D")], St[(0, "E")])
            nlast = int(round(tp.last_part / tp.block))
            a["excess_last_500"] = excess_stat(St[(9, "D")], St[(9, "E")], St[(0, "D")], St[(0, "E")],
                                               sel=slice(tp.nblocks() - nlast, None))
            e9 = np.mean(St[(9, "E")], 0)
            m = float(e9.mean())
            early, late = float(e9[:nlast].mean()), float(e9[-nlast:].mean())
            a["R2a_E9_drift"] = {"time_course": e9.tolist(), "block_starts": [tp.late[0] + tp.block * i
                                                                               for i in range(tp.nblocks())],
                                 "first_500": early, "last_500": late, "mean": m,
                                 "drift_rel": (late - early) / abs(m) if m else None,
                                 "drift_over_10pct": bool(m and abs((late - early) / m) > DRIFT_MAX)}
            a["stock_means"] = {f"{d}{g}": float(np.mean(St[(g, d)])) for g in G1S for d in DRIVES}
            a["gradient_E"] = {}
            for g in G1S:
                r = one_sample(np.concatenate([b["grad"] for b in sb[(g, "E")]]))
                r["fail"] = bool(abs(r["z"]) > CHECK_Z)
                a["gradient_E"][f"G1={g}"] = r
            fdiag = {}
            for d in DRIVES:
                fdiag[d] = np.concatenate([b["pairs"] for b in sb[(0, d)]])
            a["_pairs_G1_0"] = fdiag
        if have(9, "D") and have(9, "E"):
            sb9 = {d: [stock_blocks(data[(arm, 9, d, s)]["coarse"], tp)["stock"] for s in seeds] for d in DRIVES}
            a["X9_D_minus_E"] = {**one_sample(np.concatenate([x - y for x, y in zip(sb9["D"], sb9["E"])])),
                                 "stock_D": float(np.mean(sb9["D"])), "stock_E": float(np.mean(sb9["E"])),
                                 "note": "X_k(9) = stock(D) − stock(E), paired (seed, block); no G1 = 0 twin"}
        if have(9, "D"):
            a["R2b_D9"] = r2b_stat(sum((r2b_units([data[(arm, 9, "D", s)]["hist"]], tp) for s in seeds), []))
        if have(9, "E"):
            a["R2b_E9"] = r2b_stat(sum((r2b_units([data[(arm, 9, "E", s)]["hist"]], tp) for s in seeds), []))
        if have(0, "D"):
            a["R2b_D0"] = r2b_stat(sum((r2b_units([data[(arm, 0, "D", s)]["hist"]], tp) for s in seeds), []))
        a["descriptive"] = {}
        for g in G1S:
            for d in DRIVES:
                if not have(g, d):
                    continue
                key = f"{d}{g}"
                runs = [data[(arm, g, d, s)] for s in seeds]
                sc = s_curve_pool([r["coarse"] for r in runs], tp.s_curve, tp.coarse, trks=[r["trk"] for r in runs])
                fstarts = [t for t in tp.fine_times() if t <= tp.fine[1] - max(tp.fine_curve) + 1e-9]
                fc = s_curve_pool([r["fine"] for r in runs], tp.fine_curve, tp.fine_dt, starts=fstarts)
                dur, ev = zip(*[km_births(r["fine"], tp) for r in runs])
                km = km_summary(np.concatenate(dur), np.concatenate(ev), tp.km_grid)
                ns = np.concatenate([np.concatenate([s["n"][s["far"]] for s in r["coarse"]]) for r in runs])
                lams = np.concatenate([np.concatenate([s["lam"][s["far"]] for s in r["coarse"]]) for r in runs])
                mu = MU_PRED.get(set_, MU_PRED["dec"])
                cen = census(ns, mu)
                cen["Lam_ge_2k0_frac"] = float((lams >= 2 * KAPPA0 - 1e-12).mean()) if len(lams) else None
                cen["Lam_eq_3n"] = bool(np.allclose(lams, LAM_C_XA * ns)) if len(lams) else None
                envn = [r["env_n"] for r in runs if "env_n" in r]
                ep = sum((episodes(r["coarse"]) for r in runs), [])
                a["descriptive"][key] = {
                    "S_curve": sc, "S_fine": fc, "KM_births": km, "census": cen,
                    "census_env": census(np.concatenate(envn), mu) if envn else None,
                    "episodes_n": len(ep), "_episodes": ep,
                    "formation_counts": [formation_counts(r["hist"], tp) for r in runs],
                    "profiles": [profiles(r["hist"], tp) for r in runs],
                    "far_XA_per_snapshot_mean": float(np.mean([s["xa_far"] for r in runs for s in r["coarse"]]))}
        res[arm] = a
    return res


def s_curve_pool(series_list, deltas, dt, starts=None, trks=None):
    cs = [s_curve(s, deltas, dt, starts, trk=(trks[i] if trks else None)) for i, s in enumerate(series_list)]
    out = []
    for k, D in enumerate(deltas):
        n = sum(c[k]["n"] for c in cs)
        s = sum((c[k]["S"] or 0) * c[k]["n"] for c in cs)
        sf = sum((c[k]["S_stayed_far"] or 0) * c[k]["n"] for c in cs)
        out.append({"delta": D, "n": n, "S": s / n if n else None, "S_stayed_far": sf / n if n else None})
    return out


def armF_effect(res, seeds_n):
    """Oracle note 1 (descriptive): bond counts by type pair, F(0) − A(0), paired (seed, block), D and E."""
    names = {0: "X-X", 1: "X-A", 2: "X-C", 4: "A-A", 5: "A-C", 8: "C-C"}
    out = {}
    if "_pairs_G1_0" not in res.get("A", {}) or "_pairs_G1_0" not in res.get("F", {}):
        return None
    for d in DRIVES:
        pa, pf = res["A"]["_pairs_G1_0"][d], res["F"]["_pairs_G1_0"][d]
        out[d] = {nm: {**one_sample(pf[:, i] - pa[:, i]), "A0_mean": float(pa[:, i].mean()),
                       "F0_mean": float(pf[:, i].mean())} for i, nm in names.items()}
    return out


def strip_private(x):
    if isinstance(x, dict):
        return {k: strip_private(v) for k, v in x.items() if not str(k).startswith("_")}
    if isinstance(x, list):
        return [strip_private(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def load_set(set_, tp, root=None, require=True, env_sets=("dec",)):
    data, missing, checks = {}, [], {}
    for c in configs(set_):
        try:
            dirs = run_dirs(c, root, require=True)
        except MissingRun as e:
            missing.append(str(e))
            continue
        rdir = dirs[-1][0]
        for d, r in dirs:
            checks[r["id"]] = ledger_check(d, r["state"])
        data[(c["arm"], c["g1"], c["drive"], c["seed"])] = load_cfg_data(rdir, tp, env=(set_ in env_sets
                                                                                       and c["drive"] == "D"))
    if missing and require:
        raise MissingRun(f"{set_}: missing {missing}")
    return data, missing, checks


def cmd_analyze(out_dir=None, root=None, tp=TP_MAIN):
    t_start = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = root or RUNS
    doc = {"id": "exp-012e", "analysis_git_commit": X.git_commit(), "created": X.now_iso(),
           "constants": {"S_MIN": S_MIN, "S_CI_LO_MIN": S_CI_LO_MIN, "REL_FLOOR": REL_FLOOR, "ABS_FLOOR": ABS_FLOOR,
                         "Z_MIN": Z_MIN, "CHECK_Z": CHECK_Z, "DRIFT_MAX": DRIFT_MAX, "N_BOOT": N_BOOT,
                         "BOOT_SEED": BOOT_SEED, "ELL_S": ELL_S, "R_E": R_E, "time_plan": dataclasses.asdict(tp)}}
    dec, _, chk = load_set("dec", tp, root, require=True)
    sets = {"dec": analyse_set(dec, "dec", tp, SEEDS["dec"])}
    all_checks = dict(chk)
    for s in ("crowd", "ctl"):
        d, miss, ck = load_set(s, tp, root, require=False)
        all_checks.update(ck)
        if miss:
            doc[f"{s}_missing"] = miss
        if d:
            sets[s] = analyse_set(d, s, tp, SEEDS[s])
    # row 1
    ledger_ok = all(v["ok"] for v in all_checks.values())
    grad = {f"{arm}/{g}": sets["dec"][arm]["gradient_E"][g] for arm in ARMS for g in sets["dec"][arm]["gradient_E"]}
    grad_ok = not any(v["fail"] for v in grad.values())
    nest = smoke_nesting_flag()
    check_ok = bool(ledger_ok and grad_ok and nest is True)
    doc["row1_checks"] = {"ledger_all_runs_ok": ledger_ok, "ledger": all_checks, "E_gradient_ok": grad_ok,
                          "E_gradient": grad, "nesting_smoke_identical": nest,
                          "nesting_smoke_file": str(SMOKE_DIR / "smoke.json"), "pass": check_ok}
    st = {arm: stores(sets["dec"][arm]["S100"], sets["dec"][arm]["excess"]) for arm in ARMS}
    row = decide(check_ok, st["A"], st["F"])
    flag = r2b_flag(row, sets["dec"]["A"].get("R2b_D9"), sets["dec"]["F"].get("R2b_D9"))
    doc["decision"] = {"row": row, "action": ACTIONS[row], "stores": st, "R2b_flag": flag,
                       "persistence": {a: sets["dec"][a]["S100"] for a in ARMS},
                       "excess": {a: sets["dec"][a]["excess"] for a in ARMS}}
    doc["R2a"] = {a: {"E9_drift": sets["dec"][a]["R2a_E9_drift"], "excess_last_500": sets["dec"][a]["excess_last_500"]}
                  for a in ARMS}
    doc["R2b"] = {a: {k: sets["dec"][a].get(k) for k in ("R2b_D9", "R2b_E9", "R2b_D0")} for a in ARMS}
    doc["armF_effect_G1_0"] = armF_effect(sets["dec"], len(SEEDS["dec"]))
    doc["sets"] = strip_private(sets)
    if "ctl" in sets:
        c = sets["ctl"]["F"]
        doc["control_EstarLtB"] = {"S100": c.get("S100"), "expected": "ADR-0023 R2 lifetime e^(G_x − Λ̂)/(10–25 per τ) = 44–2200 τ, so "
                                   "S(100) ∈ [0.10, 0.96]; annealed over the far catalyst census ≈ 0.7. "
                                   "(Pre-run label said ≈ 0.01, from oracle M9 at Λ̂ = κ₀ only; corrected "
                                   "post-run, deviation D2, review R1.)",
                                   "X_D_minus_E": c.get("X9_D_minus_E")}
    if "crowd" in sets:
        doc["crowd"] = {a: {"S100": sets["crowd"][a].get("S100"), "excess": sets["crowd"][a].get("excess")}
                        for a in ARMS}
    doc["seconds"] = round(time.time() - t_start, 1)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(strip_private(doc), indent=1, default=float))
    try:
        plots(sets, out_dir / "media", tp)
    except Exception as e:  # not a decision input
        print(f"plots failed: {e}")
    print(json.dumps(strip_private({k: doc[k] for k in ("decision", "row1_checks")}), indent=1, default=float)[:6000])
    return doc


def cmd_analyze_pilot(out_dir=None, root=None):
    """README "Pilot": far coupled X–A Forms, X–A stock against d, excited X fraction in the bulk, snapshot tracking
    works. Stop iff zero far coupled X–A Forms in either pilot run. Nothing about storage is reported."""
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = root or RUNS
    far = zone_bins()["far"]
    geo = Y.geometry()
    doc = {"id": "exp-012e", "analysis": "pilot (README 'Pilot and stopping rule')", "created": X.now_iso(),
           "analysis_git_commit": X.git_commit(), "runs": {}}
    stop = False
    for c in PILOT_CFGS:
        r = plan("pilot")[PILOT_CFGS.index(c)]
        rdir = root / r["id"]
        if not is_done(r, root):
            raise MissingRun(str(rdir))
        h = Hist(rdir)
        ctx = RunCtx(rdir)
        k_all = np.arange(len(h.tau))
        k_last = h.sel(PILOT_TAU - 100, PILOT_TAU)
        cf = int(h.xp[:, 0, PAIR_XA][:, far].sum())
        w = h.tau[k_last, None]
        xt = (h.At[k_last, 0] * w).sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            xa = (h.xa_X_ends()[k_last] * w).sum(0) / xt
        bulk = geo["bulk"]
        exb = lambda k: float((h.exc[k, 0][:, bulk] * h.tau[k, None]).sum() / (h.At[k, 0][:, bulk] * h.tau[k, None]).sum())
        times = [float(t) for t in range(0, PILOT_TAU + 1, 10)]
        ser = ctx.series(times)
        errs = []
        for t in (0.0, float(PILOT_TAU)):
            pos, bonds = ctx.load(tstep(t))
            errs += snapshot_errors(pos, bonds, ctx.types, np.array(VALENCE), ctx.L)
        fb = np.fromfile(rdir / "final_state" / "bonds.i32", "<i4").reshape(-1, 4)
        _, sb = ctx.load(tstep(PILOT_TAU))
        cont = continuation([s["keys"] for s in ser])
        self_cont = continuation([ser[-1]["keys"]] * 3)[0]
        tr = {"snapshots": len(ser), "snapshot_errors": errs,
              "final_snapshot_equals_final_state_bonds": bool(np.array_equal(np.sort(fb, 1), np.sort(sb, 1))),
              "far_XA_per_snapshot": [s["xa_far"] for s in ser],
              "all_XA_per_snapshot": [len(s["keys"]) for s in ser],
              "self_tracking_identity": bool(np.all(self_cont == 2)),
              "tracked_far_XA_instances": int(sum(int(s["far"].sum()) for s in ser)),
              "continuation_computed": len(cont) == len(ser)}
        tr["works"] = bool(not errs and tr["final_snapshot_equals_final_state_bonds"] and tr["self_tracking_identity"])
        doc["runs"][r["id"]] = {
            "far_coupled_XA_forms": cf, "far_coupled_XA_forms_by_100tau": [
                int(h.xp[h.sel(a, a + 100), 0, PAIR_XA][:, far].sum()) for a in range(0, PILOT_TAU, 100)],
            "far_plain_XA_forms": int(h.pair[:, 0, PAIR_XA][:, far].sum()),
            "XA_per_X_vs_d_last_100tau": {"d": geo["d"].tolist(), "xa_per_X": np.where(xt > 0, xa, np.nan).tolist()},
            "excited_fraction_X_bulk": {"all_500tau": exb(k_all), "last_100tau": exb(k_last), "bulk": "d > 15 σ"},
            "tracking": tr, "ledger": ledger_check(rdir, r["state"])}
        stop |= cf == 0
    doc["stop"] = bool(stop)
    doc["stop_rule"] = "zero far-zone coupled X–A Forms in either pilot run → stop and redesign (Ember review)"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(doc, indent=1, default=float))
    print(json.dumps({k: (v if k != "runs" else {i: {kk: vv for kk, vv in x.items() if kk in (
        "far_coupled_XA_forms", "far_coupled_XA_forms_by_100tau", "excited_fraction_X_bulk")} | {
        "tracking_works": x["tracking"]["works"], "ledger_ok": x["ledger"]["ok"]} for i, x in v.items()})
        for k, v in doc.items()}, indent=1, default=float))
    return doc


# ============================================================================ plots
def plots(sets, media, tp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    col = {"A": "tab:blue", "F": "tab:red"}
    # survival
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for set_, ls in (("dec", "-"), ("crowd", "--"), ("ctl", ":")):
        for arm in ARMS:
            for g in G1S:
                dsc = sets.get(set_, {}).get(arm, {}).get("descriptive", {}).get(f"D{g}")
                if not dsc:
                    continue
                lab = f"{set_} {arm}{g} D"
                c = col[arm] if g == 9 else "0.6"
                sc = [x for x in dsc["S_curve"] if x["S"] is not None]
                axs[0].plot([x["delta"] for x in sc], [x["S"] for x in sc], ls, color=c, lw=1, label=lab)
                fc = [x for x in dsc["S_fine"] if x["S"] is not None]
                axs[1].plot([x["delta"] for x in fc], [x["S"] for x in fc], ls, color=c, lw=1, label=lab + " (stock)")
                km = dsc["KM_births"]
                if km.get("n_births"):
                    axs[1].step(km["grid"], km["S"], ls, where="post", color=c, lw=0.6, alpha=0.6,
                                label=lab + f" KM births (n={km['n_births']})")
    axs[0].axhline(S_MIN, color="0.5", lw=0.5)
    axs[0].axvline(tp.s_span, color="0.5", lw=0.5, ls="--")
    axs[0].set_xlabel("Δ (τ)")
    axs[0].set_ylabel("S(Δ): far X–A bonds continuously bonded")
    axs[0].set_title("10 τ snapshots, late window (overlapping starts)", fontsize=9)
    axs[1].set_xlabel("Δ (τ)")
    axs[1].set_title("1 τ snapshots [2900, 3000] τ; KM of births (R4)", fontsize=9)
    for a in axs:
        a.set_ylim(-0.02, 1.02)
        a.legend(fontsize=5)
    fig.tight_layout()
    fig.savefig(media / "survival.png", dpi=120)
    plt.close(fig)
    # stock profile
    geo = Y.geometry()
    d = geo["d"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, arm in zip(axs, ARMS):
        for g in G1S:
            for dr, ls in (("D", "-"), ("E", "--")):
                dsc = sets["dec"].get(arm, {}).get("descriptive", {}).get(f"{dr}{g}")
                if not dsc:
                    continue
                y = np.nanmean([p["xa_per_X"] for p in dsc["profiles"]], 0)
                ax.plot(d, y, ls, color=col[arm] if g == 9 else "0.5", lw=1, label=f"{dr}, G1 = {g}")
        ax.axvline(ELL_S, color="0.5", lw=0.5, ls=":")
        ax.set_xlabel("d = r − r_e (σ)")
        ax.set_title(f"decisive set, arm {arm}: X–A per X atom (profile, late window)", fontsize=9)
        ax.legend(fontsize=7)
    axs[0].set_ylabel("X–A bonds per X atom")
    fig.tight_layout()
    fig.savefig(media / "stock_profile.png", dpi=120)
    plt.close(fig)
    # lifetime against Λ
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    rng = np.random.Generator(np.random.PCG64(1))
    for k, arm in enumerate(ARMS):
        a = sets["dec"].get(arm, {})
        byn = a.get("S100_by_n_at_t", {})
        xs = np.arange(4) + (k - 0.5) * 0.35
        axs[0].bar(xs, [byn.get(n, {}).get("S100") or 0 for n in ("n=0", "n=1", "n=2", "n>=3")], 0.35,
                   color=col[arm], label=f"arm {arm} (D, G1 = 9)")
        ep = a.get("descriptive", {}).get("D9", {}).get("_episodes", [])
        if ep:
            e = np.array([(x[0] * tp.coarse, x[2], x[4]) for x in ep], float)
            jit = rng.uniform(-0.4, 0.4, len(e))
            axs[1].scatter(e[:, 1] + jit + (k - 0.5) * 0.2, e[:, 0], s=3, color=col[arm], alpha=0.4,
                           label=f"arm {arm}")
    axs[0].set_xticks(range(4), ["n=0", "n=1", "n=2", "n≥3"])
    axs[0].set_ylabel("S(100) by n_C at t (Λ = 3n)")
    axs[0].axhline(S_MIN, color="0.5", lw=0.5)
    axs[0].legend(fontsize=7)
    axs[1].set_xlabel("Λ at first sighting (jittered)")
    axs[1].set_ylabel("observed episode length (τ, censored at the window ends)")
    axs[1].set_yscale("log")
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "lifetime_vs_lambda.png", dpi=120)
    plt.close(fig)


# ============================================================================ smoke (GPU)
def engine_sps(rdir):
    v = [float(r["steps_per_sec"]) for r in csv.DictReader(open(pathlib.Path(rdir) / "metrics.csv"))][1:]
    return round(float(np.median(v)), 1) if v else None


def final_hashes(rdir):
    fs = pathlib.Path(rdir) / "final_state"
    ev = json.loads((fs / "events.json").read_text())
    snaps = sorted((pathlib.Path(rdir) / "snapshots").glob("*"))
    hsn = hashlib.sha256()
    for f in snaps:
        hsn.update(f.name.encode())
        hsn.update(f.read_bytes())
    return {"pos": sha(fs / "pos.f64"), "bonds": sha(fs / "bonds.i32"), "e": sha(fs / "e.i8"),
            "snapshots": hsn.hexdigest(), "n_snapshots": len(snaps),
            "totals": {k: ev["totals"][k] for k in ("form", "break", "swap")},
            "x_totals": (ev.get("excitation") or {}).get("totals")}


def run_engine(r, out, rid, steps, hist_every=SMOKE_HIST_EVERY, extra=()):
    shutil.rmtree(out / rid, ignore_errors=True)
    cmd = engine_cmd(r, out=out, run_id_=rid, steps=steps, hist_every=hist_every) + list(extra)
    t0 = time.time()
    with open(out / f"{rid}.log", "w") as lf:
        rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
    if rc:
        raise SystemExit(f"engine failed ({rid}), see {out / (rid + '.log')}")
    return time.time() - t0


def cmd_smoke():
    """(a) nesting: lock law on, G1 = 0, arm A (the dec-A0-D-s1 export) ≡ lock law off (v0.3 twin), 20 τ, bit for bit;
    (b) a 20 τ locked run (dec-A9-D-s1): ledger closes, config ΔG / arm as designed, X–A Forms suppressed;
    (c) throughput: 4 concurrent 20 τ jobs with the experiment's flags (excitation and lock on, snapshots every τ);
    (d) continuation check: 10 + 10 τ from the final state vs the 20 τ run (bit-identity, informational);
    (e) the analysis pipeline on the smoke runs with a scaled time plan (format check only)."""
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    out = SMOKE_DIR
    steps = tstep(SMOKE_TAU)
    need = [{"set": "dec", "arm": a, "g1": g, "drive": d, "seed": 1} for a, g, d in
            (("A", 0, "D"), ("A", 9, "D"), ("A", 9, "E"), ("A", 0, "E"), ("F", 9, "D"))]
    for c in need:
        if not (export_dir(c) / "meta.json").exists():
            raise SystemExit("exports missing: run `build` first")
    c_off = {"set": "dec", "arm": "A", "g1": 0, "drive": "D", "seed": 1}
    off_dir = out / "exports" / "v03-D-s1"
    if not (off_dir / "meta.json").exists():
        build_export(c_off, off_dir, lock=False)
    rep = {"steps": steps, "tau": SMOKE_TAU, "checks": {}, "git_commit": X.git_commit()}
    rep["checks"]["v0.3 twin export = dec-A0-D-s1 start state"] = start_hashes(off_dir) == start_hashes(export_dir(c_off))
    mk = lambda c, state=None: {"state": str(state or export_dir(c))}
    # (a) nesting
    w_off = run_engine({"state": str(off_dir)}, out, "nest-lock-off", steps)
    w_on = run_engine(mk(c_off), out, "nest-lock-on-G1-0-A", steps)
    h_off, h_on = final_hashes(out / "nest-lock-off"), final_hashes(out / "nest-lock-on-G1-0-A")
    cfg_off = json.loads((out / "nest-lock-off" / "config.json").read_text())
    cfg_on = json.loads((out / "nest-lock-on-G1-0-A" / "config.json").read_text())
    hist_same = (out / "nest-lock-off" / "rxn_hist.jsonl").read_bytes() == \
        (out / "nest-lock-on-G1-0-A" / "rxn_hist.jsonl").read_bytes()
    rep["nesting"] = {"lock_off": h_off, "lock_on_G1_0_A": h_on,
                      "law_flags": [cfg_off.get("law_kinetic_lock"), cfg_on.get("law_kinetic_lock")],
                      "spec": [cfg_off.get("spec_version"), cfg_on.get("spec_version")],
                      "rxn_hist_identical": hist_same,
                      "identical": bool(h_off == h_on and hist_same and cfg_off.get("law_kinetic_lock") is False
                                        and cfg_on.get("law_kinetic_lock") is True),
                      "wall_s": [round(w_off, 1), round(w_on, 1)]}
    rep["checks"]["(a) lock on, G1 = 0, arm A ≡ lock off, 20 τ (pos, bonds, e, every snapshot, events, rxn_hist)"] = \
        rep["nesting"]["identical"]
    # (c) throughput, with (b)'s locked run inside
    batch = [c for c in need if not (c["arm"] == "A" and c["g1"] == 0 and c["drive"] == "D")]
    t0 = time.time()
    procs = []
    for c in batch:
        rid = f"tp4-{cfg_name(c)}"
        shutil.rmtree(out / rid, ignore_errors=True)
        lf = open(out / f"{rid}.log", "w")
        procs.append((c, rid, subprocess.Popen(engine_cmd(mk(c), out=out, run_id_=rid, steps=steps,
                                                          hist_every=SMOKE_HIST_EVERY),
                                               stdout=lf, stderr=subprocess.STDOUT), lf))
    for c, rid, p, lf in procs:
        p.wait()
        lf.close()
        if p.returncode:
            raise SystemExit(f"engine failed ({rid})")
    wall4 = time.time() - t0
    per = {rid: {"engine_median_steps_per_s": engine_sps(out / rid),
                 "progress_steps_per_s": json.loads((out / rid / "progress.json").read_text()).get("steps_per_sec")}
           for _, rid, _, _ in procs}
    agg_eng = sum(v["engine_median_steps_per_s"] for v in per.values())
    agg_wall = len(procs) * steps / wall4
    total = len(ALL_CFGS) * tstep(TOTAL_TAU)
    reduced = (len(ALL_CFGS) - 4) * tstep(TOTAL_TAU)
    per_job = agg_eng / len(procs)
    rep["throughput"] = {"jobs": len(procs), "per_job": per, "aggregate_engine_steps_per_s": round(agg_eng, 1),
                         "aggregate_wall_steps_per_s": round(agg_wall, 1), "wall_s": round(wall4, 1),
                         "single_job_steps_per_s_nesting_run": engine_sps(out / "nest-lock-on-G1-0-A"),
                         "total_steps_26_runs": total,
                         "projected_hours_26_runs_at_aggregate": round(total / agg_eng / 3600, 2),
                         "projected_hours_26_runs_rounds": round(math.ceil(len(ALL_CFGS) / 4) * tstep(TOTAL_TAU)
                                                                 / per_job / 3600, 2),
                         "projected_hours_22_runs_crowd_reduced": round(reduced / agg_eng / 3600, 2),
                         "over_4h": bool(total / agg_eng / 3600 > 4.0),
                         "note": "aggregate = sum of the engines' own median row rates (startup excluded); "
                                 "rounds = ceil(26/4) rounds of 3 M steps at the per-job rate (tail not credited)"}
    # (b) locked run checks
    c9 = {"set": "dec", "arm": "A", "g1": 9, "drive": "D", "seed": 1}
    d9 = out / f"tp4-{cfg_name(c9)}"
    lc = ledger_check(d9, str(export_dir(c9)))
    rep["locked_run"] = {"ledger": lc, "config_errors": check_config(c9, d9)}
    cfg9 = json.loads((d9 / "config.json").read_text())
    rep["locked_run"]["kinetic_lock_block"] = {k: cfg9["kinetic_lock"].get(k) for k in
                                               ("G1", "arm", "dG", "dG_source", "kappa0_cap")}
    far = zone_bins()["far"]
    h0, h9 = Hist(out / "nest-lock-on-G1-0-A"), Hist(d9)
    cnt = lambda h, a, p: int(h.pair[:, a, p][:, far].sum())
    xx = lambda h: int(h.pair[:, 0, 0][:, far].sum())
    f0, f9 = cnt(h0, 0, PAIR_XA), cnt(h9, 0, PAIR_XA)
    rep["locked_run"]["far_plain_XA_forms"] = {"G1_0": f0, "G1_9": f9, "ratio": f9 / f0 if f0 else None,
                                               "expected_order": "e^-9 ≈ 1.2e-4 (n ≤ 1) to e^-4 (n ≥ 3 crowds)"}
    rep["locked_run"]["far_plain_XX_forms"] = {"G1_0": xx(h0), "G1_9": xx(h9)}
    rep["locked_run"]["far_coupled_XA_forms"] = {"G1_0": int(h0.xp[:, 0, PAIR_XA][:, far].sum()),
                                                 "G1_9": int(h9.xp[:, 0, PAIR_XA][:, far].sum())}
    rep["checks"]["(b) locked run: ledger closes (ledger_error 0, ledger.csv ok, nominal Σ H closure exact)"] = lc["ok"]
    rep["checks"]["(b) locked run: config ΔG_XA = 9, others 0, arm A, v0.4-draft, laws on"] = \
        not rep["locked_run"]["config_errors"]
    rep["checks"]["(b) far plain X–A Forms suppressed ≥ 100× by the lock"] = bool(f0 > 0 and f9 / f0 < 0.01)
    rep["checks"]["(b) far plain X–X Forms not suppressed (ratio > 0.5)"] = bool(xx(h0) > 0 and xx(h9) / xx(h0) > 0.5)
    dF = out / f"tp4-dec-F9-D-s1"
    rep["checks"]["(b) arm F run: config arm F, κ0 cap 3"] = not check_config(
        {"set": "dec", "arm": "F", "g1": 9, "drive": "D", "seed": 1}, dF)
    rep["checks"]["(b) arm F run: ledger closes"] = ledger_check(dF, str(export_dir(PILOT_CFGS[1])))["ok"]
    # (d) continuation
    half = steps // 2
    run_engine(mk(c9), out, "cont-a", half)
    run_engine({"state": str(out / "cont-a" / "final_state")}, out, "cont-b", steps - half)
    ha, hb = final_hashes(d9), final_hashes(out / "cont-b")
    same = all(ha[k] == hb[k] for k in ("pos", "bonds", "e"))
    rep["continuation"] = {"bit_identical_final_state": same,
                           "note": "informational: decides whether the pilot continuation equals an unbroken run"}
    # (e) pipeline on the smoke runs (scaled plan; format check only, no statistic is meaningful at 20 τ)
    try:
        dd = {("A", 0, "D", 1): load_cfg_data(out / "nest-lock-on-G1-0-A", TP_SMOKE, env=True),
              ("A", 0, "E", 1): load_cfg_data(out / "tp4-dec-A0-E-s1", TP_SMOKE),
              ("A", 9, "D", 1): load_cfg_data(d9, TP_SMOKE, env=True),
              ("A", 9, "E", 1): load_cfg_data(out / "tp4-dec-A9-E-s1", TP_SMOKE)}
        res = analyse_set(dd, "dec", TP_SMOKE, (1,))["A"]
        pipe = strip_private({"S100_units": len(res["S100_units"]), "S": res["S100"]["S"],
                              "excess_n_blocks": res["excess"]["n"], "R2b_D9_units": res["R2b_D9"]["units"],
                              "census_D9": res["descriptive"]["D9"]["census"],
                              "census_env_D9_mean": (res["descriptive"]["D9"]["census_env"] or {}).get("mean_n"),
                              "KM_D9": res["descriptive"]["D9"]["KM_births"]["n_births"],
                              "far_XA_per_snapshot_D0": res["descriptive"]["D0"]["far_XA_per_snapshot_mean"],
                              "far_XA_per_snapshot_D9": res["descriptive"]["D9"]["far_XA_per_snapshot_mean"]})
        rep["pipeline"] = {"ok": True, **pipe}
    except Exception as e:
        import traceback
        rep["pipeline"] = {"ok": False, "error": repr(e), "trace": traceback.format_exc()}
    rep["checks"]["(e) analysis pipeline runs on real engine output (scaled plan)"] = rep["pipeline"]["ok"]
    rep["pass"] = all(rep["checks"].values())
    (out / "smoke.json").write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps(rep, indent=1, default=float))
    return rep["pass"]


# ============================================================================ selftest (CPU, synthetic)
def synth_series(rng, tp, n_far, hazard, flicker=0, migrate=0, times=None, start_keys=0, N=10 ** 6):
    """Synthetic snapshot series: bonds born continuously (stationary stock n_far), exponential lifetimes; flicker
    bonds are absent at one intermediate snapshot (break and reform); migrate bonds leave the far zone mid-life."""
    times = times or tp.coarse_times()
    dt = times[1] - times[0]
    T0, T1 = times[0], times[-1]
    births = []
    rate = n_far * hazard                       # births per τ for a stationary stock n_far
    t = T0 - 5.0 / hazard
    k = start_keys
    while t < T1:
        t += rng.exponential(1.0 / rate)
        births.append((t, t + rng.exponential(1.0 / hazard), k))
        k += 1
    births = np.array(births)
    fl = set(rng.choice(len(births), size=min(flicker, len(births)), replace=False).tolist()) if flicker else set()
    mg = set(rng.choice(len(births), size=min(migrate, len(births)), replace=False).tolist()) if migrate else set()
    out = []
    for ti in times:
        alive = (births[:, 0] <= ti) & (births[:, 1] > ti)
        idx = np.where(alive)[0]
        keep, far = [], []
        for q in idx:
            b0, b1, key = births[q]
            if q in fl and abs(ti - (b0 + b1) / 2) < dt / 2:
                continue
            keep.append(int(key))
            far.append(not (q in mg and ti > (b0 + b1) / 2))
        o = np.argsort(keep)
        keys = np.array(keep, np.int64)[o]
        farr = np.array(far, bool)[o] if keep else np.zeros(0, bool)
        out.append({"t": float(ti), "keys": keys, "far": farr, "n": np.zeros(len(keys), np.int64),
                    "lam": np.zeros(len(keys)), "d": np.zeros(len(keys))})
    return out


def cmd_selftest():
    t0 = time.time()
    res = []

    def check(name, cond, info=""):
        res.append((name, bool(cond), info))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)

    rng = np.random.Generator(np.random.PCG64(7))
    tp = TP_MAIN
    # --- R1: windows, continuity, far at t only
    check("R1: 15 non-overlapping windows t = 1500..2900", tp.window_starts() == [1500.0 + 100 * k for k in range(15)])
    check("coarse series 151 snapshots, fine 101", len(tp.coarse_times()) == 151 and len(tp.fine_times()) == 101)
    ks = keep_steps("main")
    check("keep set: 151 + 90 = 241 snapshots; pilot 51", len(ks) == 241 and len(keep_steps("pilot")) == 51)
    # hand case: 11 snapshots t = 0..100, three bonds
    times = [float(10 * k) for k in range(12)]
    mk = lambda keys, far=None: {"keys": np.array(sorted(keys), np.int64),
                                 "far": np.array(far if far is not None else [True] * len(keys), bool),
                                 "n": np.zeros(len(keys), np.int64), "lam": np.zeros(len(keys))}
    ser = []
    for k, t in enumerate(times):
        keys = [1, 3]                            # 1: always present; 3: present always but near from t = 50
        far = [True, k < 5]
        if k != 5:
            keys.append(2)                       # 2: absent at t = 50 only (break and reform)
            far.append(True)
        o = np.argsort(keys)
        s = mk(np.array(keys)[o], np.array(far)[o])
        s["t"] = t
        ser.append(s)
    hp = TP(late=(0.0, 110.0), block=100.0, coarse=10.0, s_span=100.0)
    rows = survival_windows(ser, hp)
    check("R1 continuity: bond absent at one intermediate snapshot is lost; far-at-t-only keeps the migrant",
          rows[0]["n"] == 3 and rows[0]["s"] == 2 and rows[0]["s_far"] == 1, str(rows[0]))
    # statistical: S on a stationary exponential stock = e^{−100 h} (memoryless: no length bias)
    for h in (1 / 430.0, 1 / 2900.0, 1 / 50.0):
        S_all = []
        rows = []
        for s in (1, 2):
            sr = synth_series(np.random.Generator(np.random.PCG64(100 + s)), tp, 300, h, start_keys=s * 10 ** 7)
            rows += survival_windows(sr, tp)
        st = s_stat(rows, nboot=2000)
        want = math.exp(-100 * h)
        se = math.sqrt(want * (1 - want) / st["n_bonds"])
        check(f"S(100) synthetic exponential h = 1/{1 / h:.0f}: S ≈ e^(−100h) = {want:.3f}",
              abs(st["S"] - want) < 4 * se + 0.02 and st["ci95"][0] <= want + 4 * se and st["ci95"][1] >= want - 4 * se,
              f"S {st['S']:.4f} CI {st['ci95'][0]:.3f}-{st['ci95'][1]:.3f} n {st['n_bonds']}")
    sr = synth_series(np.random.Generator(np.random.PCG64(5)), tp, 300, 1 / 430.0, flicker=80, migrate=80)
    r0 = survival_windows(sr, tp)
    r1 = survival_windows(synth_series(np.random.Generator(np.random.PCG64(5)), tp, 300, 1 / 430.0), tp)
    check("flicker bonds lower S; migrants lower only the stayed-far variant",
          sum(r["s"] for r in r0) < sum(r["s"] for r in r1) and sum(r["s_far"] for r in r0) < sum(r["s"] for r in r0))
    # bootstrap: reproducible, width ~ binomial
    rows = [{"n": 50, "s": int(x), "s_far": int(x)} for x in rng.binomial(50, 0.7, 30)]
    a, b = s_stat(rows, nboot=10_000), s_stat(rows, nboot=10_000)
    se = math.sqrt(0.7 * 0.3 / 1500)
    w = (a["ci95"][1] - a["ci95"][0]) / (2 * 1.96 * se)
    check("bootstrap: PCG64(12025) reproducible; CI width / binomial ≈ 1", a == b and 0.75 < w < 1.3, f"ratio {w:.2f}")
    a1 = s_stat([{"n": 10, "s": 6, "s_far": 6}] * 30)
    check("S thresholds: S = 0.6 with CI (0.6, 0.6) passes; 0.49 fails",
          a1["pass"] and not s_stat([{"n": 100, "s": 49, "s_far": 49}] * 30)["pass"])
    check("S thresholds: S ≥ 0.5 but CI_lo < 0.4 fails",
          not s_stat([{"n": 1, "s": 1, "s_far": 1}] * 6 + [{"n": 1, "s": 0, "s_far": 0}] * 4)["pass"])
    # --- Δ_k
    nb = 15
    mkb = lambda m, sd, n=2, sh=0: [m + sd * np.random.Generator(np.random.PCG64(sh + i)).standard_normal(nb)
                                     for i in range(n)]
    D9, E9, D0, E0 = mkb(0.10, 0.002, sh=1), mkb(0.0, 0.002, sh=11), mkb(0.02, 0.002, sh=21), mkb(0.02, 0.002, sh=31)
    r = excess_stat(D9, E9, D0, E0)
    dd = np.concatenate([(a - b) - (c - e) for a, b, c, e in zip(D9, E9, D0, E0)])
    check("Δ = mean paired difference; df = 29; z from t", abs(r["delta"] - dd.mean()) < 1e-15 and r["df"] == 29
          and r["pass"], f"Δ {r['delta']:.4f} z {r['z']:.1f}")
    zc = E.z_equiv(2.045229642132703, 29)
    check("t → z: t(29) = 2.0452 (p = 0.05) → z = 1.960", abs(zc - 1.959964) < 2e-4, f"{zc:.5f}")
    check("t → z sign kept; t = ∞ → 40", E.z_equiv(-2.045229642132703, 29) < 0 and E.z_equiv(math.inf, 29) == 40.0)
    # relative floor binding: base 1.0 → floor 0.05; Δ = 0.03 with huge z fails
    r = excess_stat(mkb(1.03, 1e-4, sh=41), mkb(0.0, 1e-4, sh=51), mkb(1.0, 1e-4, sh=61), mkb(0.0, 1e-4, sh=71))
    check("relative floor: Δ = 0.03 < 0.05 × 1.0 fails despite z ≫ 3", not r["pass"] and r["pass_z"]
          and abs(r["floor"] - 0.05) < 1e-3)
    # absolute floor binding: base 0.002 → rel 1e-4, abs 1e-3; Δ = 5e-4 fails
    r = excess_stat(mkb(0.0025, 1e-6, sh=81), mkb(0.0, 1e-6, sh=91), mkb(0.002, 1e-6, sh=101), mkb(0.0, 1e-6, sh=111))
    check("absolute floor: Δ = 5e-4 < 1e-3 fails (relative floor 1e-4 would pass)", not r["pass"] and r["pass_z"]
          and r["floor"] == ABS_FLOOR)
    r = excess_stat(mkb(0.0040, 1e-6, sh=81), mkb(0.0, 1e-6, sh=91), mkb(0.002, 1e-6, sh=101), mkb(0.0, 1e-6, sh=111))
    check("absolute floor: Δ = 2e-3 passes", r["pass"])
    r = excess_stat(mkb(0.11, 0.2, sh=121), mkb(0.0, 0.2, sh=131), mkb(0.0, 0.2, sh=141), mkb(0.0, 0.2, sh=151))
    check("z < 3 fails although Δ is above both floors", not r["pass"] and r["pass_floor"], f"z {r['z']:.2f}")
    r = excess_stat(D9, E9, D0, E0, sel=slice(10, None))
    check("last 500 τ: df = 9", r["df"] == 9)
    # --- decision rows
    rows_ok = [decide(False, True, True) == 1, decide(True, True, True) == 2, decide(True, False, True) == 3,
               decide(True, True, False) == 4, decide(True, False, False) == 5]
    check("decision rows 1–5 (row 4: only A stores)", all(rows_ok), str(rows_ok))
    good = {"ci95": [1e-6, 2e-6]}
    bad = {"ci95": [0.0, 2e-6]}
    check("R2b flag: row 2 with arm A flux CI including 0 → flagged; row 3 uses F; rows 1, 5 never",
          r2b_flag(2, bad, good) == R2B_FLAG and r2b_flag(2, good, bad) is None and r2b_flag(3, good, bad) == R2B_FLAG
          and r2b_flag(5, bad, bad) is None and r2b_flag(1, bad, bad) is None)
    check("stores needs both (i) and (ii)", stores({"pass": True}, {"pass": True}) and not stores({"pass": True},
                                                                                                    {"pass": False}))
    # --- KM
    tt, S, _, _ = kaplan_meier([1, 2, 2, 3, 4], [1, 1, 1, 0, 1])
    check("KM hand case: S(1) = 0.8, S(2) = 0.4, S(4) = 0", np.allclose(S, [0.8, 0.4, 0.0]) and list(tt) == [1, 2, 4])
    check("KM eval step function", km_eval(tt, S, [0, 1, 1.5, 3, 4]) == [1.0, 0.8, 0.8, 0.4, 0.0])
    lt = np.random.Generator(np.random.PCG64(3)).exponential(20.0, 5000)
    cens = np.random.Generator(np.random.PCG64(4)).uniform(0, 100, 5000)
    tt, S, _, _ = kaplan_meier(np.minimum(lt, cens), lt <= cens)
    v = km_eval(tt, S, [10, 20, 40])
    check("KM exponential τ = 20 with censoring", np.allclose(v, np.exp(-np.array([10, 20, 40]) / 20), atol=0.025),
          str(np.round(v, 3)))
    # births on a synthetic 1 τ series (lifetimes long against 1 τ, so the 1 τ snapshots resolve them)
    fine_tp = TP_MAIN
    fs = synth_series(np.random.Generator(np.random.PCG64(9)), fine_tp, 400, 1 / 20.0, times=fine_tp.fine_times())
    dur, ev = km_births(fs, fine_tp)
    km = km_summary(dur, ev, fine_tp.km_grid)
    check("births KM recovers τ = 20 (S(20) ≈ e^−1; interval-censoring bias < 1 τ)",
          km["n_births"] > 500 and abs(km["S"][20] - math.exp(-1.0)) < 0.05, f"S(20) {km['S'][20]:.3f} "
          f"n {km['n_births']}")
    s_h = [{"t": t, "keys": np.array(k, np.int64), "far": np.ones(len(k), bool), "n": np.zeros(len(k), np.int64),
            "lam": np.zeros(len(k))} for t, k in zip(range(5), ([1], [1, 2], [1, 2, 3], [1, 3], [3]))]
    dur, ev = km_births(s_h, TP(fine_dt=1.0))
    check("births hand case: key 2 born at 1, dies at 3 (event 2); key 3 born at 2, censored at 4 (2)",
          sorted(zip(dur.tolist(), ev.tolist())) == [(2.0, False), (2.0, True)])
    # --- census
    L = 20.0
    types = np.array([0, 1, 2, 2, 2, 2, 2], np.int64)
    lam = np.zeros((3, 3, 3))
    lam[2, 0, 1] = lam[2, 1, 0] = 3.0
    pos = np.array([[19.5, 5.0], [0.5, 5.0],            # X–A across the periodic boundary: midpoint x = 0 (= L)
                    [1.99, 5.0], [0.0, 7.0], [18.1, 5.0], [0.0, 3.0001], [0.0, 2.999]])
    # distances from (0, 5): 1.99 in; 2.0 out (strict); 1.9 in (via boundary); 1.9999 in; 2.001 out
    n, Lm = catalysis_at(np.array([[0.0, 5.0]]), np.array([0]), np.array([1]), pos, types, lam, L)
    mid = midpoints(pos, np.array([0]), np.array([1]), L)
    check("midpoint across the boundary wraps to x = 0", np.allclose(mid, [[0.0, 5.0]]) or np.allclose(mid, [[L, 5.0]]),
          str(mid))
    check("census hand case: n = 3 (strict r < r_cat, periodic), Λ = 9", n[0] == 3 and Lm[0] == 9.0, f"{n} {Lm}")
    try:
        import exp012d as Dd
        rp = np.random.Generator(np.random.PCG64(11))
        Lb = 30.0
        ty = rp.integers(0, 3, 600)
        P = rp.uniform(0, Lb, (600, 2))
        i = np.where(ty == 0)[0][:60]
        j = np.where(ty == 1)[0][:60]
        lo, hi = np.minimum(i, j), np.maximum(i, j)
        mid = midpoints(P, lo, hi, Lb)
        n2, L2 = catalysis_at(mid, lo, hi, P, ty, lam, Lb)
        Lbrute = Dd.brute_lambda(np.stack([lo, hi], 1), P, ty, lam, Lb, R_CAT)
        nb2 = Dd.brute_lambda(np.stack([lo, hi], 1), P, ty, (np.arange(3)[:, None, None] == 2) * np.ones((3, 3, 3)),
                              Lb, R_CAT)
        check("Λ and n = exp012d.brute_lambda on random configurations", np.array_equal(L2, Lbrute)
              and np.array_equal(n2, nb2.astype(int)), f"max |ΔΛ| {np.abs(L2 - Lbrute).max()}")
    except ImportError as e:
        check("exp012d importable for the brute-force Λ comparison", False, str(e))
    c = census(np.random.Generator(np.random.PCG64(2)).poisson(MU_PRED["dec"], 200_000), MU_PRED["dec"])
    check("census: μ = 0.201, Poisson P(n ≥ 2) = 0.0177 recovered", abs(MU_PRED["dec"] - 0.2011) < 1e-4 and
          abs(c["P_n_ge_2"] - c["P_n_ge_2_poisson"]) < 0.002 and abs(c["P_n_ge_2_poisson"] - 0.0177) < 3e-4,
          f"{c['P_n_ge_2']:.4f} vs {c['P_n_ge_2_poisson']:.4f}")
    # --- snap_summary end to end on a hand snapshot
    L = box_L()
    vc = [[a * L, b * L] for a, b in VENT_AT]
    N = 8
    ty = np.array([0, 1, 0, 1, 2, 0, 2, 2], np.int64)
    P = np.array([[80.0, 80.0], [81.0, 80.0], [0.25 * L + 3, 0.25 * L], [0.25 * L + 4, 0.25 * L], [80.5, 81.0],
                  [10.0, 10.0], [80.5, 79.2], [0.0, 0.0]])
    bo = -np.ones((N, 4), np.int64)
    for a, b in ((0, 1), (2, 3), (5, 7)):
        bo[a, 0], bo[b, 0] = b, a
    s = snap_summary(P, bo, ty, L, vc, lam)
    check("snap_summary: 2 X–A bonds (far one: n = 2, Λ = 6; vent one near), far X atoms, pair counts",
          list(s["keys"]) == [0 * N + 1, 2 * N + 3] and list(s["far"]) == [True, False] and s["n"][0] == 2
          and s["lam"][0] == 6.0 and s["nX_far"] == 2 and s["nX_near"] == 1 and s["pairs_all"][PAIR_XA] == 2
          and s["pairs_all"][2] == 1, str({k: s[k] for k in ('keys', 'far', 'n', 'nX_far', 'nX_near')}))
    d = vent_d(np.array([[0.25 * L + R_E + ELL_S + 0.001, 0.25 * L], [0.25 * L + R_E + ELL_S - 0.001, 0.25 * L]]), L, vc)
    check("far zone threshold d ≥ ℓ_S = 4.7 from r_e = 9.6", list(is_far(d)) == [True, False])
    # --- stock blocks: end-labelled assignment
    sers = [{"t": t, "xa_far": 1, "nX_far": 10, "xa_near": 0, "nX_near": 5, "pairs_all": np.zeros(9)}
            for t in tp.coarse_times()]
    sb = stock_blocks(sers, tp)
    check("stock blocks: 15 blocks of 10 snapshots (t = 1500 excluded)", len(sb["stock"]) == 15 and
          np.allclose(sb["stock"], 0.1) and np.allclose(sb["grad"], -0.1))
    # --- prune
    tmpd = pathlib.Path(tempfile.mkdtemp())
    (tmpd / "snapshots").mkdir()
    for st in (1_499_000, 1_500_000, 1_505_000, 2_901_000, 2_900_500):
        (tmpd / "snapshots" / f"pos_{st}.f32").write_bytes(b"x")
    prune_snapshots(tmpd, keep_steps("main"))
    left = sorted(int(f.stem.split("_")[1]) for f in (tmpd / "snapshots").iterdir())
    shutil.rmtree(tmpd)
    check("prune keeps only the keep set", left == [1_500_000, 2_901_000], str(left))
    # --- run plan
    pm = plan("main")
    check("plan: main 16 (pilot configs continue from 500 τ), crowd 4 (D1), control 2, pilot 2",
          len(pm) == 16 and len(plan("crowd")) == 4 and len(plan("control")) == 2 and len(plan("pilot")) == 2
          and sum(1 for r in pm if r["parent"]) == 2 and all(r["start_step"] + r["steps"] == 3_000_000 for r in pm))
    check("22 configurations (D1); E* < B control B_XA = 6 > E*_X = 5; decisive μ, crowd μ = 1.005",
          len(ALL_CFGS) == 22 and B_XA["ctl"] > ESTAR[0] and abs(MU_PRED["crowd"] - 1.0053) < 1e-3)
    # --- exports (if built)
    for name, ok, info in check_exports():
        check(name, ok, info)
    n_fail = sum(1 for _, ok, _ in res if not ok)
    print(f"selftest: {len(res) - n_fail}/{len(res)} passed in {time.time() - t0:.1f}s")
    return n_fail == 0


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    sub.add_parser("selftest")
    sub.add_parser("smoke")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=("pilot", "main", "crowd", "control"))
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "build":
        cmd_build(a.force)
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest() else 1)
    elif a.cmd == "smoke":
        sys.exit(0 if cmd_smoke() else 1)
    elif a.cmd == "run":
        if a.jobs > MAX_JOBS:
            print(f"--jobs {a.jobs} capped at {MAX_JOBS}", flush=True)
        sys.exit(0 if cmd_run(a.set, a.jobs) else 1)
    elif a.cmd == "status":
        cmd_status()
    elif a.cmd == "analyze":
        if a.pilot:
            cmd_analyze_pilot(a.out)
        else:
            cmd_analyze(a.out)


if __name__ == "__main__":
    main()
