"""exp-015 "Does capping crowd catalysis (ADR-0025, arm F) let self-catalysed pairs store?" on the GPU engine, as
preregistered in lab/experiments/exp-015-catalysis-cap/README.md with the prereg-review amendment A1 (F1–F8). The new
arms are v0.6-draft-FL = v0.4 kinetic locks with ADR-0023 arm F (§6.3 plain channel Λ_eff = min(Λ, κ₀)) + ADR-0024
light (T_L = 3); the A arms are exp-014's v0.5-draft L arms. Drawn chemistries (Track B), nothing tuned. A thin layer
over exp014.py (imported as W), which imports exp013.py (M), which imports exp012e.py (Z).

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp015.py build [--force]                # F9/F0 (+ A9/A0 for 1062, 1099) exports (CPU, oracle)
    $PY engine/tools/exp015.py selftest                       # screen, plans, configs, statistics, rows (CPU)
    $PY engine/tools/exp015.py smoke                          # GPU: A reuse (F4), F/A identity (F6), F light ledger,
                                                              #      determinism, pipeline, steps/s
    $PY engine/tools/exp015.py run --set pilot|main|seed2 [--chems 1007,1099] [--jobs 4]   # GPU, resumable
    $PY engine/tools/exp015.py status
    $PY engine/tools/exp015.py analyze --pilot                # pilot-diagnostics.json (stop rule, F3, power)
    $PY engine/tools/exp015.py analyze [--out DIR] [--jobs 4] # result.json + media/*.png

Detached: nohup caffeinate -i $PY engine/tools/exp015.py run --set pilot --jobs 4 >/dev/null 2>&1 &
  (runner log runs/exp-015-<set>.stdout, status runs/exp-015-runner.json, engine logs runs/exp-015-logs/).
GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox. At most 4 GPU jobs. `run` refuses
to start until `smoke` has passed (runs/exp-015-smoke/smoke.json).
READ-ONLY on runs/exp-013-* and runs/exp-014-*: exports and runs there are only read.

Chemistries (README "Chemistries"): the self-catalysed set SELF_CAT = 1007, 1016, 1029, 1043, 1062, 1099 (every seed
in 1000–1119 with an exp-003 start state whose exp-013 storage-capable pair has λ_self = max(λ_a(a, b), λ_b(a, b))
≥ 1.5; selftest re-screens) and the positive control 1034. Primary pair = the self-catalysed storage pair with the
largest B (exp-013 order); 1034: its exp-013 primary (6, 6). Scarce type: exp013.scarce_type.

Arms, per chemistry s (README "Setup"; all light on at T_L = 3, 4 vents T_v = 3, exp-003 D start state, 3000 τ from
step 700 000, exp-013/014 observation cadence, late-window keep set):
  F9  arm F, G1 = 9  export runs/exp-015-exports/F9-c<s>   NEW   run exp-015-c<s>-F9
  F0  arm F, G1 = 0  export runs/exp-015-exports/F0-c<s>   NEW   run exp-015-c<s>-F0
  A9  arm A, G1 = 9  1007, 1016, 1029, 1034: REUSED exp-014-c<s>-L9 (export runs/exp-014-exports/L9-c<s>);
                     1043: NEW from exp-014's own L9-c1043 export; 1062, 1099: NEW from runs/exp-015-exports/A9-c<s>
  A0  arm A, G1 = 0  likewise with L0
  Sets: pilot = 1007, 1099 × F9, F0 (4 runs); main = every other new seed-1 run (16; 24 if the F4 reuse smoke
  failed: then every A arm is new); seed2 (F1) = --chems (default: result.json's seed-1 storers) × all four arms at
  run seed 2 (ids …s2, all new).

Analysis (README "Measurements", "Outcome → action", A1). t is τ past the start (700 τ).
  stock    far primary-pair bonds (by canonical midpoint, d ≥ ℓ_S) / far scarce atoms (by position), per snapshot;
           15 blocks of 100 τ over [1500, 3000] τ (exp013.block_mean).
  Δ_s      d_i = [F9 − F0] − [A9 − A0] per block; Δ_s = mean d; z = exp013.ar1_sample (AR(1) n_eff).
  stores   (F2/F5) all of: (1) Δ_s ≥ 0.05 × mean A0 stock; (2) z ≥ 3.5; (3) the last-500 τ Δ has the same sign, is
           ≥ ½ Δ_s and ≥ 0.05 × mean A0 stock; (4) where n_sc ≥ 500 (n_sc = mean far scarce atoms per block
           snapshot in A0): Δ_s × n_sc ≥ 10 and last-500 Δ × n_sc ≥ 10. With n_sc < 500 the bond floor is reported.
  replicate (F1) the four arms at run seed 2; Δ, n_sc and the A0 base within seed 2; confirms iff Δ has the seed-1
           sign, ≥ 0.05 × seed-2 A0 stock, and (n_sc2 ≥ 500 ⇒ Δ × n_sc2 ≥ 10). No z. A chemistry stores iff seed 1
           stores and the replicate confirms; a missing replicate leaves the decision pending (provisional row).
  row 1    a ledger fails (exp-014 checks + F6: nominal closure ≤ 2e-11 kT, |Q_light − Σ flip ΔeE*| = 0); a config or
           snapshot check fails; F0's dilute excited-fraction check fails (F6, exp014.dilute_check); the smoke's F/A
           identity or F light ledger fails; the control 1034 loses storage under F (Δ_1034 < 0 with z ≤ −3.5, or
           F9 S(100) < 0.3).
  row 2    the pilot stop rule fired: far primary-pair S(100) in F9 ≤ 0.15 in both 1007 and 1099, and the pilot is
           informative (F3: A9 fraction of Λ > κ₀ at far primary-pair bond instances ≥ 0.05 in at least one).
  rows 3–5 n = storing self-catalysed chemistries (1034 not counted): ≥ 3 → row 3; 1–2 → row 4 (with the
           saturation flag); 0 → row 5.
  Descriptive (README, F7, F8): S(100) per arm (exp-012e estimator); Λ census per arm (§6.3 sum, Λ_eff, max Λ̂);
  channels (plain, coupled, Swap births and losses of far primary-pair bonds, late window); survival by Λ bin at
  10 τ and 30 τ, F9 against A9; partner valence saturation (far, late); far excited fraction; ledgers with Q_light;
  O1–O3 decision versions [F9 − A9] (and [F0 − A0]); [F0 − A0] in far bonds (all pairs) and primary stock; per-arm
  far scarce counts and absolute far primary bonds; secondary pairs' Δ.

Ambiguities inherited from exp013.py (A1–A21) and exp014.py (B1–B11) apply where the same code runs. New ones,
decided before any run (the lead may overrule):
  B1  Spec label. The engine (lib.rs spec_version) and the oracle labelled every light-on run "v0.5-draft" whatever
      the arm, and the engine was not changed for this experiment. (Since the v0.6 acceptance they label an arm-F
      light run "v0.6"; check_config accepts both for the F arms, exp014.LIGHT_LABELS.) The F exports carry spec_version "v0.6-draft-FL" in
      meta.json, which the engine copies to config.json as export_spec_version; an F run is identified by config
      kinetic_lock.arm == "F" AND export_spec_version == "v0.6-draft-FL" (check_config). result.json labels the F
      arms v0.6-draft-FL.
  B2  F exports = exp-013's D9/D0 export of s (byte copies of pos, types, bonds, e, events) + exp014.light_meta with
      kinetic_lock_arm "F" (the oracle's sim_from_export confirms arm F, T_L 3, G1, ΔG, E*). For 1062 and 1099 (no
      exp-013 export) the D9/D0 exports are built by exp013.build_export into runs/exp-015-exports/D9-c<s>, and the
      new A arms there by exp014.build_light_export (arm A): exp-014's code path. 1043's A arms use exp-014's own
      L9/L0-c1043 exports (built by exp014.py build, never run).
  B3  F4 reuse smoke: A9 and A0 of 1007 (exp-014 L9/L0 exports, seed 1) for 20 τ at the current commit must equal
      runs/exp-014-c1007-L9 / -L0 in every ledger.csv row and every metrics.csv row 0–20 τ (all common columns but
      steps_per_sec; string equality = bit equality), and pass the arm-A config check. It is recorded in smoke.json
      with the exp-014 L-arm commits (EXP014_COMMITS) and the current commit. A failure is not row 1 (F4): `run`
      then plans every A arm as a new run at the current commit (ids exp-015-c<s>-A9/A0) and the analysis uses them.
  B4  F/A identity smoke (F6) at G1 = 0: F0 and A0 of SMOKE_STEP_CHEMS run STEP_N steps with a snapshot every step.
      The first step d whose pos or bonds snapshot differs is found. Pass iff (a) both runs are bit-identical over
      all STEP_N steps (final pos, bonds, e, event totals), or (b) the step d − 1 states are identical (per-step
      snapshots, and a prefix run of d − 1 steps per arm compared on final pos, bonds, e and event and excitation
      totals; skipped when d − 1 = 0: the start state), the configs agree in everything but the arm, the cap and the
      export label, the positions at d are identical (the divergence is a reaction, not motion), and every connected
      component (over shared atoms) of the atom pairs whose bond differs at d contains a pair with §6.3 Λ > κ₀
      (exp013.lam_at on the step-d f32 positions). Within one step a difference can only start at an attempt with
      Λ_eff = min(Λ, κ₀) ≠ Λ and spread through shared atoms, so (b) is "identical up to the first step where a
      capped Λ occurs", with every difference traced to a capped Λ. Plus a control that must be bit-identical: F0
      with κ₀ = 1e30 (smoke-only export; in the engine κ₀ is only the arm-F cap) against A0 over all STEP_N steps.
      Measured (smoke 2026-12-21): crowds with Λ > κ₀ exist from the first step in 1007 and 1034, so case (b)
      holds with d = 1 (the prefix is the start state); the no-cap control is bit-identical.
  B5  Stores (F2/F5): "same sign" is strict (sign(last-500 Δ) = sign(Δ_s) ≠ 0); "≥ half" is last-500 Δ ≥ 0.5·Δ_s;
      the relative floor of every item is 0.05 × mean A0 stock over the 15 blocks (full window); the bond floor uses
      the full-window n_sc for both parts and applies iff n_sc ≥ 500 (exp-014 A5 analogue).
  B6  Replicate (F1): "clears the 10-bond floor where the seed-2 A0 far scarce count is ≥ 500" uses the seed-2 n_sc;
      the last-500 part is reported, not required (exp-014 B6).
  B7  Pilot (README, F3, F8). S(100) = exp-012e/013 estimator (non-overlapping 100 τ windows from 1500 τ,
      continuously bonded at every 10 τ snapshot). A chemistry with no far primary-pair bond at any window start has
      S(100) None, which counts as ≤ 0.15 for the stop rule (no persisting far bond) and is flagged. The F3 fraction
      is P(Λ > κ₀) over A9's far primary-pair bond instances (late snapshots); 1099's A9 is a main-set run, so while
      it is absent the F9 census (the same geometric §6.3 sum: exactly the instances where F's cap binds) is used and
      flagged as a proxy. Power: with all four arms present, the AR(1) SE of d (Δ itself not reported); otherwise
      √2 × the SE of [F9 − F0] (approximation, flagged). MDD = 3.5 × SE, also in bonds (× A0 n_sc, or F0's).
  B8  Survival by Λ bin (ADR-0025 R1a): starts = every late-window snapshot t with t + lag ≤ 3000 τ (overlapping,
      every 10 τ); far primary-pair bonds at t binned by their §6.3 sum Λ at t; survival = the same atom pair is
      bonded at t + lag (anywhere; no continuity requirement). Bins LAM_EDGES (ADR-0025's bins are unions of them).
      Reported for every arm; F9 against A9 is the table.
  B9  Census (ADR-0025 R3): instances = far primary-pair bonds in every late snapshot (151, as exp-014); Λ = Σ λ over
      atoms within r_cat of the midpoint (participants excluded, exp013.lam_at); Λ_eff = min(Λ, κ₀); Λ̂ = the largest
      single λ there (0 if none). Also P(Λ > κ₀) (where F binds) and P(Λ_eff ≠ Λ̂) (where F and "max" differ).
  B10 Organisation [F9 − A9] (README "descriptive"): exp-014's decision versions (bonds of every storage-capable pair
      excluded), composition-standardised to A0's far type fractions (A0 plays exp-014's O0 role), Δ relative to
      |mean A9|, effect iff |Δ| ≥ 0.02 and |z| ≥ 3.8. [F0 − A0] relative to |mean A0| alongside. Not in any row.
  B11 Row 4 saturation flag: a storer is "less saturated" iff its start-state partner saturation (README table,
      recomputed in the selftest) is below the median of the six; the flag "saturation, not catalysis, limits" is set
      iff every storer is less saturated.
  B12 Row 1 does not include the F4 reuse smoke (B3). The F0 dilute check is row 1 (F6); A0's (new runs) and F9's
      are descriptive. The control's Δ_1034 uses the same Δ and z; its S(100) None counts as < 0.3 (row 1).
  B13 F7 "far bonds (all pairs)": bonds with a far canonical midpoint, all type pairs, per snapshot, block means;
      [F0 − A0] in bonds, relative to A0, with the AR(1) z; primary stock [F0 − A0] per atom and in bonds (A0 n_sc).
  B14 Row 5 ("0 of 6 store, pilot passed") is also the row when the pilot was uninformative (F3); the flag is kept.
  B15 Seed 2 needs no smoke of its own: --run-seed 2 is exp-014's tested path (engine_cmd).
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import dataclasses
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
import exp010b as X  # noqa: E402  (run_done, now_iso, git_commit)
import exp012b as Y  # noqa: E402  (geometry)
import exp012e as Z  # noqa: E402  (TP, RunCtx, survival, final_hashes, prune_snapshots, Logger, …)
import exp013 as M   # noqa: E402  (screen, exports, snapshot stats, statistics)
import exp014 as W   # noqa: E402  (light exports, light ledger, light summaries, dilute check, org contrast)

REPO, BIN, RUNS = X.REPO, X.BIN, X.RUNS
EXP_DIR = REPO / "lab" / "experiments" / "exp-015-catalysis-cap"
EXPORTS = RUNS / "exp-015-exports"
LOG_ROOT = RUNS / "exp-015-logs"
STATUS = RUNS / "exp-015-runner.json"
SMOKE_DIR = RUNS / "exp-015-smoke"
SIDECAR = "exp015-run.json"
EXP_ID = "exp-015"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ============================================================================ preregistered constants (one block)
# README "Chemistries", "Setup", "Pilot", "Measurements", "Outcome → action" and amendment A1 (F1–F8). Edit here.
SELF_CAT = (1007, 1016, 1029, 1043, 1062, 1099)          # the self-catalysed set (seed order)
CONTROL = 1034                                           # positive control (stores under A in exp-014)
CHEMS = SELF_CAT + (CONTROL,)
PILOT = (1007, 1099)
PRIMARY = {1007: (0, 1), 1016: (0, 5), 1029: (2, 6), 1043: (0, 1), 1062: (1, 1), 1099: (1, 4), 1034: (6, 6)}
# README table: λ_self, B, partner type, partner saturation (start state), primary-pair bonds at start
README_TABLE = {1007: (2.34, 2.40, 1, 0.79, 13), 1016: (2.89, 3.99, 0, 0.48, 0), 1029: (2.96, 3.18, 6, 0.76, 1),
                1043: (2.71, 3.18, 0, 0.80, 2), 1062: (2.44, 2.28, 1, 0.97, 0), 1099: (2.44, 1.91, 1, 0.78, 42)}
CONTROL_LAMSELF = 0.51
SCREEN_SEEDS = tuple(range(1000, 1120))                  # README: 1000–1119, those with exp-003 start states
LAMSELF_MIN = 1.5
ARMS = ("F9", "F0", "A9", "A0")
F_ARMS, A_ARMS = ("F9", "F0"), ("A9", "A0")
ARM_LOCK = {"F9": "F", "F0": "F", "A9": "A", "A0": "A"}
ARM_G1 = {"F9": 9.0, "F0": 0.0, "A9": 9.0, "A0": 0.0}
ARM_SRC13 = {"F9": "D9", "F0": "D0", "A9": "D9", "A0": "D0"}   # exp-013-style source export of each arm
ARM_L14 = {"A9": "L9", "A0": "L0"}                             # the exp-014 arm an A arm equals
REUSE_A = (1007, 1016, 1029, 1034)                             # exp-014 L runs reused as A arms (seed 1)
EXP014_COMMITS = {1007: "dfaa63e", 1016: "83d3feb", 1029: "83d3feb", 1034: "83d3feb"}   # A1 F4
SPEC_FL = "v0.6-draft-FL"                                      # F arms (B1)
SPEC_A = W.SPEC_LIGHT                                          # "v0.5-draft"
T_L = W.T_L
G_X = M.G_X
KAPPA0 = M.KAPPA0
START_STEP, RUN_TAU = M.START_STEP, M.RUN_TAU
TP_MAIN, TP_SMOKE = M.TP_MAIN, M.TP_SMOKE
REL_FLOOR = 0.05                    # Δ ≥ 5 % of the A0 stock per atom (full and last-500)
BOND_FLOOR = 10.0                   # bonds, where n_sc ≥ BOND_FLOOR_MIN_NSC (F5)
BOND_FLOOR_MIN_NSC = 500.0          # A0 far scarce-atom count from which the bond floor decides
Z_STORE = 3.5
LAST_HALF = 0.5                     # last-500 Δ ≥ ½ Δ_s
MDD_Z = 3.5
S100_STOP = 0.15                    # pilot stop: F9 S(100) ≤ 0.15 in both pilot chemistries
UNINFORMATIVE_FRAC = 0.05           # F3: A9 P(Λ > κ₀) < 5 % in both → pilot uninformative
CONTROL_Z = -3.5                    # row 1: Δ_1034 < 0 with z ≤ −3.5
CONTROL_S100_MIN = 0.3              # row 1: F9 S(100) of 1034 < 0.3
ROW3_MIN = 3                        # ≥ 3 of 6 store
CLOSURE_TOL = 2e-11                 # F6: nominal ledger closure, kT
LIGHT_TOL = 0.0                     # F6: |Q_light − Σ flip ΔeE*|
ORG_Z, ORG_DELTA = M.ORG_Z, M.ORG_DELTA   # 3.8, 0.02 (descriptive here)
ORG_METRICS = M.ORG_METRICS
LAM_EDGES = (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0, math.inf)   # B8
SURV_LAGS = (10.0, 30.0)
SURV_LAGS_SMOKE = (1.0, 3.0)
N_BOOT, BOOT_SEED = M.N_BOOT, 15015
MAX_JOBS = 4
SMOKE_CHEM = 1007
SMOKE_TAU = 20
SMOKE_STEP_CHEMS = (1007, 1034)     # B4
STEP_N = 200                        # B4: steps with a snapshot every step
NOCAP_KAPPA0 = 1e30                 # B4 control: an arm-F cap that cannot bind (smoke only)
SMOKE_HIST_EVERY, SMOKE_SNAP_EVERY = M.SMOKE_HIST_EVERY, M.SMOKE_SNAP_EVERY
POLL_S = 20.0
SEED2_SUFFIX = "s2"

ACTIONS = {
    1: "Check fails: stop and debug or diagnose. Nothing is interpreted.",
    2: "Pilot stop rule fired: reject ADR-0025 (mechanism falsified). Record 'storage and self-catalysis exclude each "
       "other for a reason other than crowd catalysis (candidate: saturation)'. Write up the Track B map.",
    3: "≥ 3 of 6 store: accept arm F with light as the background (gate i). Record the stores and their S(100). Next: "
       "(1) the no-light F gate, value-checked; (2) an organisation study on the storing self-catalysed chemistries; "
       "(3) day/night.",
    4: "1–2 of 6 store: not accepted. Report per chemistry with saturation; if every storer is among the less "
       "saturated, record 'saturation, not catalysis, limits' and go to the write-up.",
    5: "0 of 6 store, pilot passed: reject ADR-0025 (F makes bonds persist but no stock forms; supply- or "
       "saturation-limited). Write-up.",
}
DEFINITIONS = {
    "far_bond": "bond midpoint (canonical torus midpoint) at d ≥ ℓ_S = 4.7σ from the nearest vent edge (r_e = 9.6σ)",
    "far_atom": "atom position at d ≥ ℓ_S",
    "stock": "far primary-pair bonds / far scarce atoms, per snapshot; block = mean of the 10 snapshots in "
             "(1500 + 100i, 1600 + 100i] τ",
    "delta_s": "mean over 15 blocks of [F9 − F0] − [A9 − A0]",
    "n_sc": "mean far scarce-atom count per late-window block snapshot in A0 (seed 2: in A0s2)",
    "relative_floor": "0.05 × mean A0 far stock per atom (15 blocks); full and last-500 Δ",
    "bond_floor": "Δ × n_sc ≥ 10 bonds, full and last-500, deciding only where n_sc ≥ 500",
    "lambda": "§6.3 Σ λ over atoms within r_cat of the bond midpoint (participants excluded); Λ_eff = min(Λ, κ₀); "
              "Λ̂ = largest single λ",
    "spec_labels": {"F9": SPEC_FL, "F0": SPEC_FL, "A9": SPEC_A, "A0": SPEC_A},
}


def tstep(t):
    return int(round(t * 1000))


def sha(p):
    return M.sha(p)


# ============================================================================ chemistries
def lam_self(t, a, b):
    """λ_self = max(λ_a(a, b), λ_b(a, b)); the λ table is indexed [catalyst, a, b]."""
    lam = np.asarray(t["lam"], float)
    return float(max(lam[a, a, b], lam[b, a, b]))


def self_cat_pairs(t):
    """The exp-013 storage-capable pairs of a chemistry whose own types catalyse them (λ_self ≥ 1.5), primary first
    (largest B; exp013.order_pairs)."""
    return [p for p in M.order_pairs(M.storage_pairs(t)) if lam_self(t, p["a"], p["b"]) >= LAMSELF_MIN]


def screen(seeds=SCREEN_SEEDS):
    """README "Chemistries": seeds with an exp-003 start state and a self-catalysed storage-capable pair."""
    rows = []
    for s in seeds:
        if not M.exp003_has(s):
            continue
        t = M.chem_tables(s)
        sp = self_cat_pairs(t)
        if sp:
            rows.append({"seed": s, "pairs": [(p["a"], p["b"]) for p in sp], "B": [p["B"] for p in sp],
                         "lam_self": [lam_self(t, p["a"], p["b"]) for p in sp]})
    return rows


def primary_of(chem):
    """The exp-015 primary pair: the largest-B self-catalysed storage pair; the control keeps its exp-013 primary."""
    t = M.chem_info(chem)
    if chem == CONTROL:
        p = t["pairs"][0]
        return (p["a"], p["b"])
    sp = self_cat_pairs(t)
    if not sp:
        raise ValueError(f"{chem}: no self-catalysed storage pair")
    return (sp[0]["a"], sp[0]["b"])


def ci15(chem):
    """exp014.ci_full with the exp-015 primary pair first (the other storage-capable pairs follow in exp-013 order);
    asserts the preregistered primary."""
    ci = W.ci_full(chem)
    prim = primary_of(chem)
    assert prim == PRIMARY[chem], (chem, prim, PRIMARY[chem])
    k = ci["pairs"].index(prim)
    order = [k] + [i for i in range(len(ci["pairs"])) if i != k]
    ci["pairs"] = [ci["pairs"][i] for i in order]
    ci["scarce"] = [ci["scarce"][i] for i in order]
    return ci


def start_facts(chem):
    """Start state (exp-003 D final state): partner saturation (max over the primary-pair types, full valence) and
    primary-pair bonds (README table)."""
    a, b = PRIMARY[chem]
    d = M.src_state(chem, "D")
    m = json.loads((d / "meta.json").read_text())
    ty = np.fromfile(d / "types.i32", "<i4")
    bo = np.fromfile(d / "bonds.i32", "<i4").reshape(-1, 4)
    deg = (bo >= 0).sum(1)
    val = np.asarray(m["valence"])
    sat = {int(t): float((deg[ty == t] == val[t]).mean()) for t in sorted({a, b})}
    i, k = np.nonzero(bo >= 0)
    j = bo[i, k]
    s = i < j
    tl, th = np.minimum(ty[i[s]], ty[j[s]]), np.maximum(ty[i[s]], ty[j[s]])
    pt = max(sat, key=lambda t: sat[t])
    return {"saturation": sat, "partner_type": pt, "partner_saturation": sat[pt],
            "pair_bonds": int(((tl == a) & (th == b)).sum())}


# ============================================================================ exports
def d_export(arm13, chem):
    """exp-013-style D9/D0 export: exp-013's own (read only) where exp-013 built one, else runs/exp-015-exports (B2)."""
    if chem in tuple(M.MAIN) + tuple(M.EXTENSION):
        return M.export_dir(arm13, chem)
    return EXPORTS / f"{arm13}-c{chem}"


def export_dir(arm, chem):
    """A arms of chemistries exp-014 built exports for: exp-014's L exports (read only); everything else here."""
    if arm in A_ARMS and chem in tuple(W.MAIN) + tuple(W.EXTENSION):
        return W.export_dir(ARM_L14[arm], chem)
    return EXPORTS / f"{arm}-c{chem}"


def own_export(arm, chem):
    return export_dir(arm, chem).parent == EXPORTS


def condition(arm):
    return (f"{arm}: arm F (ADR-0025), G1 {ARM_G1[arm]:g}, light T_L {T_L:g}" if ARM_LOCK[arm] == "F"
            else f"{arm}: arm A, G1 {ARM_G1[arm]:g}, light T_L {T_L:g} (exp-014 {ARM_L14[arm]} code path)")


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep = []
    for chem in CHEMS:
        for arm13 in ("D9", "D0"):
            d = d_export(arm13, chem)
            if d.parent != EXPORTS:
                continue
            if (d / "meta.json").exists() and not force:
                r = {"base": arm13, "chem": chem, "dir": str(d), "existing": True}
            else:
                t0 = time.time()
                r = M.build_export(arm13, chem, d)
                r.update(base=arm13, seconds=round(time.time() - t0, 1))
            rep.append(r)
            print(json.dumps(r, default=str), flush=True)
        for arm in ARMS:
            d = export_dir(arm, chem)
            if not own_export(arm, chem):
                r = {"arm": arm, "chem": chem, "dir": str(d), "exp014_export": True,
                     "present": (d / "meta.json").exists()}
            elif (d / "meta.json").exists() and not force:
                r = {"arm": arm, "chem": chem, "dir": str(d), "existing": True}
            else:
                t0 = time.time()
                r = W.build_light_export(d_export(ARM_SRC13[arm], chem), d, T_L, ARM_G1[arm], condition(arm),
                                         lock_arm=ARM_LOCK[arm], experiment="exp-015",
                                         spec=SPEC_FL if ARM_LOCK[arm] == "F" else None)
                r.update(arm=arm, chem=chem, seconds=round(time.time() - t0, 1))
            rep.append(r)
            print(json.dumps(r, default=str), flush=True)
    missing = [r["dir"] for r in rep if r.get("exp014_export") and not r["present"]]
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "exports": rep, "missing_exp014_exports": missing},
                                                   indent=1, default=str))
    if missing:
        print(f"MISSING exp-014 exports {missing}: run exp014.py build first", flush=True)
    return not missing


def m_check_export(arm13, chem, d):
    """exp013.check_export on an exp-013-style export at another path (exp013 resolves export_dir at call time)."""
    orig = M.export_dir
    try:
        M.export_dir = lambda a, c: pathlib.Path(d)
        return M.check_export(arm13, chem)
    finally:
        M.export_dir = orig


def check_export(arm, chem):
    """Selftest: an exp-015 export against its source (byte copies; meta = light law (+ arm F) only; the source
    export itself as preregistered); exp-014's own A exports via exp014.check_export / its meta."""
    d = export_dir(arm, chem)
    if not (d / "meta.json").exists():
        return None
    if not own_export(arm, chem):
        if chem in W.MAIN or chem in W.EXTENSION:
            return W.check_export(ARM_L14[arm], chem) or []
    src = d_export(ARM_SRC13[arm], chem)
    errs = [f"{f} not a byte copy of {src}" for f in ("pos.f64", "types.i32", "bonds.i32", "e.i8", "events.json")
            if sha(d / f) != sha(src / f)]
    m, sm = json.loads((d / "meta.json").read_text()), json.loads((src / "meta.json").read_text())
    spec = SPEC_FL if ARM_LOCK[arm] == "F" else SPEC_A
    errs += W.meta_diff_errors(m, sm, T_L, ARM_LOCK[arm], spec)
    errs += (M.check_export(ARM_SRC13[arm], chem) if src.parent != EXPORTS
             else m_check_export(ARM_SRC13[arm], chem, src)) or []
    if m["physics"]["G1"] != ARM_G1[arm] or m.get("kinetic_lock_arm") != ARM_LOCK[arm]:
        errs.append(f"G1 {m['physics']['G1']} arm {m.get('kinetic_lock_arm')}")
    if m.get("experiment") != "exp-015":
        errs.append(f"experiment {m.get('experiment')}")
    return errs


# ============================================================================ runs
def smoke_doc(root=None):
    p = (root or SMOKE_DIR) / "smoke.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except Exception:
        return {"pass": False, "error": "unreadable"}


def reuse_default():
    """B3: A arms are reused unless the smoke ran and its F4 reuse check failed."""
    s = smoke_doc()
    if s is None:
        return True
    return bool((s.get("reuse") or {}).get("identical", False))


def arm_run(arm, chem, seed=1, reuse=None):
    """The run record of one arm. A arms of REUSE_A at seed 1 are exp-014's L runs (read only) while reuse holds."""
    reuse = reuse_default() if reuse is None else reuse
    base = {"arm": arm, "chem": chem, "seed": seed, "start_step": START_STEP, "steps": tstep(RUN_TAU),
            "light": True, "lock": ARM_LOCK[arm], "G1": ARM_G1[arm], "src13": ARM_SRC13[arm],
            "state": str(export_dir(arm, chem))}
    if arm in A_ARMS and seed == 1 and chem in REUSE_A and reuse:
        r14 = W.arm_run(ARM_L14[arm], chem)
        assert r14["state"] == base["state"] and not r14["reused"], (r14, base)
        return {**base, "id": r14["id"], "reused": True, "r14": r14, "exp014_commit": EXP014_COMMITS[chem]}
    return {**base, "id": f"exp-015-c{chem}-{arm}" + (SEED2_SUFFIX if seed == 2 else ""), "reused": False}


def plan(which, chems=None, reuse=None):
    if which == "pilot":
        rs = [arm_run(a, c, 1, reuse) for c in PILOT for a in F_ARMS]
    elif which == "main":
        rs = [arm_run(a, c, 1, reuse) for c in CHEMS for a in ARMS]
        rs = [r for r in rs if not r["reused"] and not (r["chem"] in PILOT and r["arm"] in F_ARMS)]
    elif which == "seed2":
        if not chems:
            raise SystemExit("seed2 needs --chems (or a result.json listing seed-1 storers)")
        bad = [c for c in chems if c not in CHEMS]
        if bad:
            raise SystemExit(f"not an exp-015 chemistry: {bad}")
        rs = [arm_run(a, c, 2, reuse) for c in chems for a in ARMS]
    else:
        raise SystemExit(f"unknown set {which}")
    for r in rs:
        r["set"] = which
        assert not r["reused"] and r["id"].startswith("exp-015-"), r["id"]
    return rs


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None, snap_every=None):
    """exp014.engine_cmd (exp-013 cadence; --run-seed for seed 2) with experiment exp-015."""
    cmd = W.engine_cmd(r, out=out, run_id_=run_id_, steps=steps, hist_every=hist_every, snap_every=snap_every)
    cmd[cmd.index("--experiment") + 1] = "exp-015"
    return cmd


def read_sidecar(rdir):
    try:
        return json.loads((pathlib.Path(rdir) / SIDECAR).read_text())
    except Exception:
        return None


def is_done(r, root=None):
    if r.get("reused"):
        return W.is_done(r["r14"], root)
    rdir = pathlib.Path(root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    if sc is None:
        return False
    return (X.run_done(rdir, r["start_step"] + r["steps"]) and M.kept_complete(rdir)
            and all(sc.get(k) == r[k] for k in ("arm", "chem", "seed", "start_step", "steps", "state", "lock")))


def check_config(r, rdir, t_l=T_L):
    """exp014.check_config (excitation, ΔG, E*, vents, counts, chemistry seed, light T_L, run seed, start step) with
    the arm's lock arm, + B1: export_spec_version v0.6-draft-FL for F arms (v0.5-draft for A arms)."""
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    rr = {**r, "src13": r.get("src13", ARM_SRC13.get(r["arm"])), "light": True}
    lock = r.get("lock", ARM_LOCK.get(r["arm"]))
    errs = W.check_config(rr, rdir, t_l, lock_arm=lock)
    want = SPEC_FL if lock == "F" else SPEC_A
    if cfg.get("export_spec_version") != want:
        errs.append(f"export spec {cfg.get('export_spec_version')} (want {want})")
    if (cfg.get("kinetic_lock") or {}).get("arm") != lock:
        errs.append(f"kinetic_lock.arm {(cfg.get('kinetic_lock') or {}).get('arm')} (want {lock})")
    return errs


def run_jobs(runs, jobs, log, which, T=None):
    """exp014.run_jobs with this tool's ids, config check, sidecar and status file. Reused runs are never touched.
    T: the tool module whose EXP_ID, STATUS, LOG_ROOT, SIDECAR, DEFINITIONS, is_done, check_config and engine_cmd
    are used (default this one; exp-016 passes its own)."""
    T = T or sys.modules[__name__]
    assert not any(r.get("reused") for r in runs)
    jobs = max(1, min(int(jobs), MAX_JOBS))
    T.LOG_ROOT.mkdir(parents=True, exist_ok=True)
    todo = [r for r in runs if not T.is_done(r)]
    busy = [r["id"] for r in todo if M.in_progress_elsewhere(r)]
    if busy:
        log(f"skipping runs in progress elsewhere: {busy}")
    queue = [r for r in todo if r["id"] not in busy]
    st = {"done": len(runs) - len(todo), "failed": [], "running": [], "skipped_busy": busy}
    lock = threading.Lock()
    keep = M.keep_steps()

    def status():
        T.STATUS.write_text(json.dumps({"experiment": T.EXP_ID, "set": which, "updated": X.now_iso(), "jobs": jobs,
                                      "total": len(runs), **st}, indent=1))

    def finish(r, rdir):
        errs = T.check_config(r, rdir)
        if errs:
            log(f"{r['id']}: config.json does not match the arm ({'; '.join(errs)}); not marked done")
            return
        n = Z.prune_snapshots(rdir, keep)
        (rdir / T.SIDECAR).write_text(json.dumps({
            **{k: r[k] for k in ("arm", "chem", "seed", "set", "start_step", "steps", "state", "light", "G1",
                                 "lock")},
            "spec_label": T.DEFINITIONS["spec_labels"][r["arm"]],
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
            t0 = time.time()
            with open(T.LOG_ROOT / f"{r['id']}.log", "w") as lf:
                p = subprocess.Popen(T.engine_cmd(r), stdout=lf, stderr=subprocess.STDOUT)
                while p.poll() is None:
                    time.sleep(POLL_S)
                    Z.prune_snapshots(rdir, keep)
                rc = p.returncode
            if rc == 0:
                finish(r, rdir)
            ok = rc == 0 and T.is_done(r)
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


def seed2_default():
    p = EXP_DIR / "result.json"
    if p.exists():
        try:
            return json.loads(p.read_text())["seed2"]["needed"]
        except Exception:
            return None
    return None


def cmd_run(which, jobs, chems=None):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    sm = smoke_doc()
    if sm is None or not sm.get("pass"):
        raise SystemExit("smoke has not passed (runs/exp-015-smoke/smoke.json): run `smoke` first")
    if which == "seed2" and not chems:
        chems = seed2_default()
    runs = plan(which, chems)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    log = Z.Logger(RUNS / f"exp-015-{which}.stdout")
    log(f"[{X.now_iso()}] exp-015 run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs, git "
        f"{X.git_commit()}, A reuse {'ON (exp-014 L runs)' if reuse_default() else 'OFF (F4 failed: A arms new)'}")
    return run_jobs(runs, jobs, log, which)


def all_records(seed=1):
    return {(c, a): arm_run(a, c, seed) for c in CHEMS for a in ARMS}


def cmd_status():
    for seed in (1, 2):
        for (c, a), r in all_records(seed).items():
            p = RUNS / r["id"] / "progress.json"
            if seed == 2 and not p.exists():
                continue
            s = "missing"
            if p.exists():
                try:
                    pr = json.loads(p.read_text())
                    s = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
                except Exception:
                    s = "progress.json unreadable"
            print(f"{r['id']:26s} {'reused' if r['reused'] else '      '} {'DONE' if is_done(r) else '    '} {s}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ snapshot statistics
def lam_at15(mid, i, j, pos, types, lam, L, rcat=M.R_CAT, chunk=512):
    """exp013.lam_at (A12: §6.3 Σ λ about each midpoint, atoms c ∉ {i, j}, |x_c − m| < r_cat strict, minimum image;
    n = atoms with λ > 0) + Λ̂ = the largest single λ there (B9; 0 if none). The sum is the same arithmetic."""
    n = np.zeros(len(mid), np.int64)
    Lam = np.zeros(len(mid))
    Lmax = np.zeros(len(mid))
    if len(mid) == 0:
        return n, Lam, Lmax
    ti, tj = types[i], types[j]
    rel = np.where((lam[:, ti, tj] != 0).any(1))[0]
    cand = np.where(np.isin(types, rel))[0]
    if len(cand) == 0:
        return n, Lam, Lmax
    pc, tc = pos[cand], types[cand]
    for s in range(0, len(mid), chunk):
        m = mid[s:s + chunk]
        dx = Z.mi(pc[None, :, 0] - m[:, None, 0], L)
        dy = Z.mi(pc[None, :, 1] - m[:, None, 1], L)
        inside = (dx * dx + dy * dy < rcat * rcat) & (cand[None, :] != i[s:s + chunk, None]) & \
                 (cand[None, :] != j[s:s + chunk, None])
        lv = lam[tc[None, :], ti[s:s + chunk, None], tj[s:s + chunk, None]]
        w = np.where(inside, lv, 0.0)
        Lam[s:s + chunk] = w.sum(1)
        Lmax[s:s + chunk] = w.max(1)
        n[s:s + chunk] = (inside & (lv > 0)).sum(1)
    return n, Lam, Lmax


def snap_stats15(pos, bonds, types, L, vc, ci, Bt, valence, census=True):
    """exp013.snap_stats (census off) + the B9 census (Σ Λ, n, Λ̂) at the primary pair's far bonds, recomputed from
    the same sorted keys and midpoints, + far bonds of all pairs (B13) and all bonds."""
    s = M.snap_stats(pos, bonds, types, L, vc, ci, Bt, valence, census=False)
    N = len(types)
    keys, pf = s["series"]["keys"], s["series"]["far"]
    pi, pj = keys // N, keys % N
    nn, lm, lx = np.zeros(len(keys), np.int64), np.zeros(len(keys)), np.zeros(len(keys))
    if len(keys):
        mid = Z.midpoints(pos, pi, pj, L)
        far = Z.is_far(Z.vent_d(mid, L, vc))
        if not np.array_equal(far, pf):
            raise ValueError("far flags differ from exp013.snap_stats")
        if census and pf.any():
            nn[pf], lm[pf], lx[pf] = lam_at15(mid[pf], pi[pf], pj[pf], pos, types, ci["_lam"], L)
    s["series"] = {"keys": keys, "far": pf, "n": nn, "lam": lm, "lam_max": lx}
    ii, kk = np.nonzero(bonds >= 0)
    jj = bonds[ii, kk].astype(np.int64)
    m = ii < jj
    i, j = ii[m].astype(np.int64), jj[m]
    s["bonds_all"] = int(len(i))
    s["bonds_far_all"] = int(Z.is_far(Z.vent_d(Z.midpoints(pos, i, j, L), L, vc)).sum()) if len(i) else 0
    return s


def ledger15(rdir, state, xh=None, light=True):
    """exp014.ledger_check + F6: nominal closure ≤ 2e-11 kT and (light on) |Q_light − Σ flip ΔeE*| ≤ 0. light=False
    (exp-016): exp014's light-off ledger (no Q_light) and the closure only."""
    out = W.ledger_check(rdir, state, light, xh)
    nc = out.get("nominal_closure")
    li = out.get("light") or {}
    out["strict"] = {"closure_abs_diff": nc.get("abs_diff") if isinstance(nc, dict) else None,
                     "closure_tol": CLOSURE_TOL, "light_abs_diff": li.get("abs_diff"), "light_tol": LIGHT_TOL}
    out["strict"]["ok"] = bool(isinstance(nc, dict) and nc["abs_diff"] <= CLOSURE_TOL
                               and (not light or (li.get("abs_diff") is not None and li["abs_diff"] <= LIGHT_TOL)))
    out["ok_exp014"] = out["ok"]
    out["ok"] = bool(out["ok"] and out["strict"]["ok"])
    return out


SERIES_FIELDS = ("pair_far", "pair_near", "nt_far", "nt_near", "ends_in", "ends_ex", "eb_in", "eb_ex", "sat_far",
                 "sat_all", "o2_bw", "o2_aw", "bonds_far_all", "bonds_all")


def summarise_run(job):
    """Everything the analysis needs from one run directory (a worker process; reads only)."""
    rdir, state, ci, tp, start = job["rdir"], job["state"], job["ci"], job["tp"], job["start_step"]
    ctx = Z.RunCtx(rdir)
    ci = dict(ci)
    ci["_lam"] = ctx.lam
    if ctx.lam.shape[0] != ci["K"]:
        raise ValueError(f"{rdir}: K mismatch")
    valence = json.loads((pathlib.Path(rdir) / "final_state" / "meta.json").read_text())["valence"]
    times = tp.coarse_times()
    rows, errs = [], []
    for k, t in enumerate(times):
        pos, bonds = ctx.load(start + tstep(t))
        if k in (0, len(times) - 1):
            errs += Z.snapshot_errors(pos, bonds, ctx.types, np.array(valence), ctx.L)
        rows.append(snap_stats15(pos, bonds, ctx.types, ctx.L, ctx.vc, ci, ctx.Bt, valence,
                                 census=job.get("census", True)))
    S = {"id": pathlib.Path(rdir).name, "t": np.array(times, float), "snapshot_errors": errs,
         "counts": np.bincount(ctx.types, minlength=ci["K"])}
    for f in SERIES_FIELDS:
        S[f] = np.array([r[f] for r in rows], float)
    S["series"] = [{**r["series"], "t": float(t)} for r, t in zip(rows, times)]
    S["hist"] = M.hist_summary(rdir, ci, tp, start / 1000.0)
    xh = W.xhist(rdir)
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    t_l = float((cfg.get("light") or {}).get("T_L", T_L))
    light = bool(job.get("light", True))          # exp-016: light-off arms
    S["ledger"] = ledger15(rdir, state, xh, light)
    S["light"] = W.light_summary(rdir, tp, start, xh, ci, light, t_l)
    S["final_exc"] = W.final_excitation(rdir, ctx)
    S["config_errors"] = check_config(job["rec"], rdir, t_l) if job.get("rec") else []
    S["lock_arm"] = (cfg.get("kinetic_lock") or {}).get("arm")
    try:
        S["steps_per_sec"] = json.loads((pathlib.Path(rdir) / "progress.json").read_text()).get("steps_per_sec")
        S["engine_median_steps_per_sec"] = Z.engine_sps(rdir)
    except Exception:
        S["steps_per_sec"] = None
    return S


# ============================================================================ statistics
def storage_stat(F9, F0, A9, A0, tp, z_thr, nsc):
    """Δ_s = mean_i ([F9 − F0] − [A9 − A0]) with the AR(1) z and the F2/F5 stores rule (B5)."""
    F9, F0, A9, A0 = (np.asarray(x, float) for x in (F9, F0, A9, A0))
    dd = (F9 - F0) - (A9 - A0)
    r = M.ar1_sample(dd)
    base = float(A0.mean())
    nsc = float(nsc)
    rel = REL_FLOOR * base
    bond_applies = bool(nsc >= BOND_FLOOR_MIN_NSC)
    nl = int(round(tp.last_part / tp.block))
    rl = M.ar1_sample(dd[-nl:])
    D, Dl = r["mean"], rl["mean"]
    items = {
        "1_rel_floor": bool(D >= rel),
        "2_z": bool(r["z"] >= z_thr),
        "3a_last_same_sign": bool(D != 0 and Dl != 0 and np.sign(Dl) == np.sign(D)),
        "3b_last_ge_half": bool(Dl >= LAST_HALF * D),
        "3c_last_rel_floor": bool(Dl >= rel),
        "4a_full_bond_floor": bool(D * nsc >= BOND_FLOOR) if bond_applies else None,
        "4b_last_bond_floor": bool(Dl * nsc >= BOND_FLOOR) if bond_applies else None,
    }
    stores = all(v for k, v in items.items() if v is not None)
    means = {"F9": float(F9.mean()), "F0": float(F0.mean()), "A9": float(A9.mean()), "A0": base}
    r.update({"delta": D, "F9_minus_F0": float((F9 - F0).mean()), "A9_minus_A0": float((A9 - A0).mean()),
              "stock_means": means, "stock_means_in_bonds": {a: v * nsc for a, v in means.items()},
              "base_A0": base, "n_sc_A0": nsc, "rel_floor": rel, "bond_floor_applies": bond_applies,
              "bond_floor_bonds": BOND_FLOOR, "delta_in_bonds": D * nsc, "rel_floor_in_bonds": rel * nsc,
              "pass_bond_floor_descriptive": bool(D * nsc >= BOND_FLOOR), "z_threshold": z_thr, "items": items,
              "last500": {"delta": Dl, "delta_in_bonds": Dl * nsc, "n_blocks": rl["n"], "z_descriptive": rl["z"],
                          "z_uncorrected_descriptive": rl["z_uncorrected"], "ratio_to_full": Dl / D if D else None},
              "min_detectable_delta": MDD_Z * r["se"], "min_detectable_delta_in_bonds": MDD_Z * r["se"] * nsc,
              "blocks_dd": dd.tolist(), "stores": bool(stores)})
    return r


def replicate_stat(F9, F0, A9, A0, tp, nsc, sign1=1.0):
    """F1 / B6: within seed 2; confirms iff same sign as seed 1, ≥ 5 % of the seed-2 A0 stock, and the 10-bond floor
    where the seed-2 n_sc ≥ 500. No z."""
    r = storage_stat(F9, F0, A9, A0, tp, 0.0, nsc)
    r["same_sign"] = bool(r["delta"] != 0 and np.sign(r["delta"]) == np.sign(sign1))
    r["pass_rel_floor"] = bool(r["delta"] >= r["rel_floor"])
    r["pass_bond_floor"] = bool(r["delta"] * nsc >= BOND_FLOOR) if r["bond_floor_applies"] else None
    r["confirms"] = bool(r["same_sign"] and r["pass_rel_floor"] and r["pass_bond_floor"] is not False)
    r.pop("stores", None)
    r["note"] = "replicate: relative floor (+ bond floor where n_sc ≥ 500) and sign; no z; last500 descriptive"
    return r


def s100(series, tp):
    st = Z.s_stat(Z.survival_windows(series, tp, Z.tracking(series)), seed=BOOT_SEED, nboot=N_BOOT)
    st.pop("pass", None)
    return st


def census15(series, kappa0=KAPPA0):
    """B9: at far primary-pair bond instances: §6.3 sum Λ (exp013.census_stat), Λ_eff = min(Λ, κ₀), Λ̂."""
    if not series:
        return {"n_instances": 0}
    lam = np.concatenate([s["lam"][s["far"]] for s in series])
    lmx = np.concatenate([np.asarray(s.get("lam_max", np.zeros(len(s["far"]))))[s["far"]] for s in series])
    if len(lam) == 0:
        return {"n_instances": 0}
    eff = np.minimum(lam, kappa0)
    q = lambda x: [float(v) for v in np.quantile(x, [0.5, 0.9, 0.99])]
    edges = [0.0, 1e-12, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0, np.inf]
    return {"n_instances": int(len(lam)), "sum": M.census_stat(series, kappa0),
            "Lam_sum_mean": float(lam.mean()), "Lam_eff_mean": float(eff.mean()), "Lam_max_mean": float(lmx.mean()),
            "Lam_eff_quantiles_50_90_99": q(eff), "Lam_max_quantiles_50_90_99": q(lmx),
            "Lam_max_hist": np.histogram(lmx, edges)[0].tolist(), "hist_edges": [str(e) for e in edges],
            "P_Lam_gt_k0": float((lam > kappa0).mean()), "P_Lam_eff_ne_max": float((np.abs(eff - lmx) > 1e-12).mean()),
            "mean_removed_by_cap": float((lam - eff).mean()), "mean_eff_minus_max": float((eff - lmx).mean())}


def lam_survival(series, lags, coarse, edges=LAM_EDGES, key="lam"):
    """B8: per lag, per Λ bin: n far primary-pair bonds at start snapshots t (t + lag in the series) and s = those
    whose atom pair is bonded at t + lag (anywhere)."""
    times = np.array([s["t"] for s in series])
    nb = len(edges) - 1
    out = {}
    for lag in lags:
        k = int(round(lag / coarse))
        n, s = np.zeros(nb, np.int64), np.zeros(nb, np.int64)
        for m in range(len(series) - k):
            if abs(times[m + k] - times[m] - lag) > 1e-6:
                raise ValueError(f"snapshot spacing: {times[m]} → {times[m + k]} ≠ {lag}")
            sm = series[m]
            far = np.asarray(sm["far"], bool)
            lv = np.asarray(sm[key], float)[far]
            ks = np.asarray(sm["keys"])[far]
            alive = np.isin(ks, series[m + k]["keys"])
            b = np.digitize(lv, edges[1:-1], right=False)
            n += np.bincount(b, minlength=nb)
            s += np.bincount(b[alive], minlength=nb)
        out[f"{lag:g}"] = [{"lo": edges[q], "hi": edges[q + 1] if math.isfinite(edges[q + 1]) else None,
                            "n": int(n[q]), "s": int(s[q]),
                            "S": float(s[q] / n[q]) if n[q] else None,
                            "se": float(math.sqrt(s[q] / n[q] * (1 - s[q] / n[q]) / n[q])) if n[q] else None}
                           for q in range(nb)]
    return out


def contrast(a, b, base_arr):
    """Descriptive block contrast mean(a − b) with the AR(1) z, relative to |mean base|."""
    d = np.asarray(a, float) - np.asarray(b, float)
    r = M.ar1_sample(d)
    base = float(np.mean(base_arr))
    return {"mean": r["mean"], "rel": r["mean"] / abs(base) if base else None, "base": base, "z": r["z"],
            "z_uncorrected": r["z_uncorrected"], "n_eff": r["n_eff"]}


def organisation15(runs, ci, tp):
    """B10: exp-014 decision versions, standardised to A0's far type fractions; [F9 − A9] / |mean A9| (and [F0 − A0]
    / |mean A0|), effect iff |Δ| ≥ 0.02 and |z| ≥ 3.8. Descriptive."""
    at = {a: M.block_sum(runs[a]["t"], runs[a]["nt_far"], tp) for a in ARMS}
    f0 = at["A0"].sum(0) / at["A0"].sum()
    out = {"f0_A0_type_fractions": f0.tolist()}
    s = {}
    for name, key in (("O1", "ends_ex"), ("O3", "eb_ex")):
        s[name] = {a: M.std_blocks(at[a], M.block_sum(runs[a]["t"], runs[a][key], tp), f0)[0] for a in ARMS}
    s["O2"] = {a: M.block_mean(runs[a]["t"], runs[a]["o2_bw"], tp) for a in ARMS}
    for m in ORG_METRICS:
        out[m] = {"F9_minus_A9": W.org_contrast(s[m]["F9"], s[m]["A9"], s[m]["A9"], ORG_Z),
                  "F0_minus_A0": W.org_contrast(s[m]["F0"], s[m]["A0"], s[m]["A0"], ORG_Z),
                  "means": {a: float(np.mean(s[m][a])) for a in ARMS}}
        for k in ("F9_minus_A9", "F0_minus_A0"):
            out[m][k].pop("blocks", None)
    out["effect_metrics_F9_minus_A9"] = [m for m in ORG_METRICS if out[m]["F9_minus_A9"]["effect"]]
    return out


def control_check(stat, s100_f9):
    """Row 1 (README): the control loses storage under F iff Δ_1034 < 0 with z ≤ −3.5, or F9 S(100) < 0.3 (B12)."""
    lost_delta = bool(stat["delta"] < 0 and stat["z"] <= CONTROL_Z)
    lost_s = bool(s100_f9 is None or s100_f9 < CONTROL_S100_MIN)
    return {"delta": stat["delta"], "z": stat["z"], "S100_F9": s100_f9, "lost_by_delta": lost_delta,
            "lost_by_S100": lost_s, "ok": not (lost_delta or lost_s)}


def pilot_eval(per):
    """README stop rule + F3 (B7). per[c] = {"S100_F9": S or None, "frac_gt_k0": f or None, "frac_source": str}."""
    low = {c: (v["S100_F9"] is None or v["S100_F9"] <= S100_STOP) for c, v in per.items()}
    uninf = {c: (v["frac_gt_k0"] is not None and v["frac_gt_k0"] < UNINFORMATIVE_FRAC) for c, v in per.items()}
    complete = set(per) == set(PILOT)
    stop_rule = bool(complete and all(low.values()))
    uninformative = bool(complete and all(uninf.values()))
    return {"S100_F9": {str(c): per[c]["S100_F9"] for c in per}, "S100_le_stop": {str(c): low[c] for c in per},
            "S100_none": [c for c in per if per[c]["S100_F9"] is None],
            "frac_Lam_gt_k0": {str(c): per[c]["frac_gt_k0"] for c in per},
            "frac_source": {str(c): per[c].get("frac_source") for c in per},
            "frac_below_5pct": {str(c): uninf[c] for c in per}, "complete": complete,
            "stop_rule_met": stop_rule, "uninformative": uninformative, "stop": bool(stop_rule and not uninformative)}


def saturation_flag(storers, sat=None):
    """B11: every storer's start-state partner saturation below the median of the six."""
    sat = sat or {c: README_TABLE[c][3] for c in SELF_CAT}
    med = float(np.median([sat[c] for c in SELF_CAT]))
    less = {c: bool(sat[c] < med) for c in storers}
    return {"median": med, "storers_less_saturated": less,
            "flag": bool(storers and all(less.values())),
            "record": "saturation, not catalysis, limits" if storers and all(less.values()) else None}


def decide(check_ok, pilot, stores1, reps):
    """Rows in order (README + A1). stores1 / reps over SELF_CAT; reps[c] = replicate dict or None (missing)."""
    if not check_ok:
        return {"row": 1, "action": ACTIONS[1]}
    if pilot and pilot.get("stop"):
        return {"row": 2, "action": ACTIONS[2]}
    conf, missing = {}, []
    for c in SELF_CAT:
        if not stores1.get(c):
            conf[c] = False
        elif reps.get(c) is None:
            conf[c] = None
            missing.append(c)
        else:
            conf[c] = bool(reps[c]["confirms"])

    def row_of(n):
        return 3 if n >= ROW3_MIN else (4 if n >= 1 else 5)
    flags = {"pilot_uninformative": bool(pilot and pilot.get("uninformative"))}
    if missing:
        n_if = sum(1 for c in SELF_CAT if conf[c] in (True, None))
        st = [c for c in SELF_CAT if conf[c] in (True, None)]
        prov = {"row": row_of(n_if), "action": ACTIONS[row_of(n_if)], "storing": st}
        if row_of(n_if) == 4:
            prov["saturation"] = saturation_flag(st)
        return {"row": None, "why": f"seed-2 replicates missing for {missing}", "seed2_needed": missing,
                "provisional_if_all_confirm": prov, "seed1_storing": [c for c in SELF_CAT if stores1.get(c)], **flags}
    st = [c for c in SELF_CAT if conf[c]]
    d = {"row": row_of(len(st)), "n_storing": len(st), "storing": st, **flags,
         "seed1_storing": [c for c in SELF_CAT if stores1.get(c)],
         "replicate_failed": [c for c in SELF_CAT if stores1.get(c) and not conf[c]]}
    d["action"] = ACTIONS[d["row"]]
    if d["row"] == 4:
        d["saturation"] = saturation_flag(st)
    return d


# ============================================================================ per chemistry
def arm_block_stock(runs, ci, tp, p=0):
    return {a: M.block_mean(runs[a]["t"], M.stock_snap(runs[a], p, ci), tp) for a in runs}


def analyse_chem(chem, ci, runs, tp, z_s=Z_STORE, lags=SURV_LAGS, light=True):
    """light=False (exp-016): no dilute excited-fraction check (it tests the light law) and no light line."""
    out = {"chem": chem, "pairs": [list(p) for p in ci["pairs"]], "primary": list(ci["pairs"][0]),
           "scarce": ci["scarce"], "self_catalysed": chem in SELF_CAT, "z_store_threshold": z_s,
           "spec_labels": DEFINITIONS["spec_labels"]}
    sc = ci["scarce"][0]
    pair_res = []
    for p in range(len(ci["pairs"])):
        scp = ci["scarce"][p]
        nsc = M.mean_count(runs["A0"], "nt_far", scp, tp)
        b = arm_block_stock(runs, ci, tp, p)
        r = storage_stat(b["F9"], b["F0"], b["A9"], b["A0"], tp, z_s, nsc)
        r.update(pair=list(ci["pairs"][p]), scarce_type=scp, role="primary" if p == 0 else "secondary (descriptive)",
                 far_pair_bonds_mean={a: float(np.asarray(runs[a]["pair_far"], float)[M.bmask(runs[a], tp), p].mean())
                                      for a in ARMS},
                 far_scarce_atoms_mean={a: M.mean_count(runs[a], "nt_far", scp, tp) for a in ARMS},
                 blocks={a: b[a].tolist() for a in ARMS})
        pair_res.append(r)
    out["storage"], out["secondary"], out["stores"] = pair_res[0], pair_res[1:], pair_res[0]["stores"]
    out["ar1_flags"] = M.ar1_flags(pair_res[0])
    # persistence, census, channels, stratification
    out["S100"] = {a: s100(runs[a]["series"], tp) for a in ARMS}
    out["census"] = {a: census15(runs[a]["series"]) for a in ARMS}
    out["survival_by_lambda"] = {a: lam_survival(runs[a]["series"], lags, tp.coarse) for a in ARMS}
    out["survival_by_lambda_note"] = "F9 against A9 is the README table; bins by §6.3 sum Λ at t (B8)"
    out["channels"] = {}
    for a in ARMS:
        hs = runs[a].get("hist")
        if hs:
            c = M.coupled_stat(hs["units"][0], seed=BOOT_SEED)
            c["births"] = c.get("coupled_forms", 0) + c.get("plain_forms", 0) + c.get("swap_gained", 0)
            c["losses"] = c.get("coupled_breaks", 0) + c.get("plain_breaks", 0) + c.get("swap_lost", 0)
            c["far_coupled_forms_whole_run"] = hs["far_cf_total"][0]
            out["channels"][a] = c
    # row 1 inputs
    out["ledger"] = {a: runs[a]["ledger"] for a in ARMS}
    out["ledger_ok"] = all(runs[a]["ledger"]["ok"] for a in ARMS)
    out["config_errors"] = {a: runs[a].get("config_errors") for a in ARMS if runs[a].get("config_errors")}
    out["config_ok"] = not out["config_errors"]
    out["snapshot_errors"] = {a: runs[a]["snapshot_errors"] for a in ARMS if runs[a]["snapshot_errors"]}
    Es = ci["Estar"]
    if light:
        out["dilute_check_F0"] = (W.dilute_check(runs["F0"]["final_exc"], Es, T_L) if runs["F0"].get("final_exc")
                                  else None)
        out["dilute_ok"] = bool(out["dilute_check_F0"] is not None and not out["dilute_check_F0"]["fail"])
    else:
        out["dilute_check_F0"], out["dilute_ok"] = None, True
        out["dilute_note"] = "light off: no dilute excited-fraction check (it tests the light law)"
    out["check_ok"] = bool(out["ledger_ok"] and out["config_ok"] and not out["snapshot_errors"] and out["dilute_ok"])
    # descriptive
    d = {}
    if light:
        d["dilute_check_descriptive"] = {a: W.dilute_check(runs[a]["final_exc"], Es, T_L) for a in ("F9", "A9", "A0")
                                         if runs[a].get("final_exc")}
    nsc0 = pair_res[0]["n_sc_A0"]
    fb = {a: M.block_mean(runs[a]["t"], runs[a]["bonds_far_all"], tp) for a in ARMS}
    bs = arm_block_stock(runs, ci, tp, 0)
    d["F_slowdown_F0_minus_A0"] = {
        "far_bonds_all_pairs": contrast(fb["F0"], fb["A0"], fb["A0"]),
        "primary_stock_per_atom": contrast(bs["F0"], bs["A0"], bs["A0"]),
        "primary_stock_in_bonds": float((bs["F0"] - bs["A0"]).mean() * nsc0),
        "far_bonds_all_pairs_means": {a: float(fb[a].mean()) for a in ARMS}}
    d["F9_minus_A9"] = {"far_bonds_all_pairs": contrast(fb["F9"], fb["A9"], fb["A9"]),
                        "primary_stock_per_atom": contrast(bs["F9"], bs["A9"], bs["A9"]),
                        "primary_stock_in_bonds": float((bs["F9"] - bs["A9"]).mean() * nsc0)}
    d["far_scarce_atoms"] = pair_res[0]["far_scarce_atoms_mean"]
    d["far_primary_bonds"] = pair_res[0]["far_pair_bonds_mean"]
    sel_types = sorted(set(ci["pairs"][0]))
    d["valence_saturation_far_late"] = {
        a: {str(t): float(runs[a]["sat_far"][M.bmask(runs[a], tp), t].sum()
                          / max(runs[a]["nt_far"][M.bmask(runs[a], tp), t].sum(), 1)) for t in sel_types}
        for a in ARMS}
    d["excited_fraction_far_late"] = {"p_star": W.pstar(Es, T_L).tolist()} if light else {}
    for a in ARMS:
        hs = runs[a].get("hist")
        if hs:
            d["excited_fraction_far_late"][a] = {str(t): float(hs["exc"]["far_late"][t]) for t in range(ci["K"])}
    d["light"] = {a: {"Q_light": {w: runs[a]["light"][w]["Q_light"] for w in ("late", "whole")},
                      "sigma_env_split": {w: runs[a]["light"][w]["sigma_env_split"] for w in ("late", "whole")},
                      "x_far_late": runs[a]["light"].get("x_far_late")} for a in ARMS} if light else {
        a: {"x_far_late": runs[a]["light"].get("x_far_late")} for a in ARMS}
    d["organisation"] = organisation15(runs, ci, tp)
    d["steps_per_sec"] = {a: runs[a].get("steps_per_sec") for a in ARMS}
    d["lock_arm_in_config"] = {a: runs[a].get("lock_arm") for a in ARMS}
    out["descriptive"] = d
    return out


def chem_summary(pc):
    st = pc["storage"]
    return {"pair": pc["primary"], "scarce_type": pc["scarce"][0], "self_catalysed": pc["self_catalysed"],
            "stores_seed1": pc["stores"], "delta": st["delta"], "delta_in_bonds": st["delta_in_bonds"], "z": st["z"],
            "z_uncorrected": st["z_uncorrected"], "rho_hat": st["rho_hat"], "n_eff": st["n_eff"],
            "items": st["items"], "rel_floor": st["rel_floor"], "n_sc_A0": st["n_sc_A0"],
            "bond_floor_applies": st["bond_floor_applies"], "last500_delta_in_bonds": st["last500"]["delta_in_bonds"],
            "F9_minus_F0": st["F9_minus_F0"], "A9_minus_A0": st["A9_minus_A0"],
            "far_primary_bonds": st["far_pair_bonds_mean"], "far_scarce_atoms": st["far_scarce_atoms_mean"],
            "S100": {a: pc["S100"][a].get("S") for a in ARMS},
            "census_means": {a: {k: pc["census"][a].get(k) for k in ("Lam_sum_mean", "Lam_eff_mean", "Lam_max_mean",
                                                                      "P_Lam_gt_k0", "n_instances")} for a in ARMS},
            "F0_minus_A0_far_bonds": pc["descriptive"]["F_slowdown_F0_minus_A0"]["far_bonds_all_pairs"]["mean"],
            "check_ok": pc["check_ok"], "replicate": pc.get("replicate_summary")}


# ============================================================================ analyze
def chem_jobs(chem, root, seed=1, tp=TP_MAIN, arms=ARMS, census=True):
    ci = ci15(chem)
    jobs = []
    for arm in arms:
        r = arm_run(arm, chem, seed)
        jobs.append({"rdir": str(pathlib.Path(root) / r["id"]), "state": r["state"], "ci": ci, "tp": tp,
                     "start_step": START_STEP, "census": census, "arm": arm, "chem": chem, "seed": seed,
                     "rec": {k: r[k] for k in ("arm", "chem", "seed", "state", "light", "src13", "start_step",
                                               "lock")}})
    return ci, jobs


def load_chems(chems, root, jobs_n, seed=1, tp=TP_MAIN, partial=False, T=None):
    """Summaries of the done arms. partial=False: a chemistry needs all four arms (else listed as missing);
    partial=True (pilot): every done arm is summarised. T: the tool module (is_done, arm_run, chem_jobs,
    summarise_run; default this one, imported by name so that worker processes can unpickle the function)."""
    if T is None:
        import exp015 as T
    root = pathlib.Path(root)
    have, missing, todo, cis = {}, {}, [], {}
    for c in chems:
        done = [a for a in ARMS if T.is_done(T.arm_run(a, c, seed), root)]
        miss = [T.arm_run(a, c, seed)["id"] for a in ARMS if a not in done]
        if miss:
            missing[c] = miss
            if not partial:
                continue
        if not done:
            continue
        cis[c], js = T.chem_jobs(c, root, seed, tp, arms=done)
        todo += js
    res = {}
    if todo:
        pool = None
        if jobs_n > 1:
            try:
                pool = cf.ProcessPoolExecutor(max_workers=min(jobs_n, len(todo)))
            except (OSError, PermissionError) as e:
                print(f"process pool unavailable ({e}); summarising serially", flush=True)
        if pool is not None:
            with pool as ex:
                for j, s in zip(todo, ex.map(T.summarise_run, todo)):
                    res[(j["chem"], j["arm"])] = s
        else:
            for j in todo:
                res[(j["chem"], j["arm"])] = T.summarise_run(j)
    for c in cis:
        have[c] = (cis[c], {a: res[(c, a)] for a in ARMS if (c, a) in res})
    return have, missing


def smoke_flags(root=None):
    s = smoke_doc(root)
    if s is None:
        return {"present": False, "pass": False}
    try:
        return {"present": True, "fa_identity_ok": bool(s["fa_identity"]["pass"]),
                "f_light_ledger_ok": bool(s["light"]["ok"]), "determinism_ok": bool(s["determinism"]["ok"]),
                "reuse_reproduces_exp014": bool(s["reuse"]["identical"]), "pass": bool(s["pass"]),
                "fa_identity_cases": {k: v.get("case") for k, v in s["fa_identity"]["chems"].items()}}
    except Exception as e:
        return {"present": True, "error": repr(e), "pass": False}


def replicates(chems, root, jobs, tp, seeds1, T=None):
    out = {}
    have, missing = load_chems(chems, root, jobs, seed=2, tp=tp, T=T)
    for c, (ci, runs) in have.items():
        b = arm_block_stock(runs, ci, tp, 0)
        nsc = M.mean_count(runs["A0"], "nt_far", ci["scarce"][0], tp)
        r = replicate_stat(b["F9"], b["F0"], b["A9"], b["A0"], tp, nsc, seeds1.get(c, 1.0))
        r["ledger_ok"] = all(runs[a]["ledger"]["ok"] for a in ARMS)
        r["config_errors"] = {a: runs[a]["config_errors"] for a in ARMS if runs[a]["config_errors"]}
        r["S100"] = {a: s100(runs[a]["series"], tp).get("S") for a in ARMS}
        out[c] = r
    return out, missing


def pilot_inputs(per_runs, tp):
    """B7 inputs per pilot chemistry from whatever arms are summarised."""
    pin = {}
    for c, (ci, runs) in per_runs.items():
        sF = s100(runs["F9"]["series"], tp).get("S") if "F9" in runs else None
        if "A9" in runs:
            fr, src = census15(runs["A9"]["series"]).get("P_Lam_gt_k0"), "A9"
        elif "F9" in runs:
            fr, src = census15(runs["F9"]["series"]).get("P_Lam_gt_k0"), "F9 (proxy: A9 absent, B7)"
        else:
            fr, src = None, None
        pin[c] = {"S100_F9": sF, "frac_gt_k0": fr, "frac_source": src}
    return pin


def cmd_analyze(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    doc = {"id": "exp-015", "analysis_git_commit": X.git_commit(), "created": X.now_iso(), "definitions": DEFINITIONS,
           "constants": {k: globals()[k] for k in ("REL_FLOOR", "BOND_FLOOR", "BOND_FLOOR_MIN_NSC", "Z_STORE",
                                                   "LAST_HALF", "S100_STOP", "UNINFORMATIVE_FRAC", "CONTROL_Z",
                                                   "CONTROL_S100_MIN", "CLOSURE_TOL", "LIGHT_TOL", "ORG_Z",
                                                   "ORG_DELTA", "N_BOOT", "BOOT_SEED", "KAPPA0")}
           | {"LAM_EDGES": [str(e) for e in LAM_EDGES], "SURV_LAGS": SURV_LAGS, "time_plan": dataclasses.asdict(tp)},
           "a_reuse": {"on": reuse_default(), "exp014_commits": EXP014_COMMITS}}
    have, missing = load_chems(CHEMS, root, jobs, tp=tp)
    doc["missing"] = {str(c): v for c, v in missing.items()}
    per = {c: analyse_chem(c, ci, runs, tp) for c, (ci, runs) in have.items()}
    sm = smoke_flags()
    ctl = None
    if CONTROL in per:
        ctl = control_check(per[CONTROL]["storage"], per[CONTROL]["S100"]["F9"].get("S"))
    check_ok = bool(per and all(per[c]["check_ok"] for c in per) and sm.get("pass") is True
                    and (ctl is None or ctl["ok"]))
    doc["row1_checks"] = {"smoke": sm, "control_1034": ctl, "per_chemistry": {str(c): {
        "ledger_ok": per[c]["ledger_ok"], "config_ok": per[c]["config_ok"], "snapshot_ok": not per[c]["snapshot_errors"],
        "dilute_F0_ok": per[c]["dilute_ok"], "dilute_F0_failing_types": (per[c]["dilute_check_F0"] or {}).get(
            "failing_types")} for c in per}, "pass": check_ok}
    pin = pilot_inputs({c: have[c] for c in PILOT if c in have}, tp)
    pilot = pilot_eval(pin) if pin else None
    doc["pilot_rule"] = pilot
    stores1 = {c: per[c]["stores"] for c in per if c in SELF_CAT}
    storing1 = [c for c in SELF_CAT if stores1.get(c)]
    reps, rmiss = replicates(storing1, root, jobs, tp, {c: 1.0 for c in storing1}) if storing1 else ({}, {})
    for c in reps:
        per[c]["replicate"] = reps[c]
        per[c]["replicate_summary"] = {k: reps[c][k] for k in ("delta", "delta_in_bonds", "same_sign",
                                                               "pass_rel_floor", "pass_bond_floor", "confirms",
                                                               "ledger_ok", "S100")}
    rep_ok = all(r["ledger_ok"] and not r["config_errors"] for r in reps.values())
    doc["seed2"] = {"needed": storing1, "done": sorted(reps), "missing": {str(c): v for c, v in rmiss.items()},
                    "checks_ok": rep_ok}
    doc["per_chemistry"] = {str(c): per[c] for c in per}
    doc["summary"] = {str(c): chem_summary(per[c]) for c in per}
    doc["survival_by_lambda_F9_vs_A9"] = {str(c): {a: per[c]["survival_by_lambda"][a] for a in ("F9", "A9")}
                                          for c in per}
    if missing:
        doc["decision"] = {"row": None, "why": f"incomplete: missing {sorted(missing)}",
                           "row1_would_fail": not check_ok}
    else:
        doc["decision"] = decide(check_ok and rep_ok, pilot, stores1, {c: reps.get(c) for c in SELF_CAT})
    doc["seconds"] = round(time.time() - t0, 1)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    try:
        plots(per, out_dir / "media", tp)
    except Exception as e:
        print(f"plots failed: {e}")
    print(json.dumps(M.strip({k: doc.get(k) for k in ("decision", "row1_checks", "pilot_rule", "seed2", "summary",
                                                      "missing")}), indent=1, default=float)[:8000])
    return doc


def cmd_analyze_pilot(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    have, missing = load_chems(PILOT, root, jobs, tp=tp, partial=True)
    doc = {"id": "exp-015", "analysis": "pilot (README 'Pilot and stopping rule', A1 F3, F8)", "created": X.now_iso(),
           "analysis_git_commit": X.git_commit(), "missing_arms": {str(c): v for c, v in missing.items()},
           "definitions": DEFINITIONS, "per_chemistry": {}}
    for c, (ci, runs) in have.items():
        arms = [a for a in ARMS if a in runs]
        sc = ci["scarce"][0]
        e = {"primary_pair": list(ci["pairs"][0]), "scarce_type": sc, "arms": arms,
             "ledger": {a: runs[a]["ledger"] for a in arms}, "ledger_ok": all(runs[a]["ledger"]["ok"] for a in arms),
             "config_errors": {a: runs[a]["config_errors"] for a in arms if runs[a]["config_errors"]},
             "S100": {a: s100(runs[a]["series"], tp) for a in arms},
             "census": {a: census15(runs[a]["series"]) for a in arms},
             "far_scarce_atoms": {a: M.mean_count(runs[a], "nt_far", sc, tp) for a in arms},
             "far_primary_bonds": {a: float(np.asarray(runs[a]["pair_far"], float)[M.bmask(runs[a], tp), 0].mean())
                                   for a in arms},
             "steps_per_sec": {a: runs[a].get("steps_per_sec") for a in arms}}
        if "F0" in runs:
            e["dilute_check_F0"] = W.dilute_check(runs["F0"]["final_exc"], ci["Estar"], T_L)
        b = arm_block_stock(runs, ci, tp, 0)
        if all(a in runs for a in ARMS):
            nsc = M.mean_count(runs["A0"], "nt_far", sc, tp)
            r = storage_stat(b["F9"], b["F0"], b["A9"], b["A0"], tp, Z_STORE, nsc)
            e["power"] = {"source": "AR(1) SE of [F9 − F0] − [A9 − A0] (Δ itself not reported)", "se": r["se"],
                          "se_uncorrected": r["se_uncorrected"], "rho_hat": r["rho_hat"], "n_eff": r["n_eff"],
                          "min_detectable_delta_z3.5": MDD_Z * r["se"], "n_sc": nsc,
                          "min_detectable_delta_in_bonds": MDD_Z * r["se"] * nsc, "rel_floor": r["rel_floor"],
                          "bond_floor_applies": r["bond_floor_applies"]}
        elif all(a in runs for a in F_ARMS):
            rf = M.ar1_sample(b["F9"] - b["F0"])
            nsc = M.mean_count(runs["F0"], "nt_far", sc, tp)
            e["power"] = {"source": "√2 × AR(1) SE of [F9 − F0] (A arms absent; approximation, B7)",
                          "se": math.sqrt(2) * rf["se"], "se_F9_minus_F0": rf["se"], "rho_hat": rf["rho_hat"],
                          "n_eff": rf["n_eff"], "min_detectable_delta_z3.5": MDD_Z * math.sqrt(2) * rf["se"],
                          "n_sc_F0": nsc, "min_detectable_delta_in_bonds": MDD_Z * math.sqrt(2) * rf["se"] * nsc}
        doc["per_chemistry"][str(c)] = e
    pin = pilot_inputs(have, tp)
    doc["stop_rule"] = pilot_eval(pin) if pin else None
    pr = doc["stop_rule"] or {}
    incomplete = any(i.endswith(("-F9", "-F0")) for v in missing.values() for i in v) or not pr.get("complete")
    doc["ledgers_ok"] = all(v["ledger_ok"] and not v["config_errors"] for v in doc["per_chemistry"].values())
    doc["verdict"] = ("incomplete pilot" if incomplete else
                      "CHECK FAILS: a ledger or config check failed; debug before anything else" if not doc["ledgers_ok"]
                      else "UNINFORMATIVE (F3): A9 P(Λ > κ₀) < 5 % in both; not a falsification" if pr.get("uninformative")
                      else "STOP (row 2): F9 S(100) ≤ 0.15 in both; mechanism falsified" if pr.get("stop")
                      else "continue: run the main set unchanged")
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    print(json.dumps(M.strip({k: doc[k] for k in ("verdict", "stop_rule", "ledgers_ok", "missing_arms")}), indent=1,
                     default=float))
    for c, e in doc["per_chemistry"].items():
        print(c, "S100", {a: v.get("S") for a, v in e["S100"].items()}, "P(Λ>κ0)",
              {a: v.get("P_Lam_gt_k0") for a, v in e["census"].items()}, "MDD bonds",
              (e.get("power") or {}).get("min_detectable_delta_in_bonds"))
    return doc


def plots(per, media, tp):
    if not per:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    col = {"F9": "tab:blue", "F0": "tab:cyan", "A9": "tab:red", "A0": "tab:orange"}
    cs = sorted(per)
    nc = max(1, (len(cs) + 1) // 2)
    fig, axs = plt.subplots(2, nc, figsize=(4.2 * nc, 7), squeeze=False)
    xs = [tp.late[0] + tp.block * (i + 0.5) for i in range(tp.nblocks())]
    for ax, c in zip(axs.flat, cs):
        s = per[c]["storage"]
        for a in ARMS:
            ax.plot(xs, s["blocks"][a], marker=".", color=col[a], lw=1, label=a)
        ax.set_title(f"c{c} far stock; Δ {s['delta_in_bonds']:.1f} bonds, z {s['z']:.1f}", fontsize=8)
        ax.set_xlabel("τ past the start", fontsize=8)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(media / "stock_blocks.png", dpi=110)
    plt.close(fig)
    fig, axs = plt.subplots(2, nc, figsize=(4.2 * nc, 7), squeeze=False)
    for ax, c in zip(axs.flat, cs):
        for a, ls in (("F9", "-"), ("A9", "--")):
            for lag, mk in zip(per[c]["survival_by_lambda"][a], ("o", "s")):
                rows = per[c]["survival_by_lambda"][a][lag]
                x = [0.5 * (r["lo"] + (12.0 if r["hi"] is None else r["hi"])) for r in rows if r["n"] >= 10]
                y = [r["S"] for r in rows if r["n"] >= 10]
                ax.plot(x, y, ls, marker=mk, color=col[a], ms=3, lw=1, label=f"{a} {lag} τ")
        ax.axvline(KAPPA0, color="0.6", lw=0.8)
        ax.set_title(f"c{c}: survival by §6.3 Λ (bins with n ≥ 10)", fontsize=8)
        ax.set_xlabel("Λ at t", fontsize=8)
        ax.set_ylim(0, 1.02)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(media / "survival_by_lambda.png", dpi=110)
    plt.close(fig)


# ============================================================================ smoke (GPU)
def run_batch(specs, out, steps, hist_every=SMOKE_HIST_EVERY, snap_every=SMOKE_SNAP_EVERY, cmd=None):
    """Concurrent engine runs: specs = [(record, run id)] (at most MAX_JOBS); returns wall seconds. cmd: the tool's
    engine_cmd (default this one's)."""
    assert len(specs) <= MAX_JOBS
    cmd = cmd or engine_cmd
    t0 = time.time()
    procs = []
    for r, rid in specs:
        shutil.rmtree(out / rid, ignore_errors=True)
        lf = open(out / f"{rid}.log", "w")
        procs.append((rid, subprocess.Popen(cmd(r, out=out, run_id_=rid, steps=steps, hist_every=hist_every,
                                                snap_every=snap_every), stdout=lf, stderr=subprocess.STDOUT), lf))
    for rid, p, lf in procs:
        p.wait()
        lf.close()
        if p.returncode:
            raise SystemExit(f"engine failed ({rid}), see {out / (rid + '.log')}")
    return time.time() - t0


def snap_bytes(rdir, step):
    sd = pathlib.Path(rdir) / "snapshots"
    return (sd / f"pos_{step}.f32").read_bytes(), (sd / f"bonds_{step}.i32").read_bytes()


def first_divergence(dir_a, dir_f, steps):
    """B4: the first step whose pos or bonds snapshot differs between the two runs (None if none)."""
    for s in steps:
        pa, ba = snap_bytes(dir_a, s)
        pf, bf = snap_bytes(dir_f, s)
        if pa != pf or ba != bf:
            return {"step": int(s), "pos_differs": pa != pf, "bonds_differ": ba != bf}
    return None


def bond_keys(bonds):
    N = len(bonds)
    ii, kk = np.nonzero(bonds >= 0)
    jj = bonds[ii, kk].astype(np.int64)
    m = ii < jj
    return set((ii[m].astype(np.int64) * N + jj[m]).tolist())


def components(i, j):
    """Connected components (over shared atoms) of the pairs (i[k], j[k]): a list of pair-index lists."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in zip(i, j):
        ra, rb = find(int(a)), find(int(b))
        if ra != rb:
            parent[ra] = rb
    comp = {}
    for k, a in enumerate(i):
        comp.setdefault(find(int(a)), []).append(k)
    return list(comp.values())


def attribute_divergence(pos, bonds_a, bonds_f, types, lam, L, kappa0=KAPPA0):
    """B4: the atom pairs whose bond differs between the arms at the divergence step, with §6.3 Λ at their canonical
    midpoints (exp013.lam_at arithmetic, f32 positions). Within one step a difference can only start at an attempt
    whose Λ_eff ≠ Λ (Λ > κ₀; a Swap through one of its two pairs) and spread through shared atoms (valence, bond
    state), so every connected component (shared atoms) of differing pairs must contain a pair with Λ > κ₀:
    attributable iff it does."""
    N = len(types)
    ka, kf = bond_keys(bonds_a), bond_keys(bonds_f)
    diff = sorted(ka ^ kf)
    if not diff:
        return {"n_differing_pairs": 0, "attributable": False}
    k = np.array(diff, np.int64)
    i, j = k // N, k % N
    mid = Z.midpoints(pos, i, j, L)
    n, Lam, Lmax = lam_at15(mid, i, j, pos, types, lam, L)
    pairs = [{"i": int(a), "j": int(b), "types": [int(types[a]), int(types[b])], "in_A": int(x) in ka,
              "in_F": int(x) in kf, "Lam": float(l), "Lam_max": float(lx), "n_catalysts": int(c)}
             for a, b, x, l, lx, c in zip(i, j, k, Lam, Lmax, n)]
    comps = components(i, j)
    catt = [bool((Lam[c] > kappa0).any()) for c in comps]
    return {"n_differing_pairs": len(diff), "pairs": pairs[:50], "max_Lam": float(Lam.max()),
            "margin_over_kappa0": float(Lam.max() - kappa0), "n_pairs_Lam_gt_k0": int((Lam > kappa0).sum()),
            "n_components": len(comps), "component_sizes": sorted(len(c) for c in comps),
            "components_with_Lam_gt_k0": int(sum(catt)), "attributable": bool(all(catt))}


def config_core(cfg):
    """Config fields that must agree between the F and A twins (everything physical but the arm and the labels)."""
    kl = dict(cfg.get("kinetic_lock") or {})
    kl.pop("arm", None)
    kl.pop("kappa0_cap", None)
    keep = ("N", "L", "dt", "physics", "vents", "chemistry", "type_counts", "run_seed", "start_step", "excitation",
            "light", "law_light", "law_excitation", "law_kinetic_lock", "rxn_hist")
    return {**{k: cfg.get(k) for k in keep}, "kinetic_lock": kl}


def nocap_export(chem, out, src=None):
    """B4 control (smoke only): the F0 export with κ₀ = NOCAP_KAPPA0 (physics and physics_overrides). In the engine
    κ₀ is only the arm-F cap (sim.rs: 0 unless arm F), so the cap can never bind and F must equal A bit for bit."""
    src, d = pathlib.Path(src or export_dir("F0", chem)), out / "exports" / f"F0-nocap-c{chem}"
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(src, d)
    m = json.loads((d / "meta.json").read_text())
    m["physics"] = {**m["physics"], "kappa0": NOCAP_KAPPA0}
    m["physics_overrides"] = {**(m.get("physics_overrides") or {}), "kappa0": NOCAP_KAPPA0}
    m["condition"] = f"smoke control: F0 with κ₀ = {NOCAP_KAPPA0:g} (cap never binds)"
    (d / "meta.json").write_text(json.dumps(m, indent=1))
    return d


def fa_identity(out, chem, recs=None, cmd=None):
    """B4 for one chemistry: F0 vs A0 at G1 = 0, STEP_N steps with a snapshot every step; and the no-cap control.
    recs = (A0 record, F0 record) and cmd = engine_cmd (exp-016: its light-off records and its own command)."""
    ra, rf = recs or (arm_run("A0", chem, 1, reuse=False), arm_run("F0", chem, 1, reuse=False))
    rn = {**rf, "state": str(nocap_export(chem, out, rf["state"]))}
    ida, idf, idn = f"step-A0-c{chem}", f"step-F0-c{chem}", f"step-F0nocap-c{chem}"
    run_batch([(ra, ida), (rf, idf), (rn, idn)], out, STEP_N, hist_every=STEP_N, snap_every=1, cmd=cmd)
    steps = [START_STEP + k for k in range(STEP_N + 1)]
    ca = json.loads((out / ida / "config.json").read_text())
    cfx = json.loads((out / idf / "config.json").read_text())
    cn = json.loads((out / idn / "config.json").read_text())
    res = {"chem": chem, "steps": STEP_N, "config_core_equal": config_core(ca) == config_core(cfx),
           "arms": [(ca.get("kinetic_lock") or {}).get("arm"), (cfx.get("kinetic_lock") or {}).get("arm")],
           "kappa0_cap": [(ca.get("kinetic_lock") or {}).get("kappa0_cap"),
                          (cfx.get("kinetic_lock") or {}).get("kappa0_cap")]}
    res["config_ok"] = bool(res["config_core_equal"] and res["arms"] == ["A", "F"]
                            and res["kappa0_cap"] == [None, KAPPA0])
    dn = first_divergence(out / ida, out / idn, steps)
    hn, ha0 = Z.final_hashes(out / idn), Z.final_hashes(out / ida)
    res["nocap_control"] = {
        "kappa0_cap": (cn.get("kinetic_lock") or {}).get("kappa0_cap"), "arm": (cn.get("kinetic_lock") or {}).get("arm"),
        "first_divergence": dn, "final_identical": {x: ha0[x] == hn[x] for x in ("pos", "bonds", "e", "totals",
                                                                                 "x_totals")}}
    res["nocap_control"]["pass"] = bool(dn is None and all(res["nocap_control"]["final_identical"].values())
                                        and res["nocap_control"]["arm"] == "F"
                                        and res["nocap_control"]["kappa0_cap"] == NOCAP_KAPPA0)
    dv = first_divergence(out / ida, out / idf, steps)
    res["first_divergence"] = dv
    if dv is None:
        ha, hf = Z.final_hashes(out / ida), Z.final_hashes(out / idf)
        same = all(ha[k] == hf[k] for k in ("pos", "bonds", "e", "totals", "x_totals"))
        res.update(case="a: bit-identical over the whole window (no capped Λ changed a reaction)", final_identical=same,
                   **{"pass": bool(same and res["config_ok"] and res["nocap_control"]["pass"])})
        return res
    d = dv["step"]
    ctx = Z.RunCtx(out / ida)
    pos, ba = ctx.load(d)
    _, bf = Z.RunCtx(out / idf).load(d)
    att = attribute_divergence(pos, ba, bf, ctx.types, ctx.lam, ctx.L)
    res["attribution"] = att
    k = d - START_STEP - 1
    if k >= 1:
        pa, pf = f"prefix-A0-c{chem}", f"prefix-F0-c{chem}"
        run_batch([(ra, pa), (rf, pf)], out, k, hist_every=k, snap_every=0, cmd=cmd)
        ha, hf = Z.final_hashes(out / pa), Z.final_hashes(out / pf)
        pre = {x: ha[x] == hf[x] for x in ("pos", "bonds", "e", "totals", "x_totals")}
        shutil.rmtree(out / pa, ignore_errors=True)
        shutil.rmtree(out / pf, ignore_errors=True)
    else:
        pre = {"start_state": True}
    res["prefix_steps"] = k
    res["prefix_identical"] = pre
    res["pos_at_divergence_identical"] = not dv["pos_differs"]
    res["case"] = (f"b: identical for {k} steps; diverges at step {d - START_STEP}: {att.get('n_differing_pairs')} "
                   f"differing pairs in {att.get('n_components')} shared-atom components, each with a pair at Λ > κ₀ "
                   f"(max Λ {att.get('max_Lam', float('nan')):.3f})" if att.get("attributable") else
                   f"FAIL: diverges at step {d - START_STEP} with a component of differing pairs without Λ > κ₀")
    res["pass"] = bool(res["config_ok"] and all(pre.values()) and res["pos_at_divergence_identical"]
                       and att.get("attributable") and res["nocap_control"]["pass"])
    return res


def cmd_smoke():
    """A1 F4 (A reuse), F6 (F/A identity at G1 = 0), the F light ledger (F9, F0), determinism, the analysis pipeline
    and throughput, on 1007 (20 τ) and SMOKE_STEP_CHEMS (STEP_N steps). Writes runs/exp-015-smoke/smoke.json."""
    out = SMOKE_DIR
    out.mkdir(parents=True, exist_ok=True)
    chem, steps = SMOKE_CHEM, tstep(SMOKE_TAU)
    for c in set((chem,) + SMOKE_STEP_CHEMS):
        for a in ARMS:
            if not (export_dir(a, c) / "meta.json").exists():
                raise SystemExit("exports missing: run `build` first")
    ref = {a: RUNS / f"exp-014-c{chem}-{ARM_L14[a]}" for a in A_ARMS}
    for p in ref.values():
        if not (p / "ledger.csv").exists():
            raise SystemExit(f"missing exp-014 evidence {p}")
    ci = ci15(chem)
    rep = {"chem": chem, "steps": steps, "tau": SMOKE_TAU, "git_commit": X.git_commit(),
           "engine_binary_mtime": time.ctime(BIN.stat().st_mtime), "checks": {}}
    ck = rep["checks"]
    rec = lambda arm, seed=1: {**arm_run(arm, chem, seed, reuse=False), "start_step": START_STEP}
    # batch 1: A9, A0 (F4 reuse) and F9, F0 (light ledger, pipeline, throughput), 4 concurrent
    batch = [(rec("A9"), "A9"), (rec("A0"), "A0"), (rec("F9"), "F9"), (rec("F0"), "F0")]
    wall = run_batch(batch, out, steps)
    st = [START_STEP + 1000 * k for k in range(SMOKE_TAU + 1)]
    reuse = {"exp014_commits": EXP014_COMMITS, "F_commit": X.git_commit()}
    for a in A_ARMS:
        lc = W.compare_csv(out / a / "ledger.csv", ref[a] / "ledger.csv", st)
        mc = W.compare_csv(out / a / "metrics.csv", ref[a] / "metrics.csv", st)
        reuse[a] = {"vs": str(ref[a]), "ledger_rows": lc, "metrics_rows": mc,
                    "config_errors": check_config(rec(a), out / a)}
        reuse[a]["identical"] = bool(lc["identical"] and mc["identical"] and not reuse[a]["config_errors"])
    reuse["identical"] = all(reuse[a]["identical"] for a in A_ARMS)
    reuse["consequence"] = ("A arms reused from exp-014" if reuse["identical"]
                            else "F4: every A arm is rerun at the current commit (run plans them as new)")
    rep["reuse"] = reuse
    per = {rid: {"engine_median_steps_per_s": Z.engine_sps(out / rid),
                 "progress_steps_per_s": json.loads((out / rid / "progress.json").read_text()).get("steps_per_sec")}
           for _, rid in batch}
    pj = sum(v["engine_median_steps_per_s"] for v in per.values()) / len(per)
    hrs = lambda nruns: round(math.ceil(nruns / MAX_JOBS) * tstep(RUN_TAU) / pj / 3600, 2)
    rep["throughput"] = {"jobs": len(per), "per_job": per, "per_job_mean_steps_per_s": round(pj, 1),
                         "wall_s": round(wall, 1), "projected_hours": {
                             "pilot_4_runs": hrs(4), "main_16_runs": hrs(16), "main_24_runs_if_no_reuse": hrs(24),
                             "seed2_per_storer_4_runs": hrs(4)}}
    # F light ledger and config
    led = {a: ledger15(out / a, str(export_dir(a, chem))) for a in ARMS}
    cfgs = {a: check_config(rec(a), out / a) for a in ARMS}
    fmeta = {a: json.loads((out / a / "final_state" / "meta.json").read_text()).get("kinetic_lock_arm") for a in ARMS}
    q = {a: json.loads((out / a / "progress.json").read_text())["latest"].get("Q_light") for a in ARMS}
    rep["light"] = {"ledger": led, "config_errors": cfgs, "final_state_lock_arm": fmeta, "Q_light_20tau": q,
                    "export_spec_version": {a: json.loads((out / a / "config.json").read_text()).get(
                        "export_spec_version") for a in ARMS}}
    rep["light"]["ok"] = bool(all(led[a]["ok"] for a in ARMS) and not any(cfgs.values())
                              and fmeta == {"F9": "F", "F0": "F", "A9": "A", "A0": "A"}
                              and all(float(q[a] or 0) > 0 for a in ARMS))
    ck["(1) F9, F0 (and A9, A0): ledger closes (≤ 2e-11 kT, Q_light = Σ flip ΔeE* exactly), config arm F, "
       "export spec v0.6-draft-FL, light T_L 3; final state carries arm F"] = rep["light"]["ok"]
    # batch 2: determinism (F9 twice, concurrent)
    run_batch([(rec("F9"), "F9-dup")], out, steps)
    h1, h2 = Z.final_hashes(out / "F9"), Z.final_hashes(out / "F9-dup")
    rep["determinism"] = {"ok": h1 == h2, "F9": h1, "F9_dup": h2}
    ck["(2) determinism: F9 ≡ F9-dup (final pos, bonds, e, snapshots, event totals)"] = rep["determinism"]["ok"]
    # F/A identity at G1 = 0 (F6, B4)
    fa = {str(c): fa_identity(out, c) for c in SMOKE_STEP_CHEMS}
    for c in SMOKE_STEP_CHEMS:
        for a in ("A0", "F0", "F0nocap"):
            shutil.rmtree(out / f"step-{a}-c{c}" / "snapshots", ignore_errors=True)
    rep["fa_identity"] = {"chems": fa, "pass": all(v["pass"] for v in fa.values())}
    ck["(3) F0 ≡ A0 at G1 = 0 up to the first step where a capped Λ occurs, every divergence traced to Λ > κ₀; "
       "F0 with a cap that cannot bind ≡ A0 bit for bit (B4)"] = rep["fa_identity"]["pass"]
    # pipeline on the 20 τ runs
    try:
        runs = {}
        for a in ARMS:
            r = rec(a)
            runs[a] = summarise_run({"rdir": str(out / a), "state": r["state"], "ci": ci, "tp": TP_SMOKE,
                                     "start_step": START_STEP, "census": True,
                                     "rec": {k: r[k] for k in ("arm", "chem", "seed", "state", "light", "src13",
                                                               "start_step", "lock")}})
        res = analyse_chem(chem, ci, runs, TP_SMOKE, Z_STORE, SURV_LAGS_SMOKE)
        plots({chem: res}, out / "media", TP_SMOKE)
        rep["pipeline"] = {"ok": True, "plots": sorted(x.name for x in (out / "media").glob("*.png")), **M.strip({
            "storage": {k: res["storage"][k] for k in ("delta", "delta_in_bonds", "z", "items", "stock_means",
                                                        "far_pair_bonds_mean", "n_sc_A0")},
            "check_ok": res["check_ok"], "dilute_check_F0": res["dilute_check_F0"],
            "S100": {a: res["S100"][a].get("S") for a in ARMS},
            "census": {a: {k: res["census"][a].get(k) for k in ("n_instances", "Lam_sum_mean", "Lam_eff_mean",
                                                                 "Lam_max_mean", "P_Lam_gt_k0")} for a in ARMS},
            "survival_by_lambda_F9": res["survival_by_lambda"]["F9"],
            "channels": {a: {k: res["channels"][a].get(k) for k in ("births", "losses", "coupled_forms",
                                                                     "plain_forms", "swap_gained")} for a in ARMS},
            "F_slowdown": res["descriptive"]["F_slowdown_F0_minus_A0"],
            "organisation": res["descriptive"]["organisation"]["effect_metrics_F9_minus_A9"],
            "snapshot_errors": res["snapshot_errors"], "config_errors": res["config_errors"]})}
    except Exception as e:
        import traceback
        rep["pipeline"] = {"ok": False, "error": repr(e), "trace": traceback.format_exc()}
    ck["(4) analysis pipeline runs on the smoke runs (scaled plan)"] = rep["pipeline"]["ok"]
    rep["pass"] = all(ck.values())
    rep["reuse_note"] = "F4 reuse is not part of pass (B3): " + reuse["consequence"]
    (out / "smoke.json").write_text(json.dumps(M.strip(rep), indent=1, default=float))
    print(json.dumps(M.strip({k: rep[k] for k in ("checks", "throughput", "pass", "reuse_note")}), indent=1,
                     default=float))
    print(json.dumps({"reuse_identical": reuse["identical"],
                      "fa_identity": {c: {k: v.get(k) for k in ("case", "first_divergence", "prefix_identical")}
                                      | {"attribution": {k: (v.get("attribution") or {}).get(k) for k in
                                                         ("n_differing_pairs", "max_Lam", "margin_over_kappa0")}}
                                      for c, v in fa.items()}}, indent=1, default=float))
    return rep["pass"]


# ============================================================================ selftest (CPU, synthetic)
def synth_runs(rng, tp, ci, stock, nsc=1000.0, noise=0.002, trend=None):
    """exp014.synth_runs mapped to this experiment's arms (+ the B9/B13 fields)."""
    m14 = {"F9": "L9", "F0": "L0", "A9": "O9", "A0": "O0"}
    r14 = W.synth_runs(rng, tp, ci, {m14[a]: v for a, v in stock.items()}, nsc, noise,
                       trend={m14[a]: v for a, v in (trend or {}).items()})
    runs = {}
    for a in ARMS:
        S = dict(r14[m14[a]])
        n = len(S["t"])
        S["bonds_far_all"] = np.full(n, 3000.0) + rng.standard_normal(n)
        S["bonds_all"] = np.full(n, 6000.0)
        S["series"] = [{**s, "lam_max": np.minimum(s["lam"], KAPPA0)} for s in S["series"]]
        S["ledger"] = {"ok": True}
        S["lock_arm"] = ARM_LOCK[a]
        runs[a] = S
    return runs


def write_cfg(d, cfg, meta):
    return W.write_cfg(d, cfg, meta)


def cmd_selftest():
    t0 = time.time()
    res = []

    def check(name, cond, info=""):
        res.append((name, bool(cond), info))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)

    tp = TP_MAIN
    # --- chemistries (README "Chemistries")
    sc = screen()
    check("screen: the self-catalysed set over 1000–1119 with exp-003 start states is 1007, 1016, 1029, 1043, 1062, "
          "1099", tuple(r["seed"] for r in sc) == SELF_CAT, str([r["seed"] for r in sc]))
    prim = {c: primary_of(c) for c in CHEMS}
    check("primary pairs = README (largest-B self-catalysed pair; control (6, 6))", prim == PRIMARY, str(prim))
    ok, info = True, []
    for c in SELF_CAT:
        t = M.chem_info(c)
        a, b = PRIMARY[c]
        pr = [p for p in t["pairs"] if (p["a"], p["b"]) == (a, b)][0]
        ls = lam_self(t, a, b)
        ok &= round(ls, 2) == README_TABLE[c][0] and round(pr["B"], 2) == README_TABLE[c][1] and ls >= LAMSELF_MIN
        info.append(f"{c} λ {ls:.2f} B {pr['B']:.2f}")
    check("README table: λ_self and B of each primary pair (2 dp), λ_self ≥ 1.5", ok, "; ".join(info))
    sf = {c: start_facts(c) for c in SELF_CAT}
    check("README table: start-state partner type, saturation (2 dp) and primary-pair bonds",
          all(sf[c]["partner_type"] == README_TABLE[c][2] and round(sf[c]["partner_saturation"], 2) == README_TABLE[c][3]
              and sf[c]["pair_bonds"] == README_TABLE[c][4] for c in SELF_CAT),
          str({c: (sf[c]["partner_type"], round(sf[c]["partner_saturation"], 3), sf[c]["pair_bonds"]) for c in sf}))
    t34 = M.chem_info(CONTROL)
    check("control 1034: primary (6, 6), λ_self 0.51 < 1.5 (not self-catalysed), not in the screen",
          round(lam_self(t34, 6, 6), 2) == CONTROL_LAMSELF and not self_cat_pairs(t34) and CONTROL not in SELF_CAT)
    cis = {c: ci15(c) for c in CHEMS}
    check("ci15: primary first, its scarce type = exp013.scarce_type; every storage-capable pair kept (O1/O3 "
          "exclusion)", all(tuple(cis[c]["pairs"][0]) == PRIMARY[c]
                            and cis[c]["scarce"][0] == M.scarce_type(*PRIMARY[c], M.chem_info(c)["fractions"])
                            and sorted(cis[c]["pairs"]) == sorted(W.ci_full(c)["pairs"]) for c in CHEMS))
    check("pilot = 1007, 1099 (the two self-catalysed chemistries with primary-pair bonds at the start ≥ 10)",
          PILOT == (1007, 1099) and [c for c in SELF_CAT if README_TABLE[c][4] >= 10] == list(PILOT))
    # --- arms, exports, plans
    r = arm_run("A9", 1007, reuse=True)
    check("A9 of 1007 = REUSED exp-014-c1007-L9 (export exp-014-exports/L9-c1007), exp-014 commit recorded",
          r["reused"] and r["id"] == "exp-014-c1007-L9" and r["state"].endswith("exp-014-exports/L9-c1007")
          and r["exp014_commit"] == "dfaa63e")
    r = arm_run("A0", 1043, reuse=True)
    check("A0 of 1043 = NEW exp-015-c1043-A0 from exp-014's own L0-c1043 export",
          not r["reused"] and r["id"] == "exp-015-c1043-A0" and r["state"].endswith("exp-014-exports/L0-c1043"))
    r = arm_run("A9", 1062, reuse=True)
    check("A9 of 1062 = NEW from runs/exp-015-exports/A9-c1062 (built: exp-013 D9 + light, arm A)",
          not r["reused"] and r["state"].endswith("exp-015-exports/A9-c1062")
          and d_export("D9", 1062) == EXPORTS / "D9-c1062" and d_export("D9", 1043) == M.export_dir("D9", 1043))
    r = arm_run("F9", 1034, reuse=True)
    check("F arms: new exp-015-c<s>-F9/F0 from runs/exp-015-exports/F9-c<s>, lock F",
          not r["reused"] and r["id"] == "exp-015-c1034-F9" and r["state"].endswith("exp-015-exports/F9-c1034")
          and r["lock"] == "F" and arm_run("F0", 1007)["G1"] == 0.0)
    r = arm_run("A9", 1007, seed=2, reuse=True)
    check("F1: seed 2 = new runs …s2 for every arm (A9 of 1007 at seed 2 from exp-014's L9 export)",
          not r["reused"] and r["id"] == "exp-015-c1007-A9s2" and r["state"].endswith("exp-014-exports/L9-c1007"))
    pp, pm, pm24 = plan("pilot", reuse=True), plan("main", reuse=True), plan("main", reuse=False)
    p2 = plan("seed2", [1007, 1043], reuse=True)
    check("plans: pilot 4 (1007, 1099 × F9, F0), main 16 (10 F + 6 A), main 24 without reuse (F4), seed2 4 per "
          "chemistry; never a reused run", len(pp) == 4 and len(pm) == 16 and len(pm24) == 24 and len(p2) == 8
          and {(x["chem"], x["arm"]) for x in pp} == {(c, a) for c in PILOT for a in F_ARMS}
          and sum(x["lock"] == "F" for x in pm) == 10
          and {(x["chem"], x["arm"]) for x in pm if x["lock"] == "A"} == {(c, a) for c in (1043, 1062, 1099)
                                                                         for a in A_ARMS}
          and all(x["id"].startswith("exp-015-") for x in pp + pm + pm24 + p2))
    check("plans: pilot ∪ main = every new seed-1 run (20 = 14 F + 6 A); seed2 refuses unknown/empty",
          len({x["id"] for x in pp + pm}) == 20 and _raises(lambda: plan("seed2", [1003], reuse=True))
          and _raises(lambda: plan("seed2", [], reuse=True))
          and all(x["start_step"] == 700_000 and x["steps"] == 3_000_000 for x in pp + pm + p2))
    c1, c2 = engine_cmd(pp[0]), engine_cmd(p2[0])
    check("engine command: experiment exp-015, exp-013 cadence, --run-seed 2 only for seed 2, state = F export",
          c1[c1.index("--experiment") + 1] == "exp-015" and "--run-seed" not in c1
          and c1[c1.index("--hist-every") + 1] == "25000" and c1[c1.index("--snapshot-every") + 1] == "10000"
          and c2[c2.index("--run-seed") + 1] == "2" and c1[c1.index("--state") + 1].endswith("exp-015-exports/F9-c1007"))
    check("status / log / sidecar paths are exp-015's own", STATUS.name == "exp-015-runner.json"
          and LOG_ROOT.name == "exp-015-logs" and SIDECAR not in (W.SIDECAR, M.SIDECAR))
    tmpd = pathlib.Path(tempfile.mkdtemp())
    check("is_done: a new run without a sidecar is not done", not is_done(arm_run("F9", 1007), tmpd))
    shutil.rmtree(tmpd)
    have14 = [c for c in REUSE_A if all((RUNS / f"exp-014-c{c}-{l}").exists() for l in ("L9", "L0"))]
    if have14:
        check(f"reuse: exp-014 L runs present and done for {have14}",
              all(is_done(arm_run(a, c, reuse=True)) for c in have14 for a in A_ARMS))
    # --- config checks (B1)
    tmpd = pathlib.Path(tempfile.mkdtemp())

    def cfg_errs(arm, mut=None):
        cfg, meta = W.good_cfg(True, ARM_G1[arm], arm=ARM_LOCK[arm])
        cfg["export_spec_version"] = SPEC_FL if ARM_LOCK[arm] == "F" else SPEC_A
        if mut:
            mut(cfg)
        rd, sd = write_cfg(tmpd / str(len(res)) / str(np.random.randint(1 << 30)), cfg, meta)
        rr = {"arm": arm, "chem": 1003, "seed": 1, "state": str(sd), "start_step": START_STEP}
        return check_config(rr, rd)
    check("config: correct F9, F0, A9, A0 pass", not any(cfg_errs(a) for a in ARMS), str([cfg_errs(a) for a in ARMS]))
    check("config: an F arm run with arm A fails; an A arm run with arm F fails",
          bool(cfg_errs("F9", lambda c: c["kinetic_lock"].update(arm="A")))
          and bool(cfg_errs("A0", lambda c: c["kinetic_lock"].update(arm="F"))))
    check("config (B1): F arm with export spec v0.5-draft fails; A arm with v0.6-draft-FL fails",
          bool(cfg_errs("F9", lambda c: c.update(export_spec_version=SPEC_A)))
          and bool(cfg_errs("A9", lambda c: c.update(export_spec_version=SPEC_FL))))
    check("config: F9 with G1 0 fails; light off fails; T_L 2.999 fails; run seed 2 in a seed-1 arm fails",
          bool(cfg_errs("F9", lambda c: c["kinetic_lock"].update(G1=0.0)))
          and bool(cfg_errs("F0", lambda c: c.update(law_light=False)))
          and bool(cfg_errs("F0", lambda c: c["light"].update(T_L=2.999)))
          and bool(cfg_errs("F9", lambda c: c.update(run_seed=2))))
    shutil.rmtree(tmpd)
    # --- export meta (B2)
    sm = {"spec_version": "v0.4", "physics": {"G1": 9.0, "G_x": 10.0}, "physics_overrides": {"G_x": 10.0},
          "Estar": [3.0], "law_excitation": True, "kinetic_lock_arm": "A"}
    mf = W.light_meta(sm, T_L, "F9", "/x", lock_arm="F", experiment="exp-015", spec=SPEC_FL)
    check("F export meta: kinetic_lock_arm F, spec v0.6-draft-FL, light law, experiment exp-015; nothing else",
          not W.meta_diff_errors(mf, sm, T_L, "F", SPEC_FL) and mf["kinetic_lock_arm"] == "F"
          and mf["spec_version"] == SPEC_FL and mf["physics_overrides"]["T_L"] == 3.0 and mf["experiment"] == "exp-015")
    ma = W.light_meta(sm, T_L, "L9", "/x")
    check("exp-014 default path unchanged: arm A kept, v0.5-draft, an arm switch caught by the arm-A diff",
          not W.meta_diff_errors(ma, sm, T_L) and ma["kinetic_lock_arm"] == "A" and ma["experiment"] == "exp-014"
          and bool(W.meta_diff_errors(mf, sm, T_L)) and bool(W.meta_diff_errors(ma, sm, T_L, "F", SPEC_FL)))
    # --- storage statistic (F2/F5, B5)
    nb = 15
    g = lambda m, sd, sh: m + sd * np.random.Generator(np.random.PCG64(sh)).standard_normal(nb)
    z15 = np.zeros(nb)
    F9, F0, A9, A0 = g(0.10, 0.002, 1), g(0.02, 0.002, 2), g(0.03, 0.002, 3), g(0.02, 0.002, 4)
    r = storage_stat(F9, F0, A9, A0, tp, 3.5, 1000.0)
    check("Δ_s = mean [F9 − F0] − [A9 − A0]; stores; relative floor = 0.05 × mean A0",
          abs(r["delta"] - ((F9 - F0) - (A9 - A0)).mean()) < 1e-15 and r["stores"]
          and abs(r["rel_floor"] - 0.05 * A0.mean()) < 1e-15, f"Δ {r['delta']:.4f} z {r['z']:.1f}")
    a02 = np.full(nb, 0.02)
    r = storage_stat(g(0.0009, 1e-6, 5), z15, a02, a02, tp, 3.5, 1000.0)
    check("item 1: Δ 0.0009 < 0.05 × A0 0.02 fails (A9 = A0)", not r["stores"] and not r["items"]["1_rel_floor"]
          and r["items"]["2_z"], f"Δ {r['delta']:.5f}")
    r = storage_stat(g(0.05, 0.2, 13), z15, z15, z15, tp, 3.5, 1000.0)
    check("item 2: z < 3.5 fails though floors pass", not r["stores"] and not r["items"]["2_z"]
          and r["items"]["1_rel_floor"])
    ramp = np.concatenate([np.full(10, 0.2), np.full(5, -0.01)])
    r = storage_stat(ramp + g(0, 1e-4, 17), z15, z15, z15, tp, 0.0, 1000.0)
    check("item 3a: last-500 Δ of the opposite sign fails", not r["stores"] and not r["items"]["3a_last_same_sign"])
    ramp = np.concatenate([np.full(10, 0.2), np.full(5, 0.06)])
    r = storage_stat(ramp + g(0, 1e-4, 18), z15, z15, z15, tp, 0.0, 1000.0)
    check("item 3b: last-500 Δ 0.06 < ½ × 0.153 fails (same sign, floors pass)", not r["stores"]
          and r["items"]["3a_last_same_sign"] and not r["items"]["3b_last_ge_half"] and r["items"]["3c_last_rel_floor"])
    base = np.full(nb, 1.0)
    ramp = np.concatenate([np.full(10, 0.07), np.full(5, 0.04)])
    r = storage_stat(ramp + g(0, 1e-5, 19), z15, base, base, tp, 0.0, 1000.0)
    check("item 3c: last-500 Δ 0.04 < 0.05 × A0 (1.0) fails though ≥ ½ Δ (0.06)", not r["stores"]
          and r["items"]["3b_last_ge_half"] and not r["items"]["3c_last_rel_floor"] and r["items"]["1_rel_floor"])
    r = storage_stat(g(0.0099, 1e-6, 9), z15, z15, z15, tp, 3.5, 1000.0)
    check("item 4 (n_sc 1000 ≥ 500): 9.9 bonds fails; 10.1 passes",
          not r["stores"] and r["bond_floor_applies"] and r["items"]["4a_full_bond_floor"] is False
          and storage_stat(g(0.0101, 1e-6, 9), z15, z15, z15, tp, 3.5, 1000.0)["stores"])
    r = storage_stat(g(0.0099, 1e-6, 9), z15, z15, z15, tp, 3.5, 400.0)
    check("item 4 (n_sc 400 < 500): the bond floor does not decide (3.96 bonds still stores; reported)",
          r["stores"] and not r["bond_floor_applies"] and r["items"]["4a_full_bond_floor"] is None
          and not r["pass_bond_floor_descriptive"])
    ramp = np.concatenate([np.full(10, 0.02), np.full(5, 0.009)])
    r = storage_stat(ramp + g(0, 1e-6, 20), z15, z15, z15, tp, 0.0, 1000.0)
    check("item 4b: last-500 9 bonds < 10 fails where n_sc ≥ 500 (full 16 bonds passes)", not r["stores"]
          and r["items"]["4a_full_bond_floor"] and not r["items"]["4b_last_bond_floor"])
    r = storage_stat(np.full(nb, -0.1) + g(0, 1e-3, 22), z15, z15, z15, tp, 3.5, 1000.0)
    check("negative Δ never stores", not r["stores"] and r["z"] < 0)
    # --- replicate (F1, B6)
    rp = replicate_stat(g(0.05, 0.05, 30), z15, z15, z15, tp, 1000.0)
    check("F1 replicate: no z; noisy Δ ≈ 0.05 confirms", rp["confirms"] and "stores" not in rp, f"z {rp['z']:.2f}")
    rp = replicate_stat(np.full(nb, 0.009), z15, z15, z15, tp, 1000.0)
    check("F1 replicate: 9 bonds with n_sc 1000 fails; with n_sc 400 the bond floor does not apply → confirms",
          not rp["confirms"] and replicate_stat(np.full(nb, 0.009), z15, z15, z15, tp, 400.0)["confirms"])
    rp = replicate_stat(np.full(nb, -0.05), z15, z15, z15, tp, 1000.0)
    check("F1 replicate: opposite sign fails", not rp["confirms"] and not rp["same_sign"])
    rp = replicate_stat(np.full(nb, 0.02), z15, np.full(nb, 1.0), np.full(nb, 1.0), tp, 1000.0)
    check("F1 replicate: relative floor against the seed-2 A0 (0.02 < 0.05 × 1.0) fails", not rp["confirms"])
    # --- control, pilot, rows
    check("row 1 control: Δ −0.01 z −4 → lost; Δ −0.01 z −2 and S 0.5 → ok; S 0.29 → lost; S None → lost",
          not control_check({"delta": -0.01, "z": -4.0}, 0.5)["ok"]
          and control_check({"delta": -0.01, "z": -2.0}, 0.5)["ok"]
          and not control_check({"delta": 0.1, "z": 5.0}, 0.29)["ok"]
          and not control_check({"delta": 0.1, "z": 5.0}, None)["ok"])
    pe = lambda s1, s2, f1, f2: pilot_eval({1007: {"S100_F9": s1, "frac_gt_k0": f1, "frac_source": "A9"},
                                           1099: {"S100_F9": s2, "frac_gt_k0": f2, "frac_source": "A9"}})
    check("pilot: S 0.10 and 0.15 (both ≤ 0.15), P(Λ > κ₀) 0.39 → stop", pe(0.10, 0.15, 0.39, 0.30)["stop"])
    check("pilot: one S 0.16 > 0.15 → continue; S None counts as ≤ 0.15 (flagged)",
          not pe(0.10, 0.16, 0.39, 0.3)["stop"] and pe(None, 0.1, 0.39, 0.3)["stop"]
          and pe(None, 0.1, 0.39, 0.3)["S100_none"] == [1007])
    check("pilot F3: P(Λ > κ₀) < 5 % in both → uninformative, no stop; one ≥ 5 % → informative",
          pe(0.1, 0.1, 0.04, 0.049)["uninformative"] and not pe(0.1, 0.1, 0.04, 0.049)["stop"]
          and pe(0.1, 0.1, 0.04, 0.05)["stop"])
    check("pilot: one chemistry only → never stops",
          not pilot_eval({1007: {"S100_F9": 0.0, "frac_gt_k0": 0.4}})["stop"])
    stores = lambda k: {c: i < k for i, c in enumerate(SELF_CAT)}
    okr = {c: {"confirms": True} for c in SELF_CAT}
    nostop = pe(0.5, 0.5, 0.4, 0.4)
    check("rows: row 1 beats everything; row 2 = pilot stop",
          decide(False, nostop, stores(6), okr)["row"] == 1 and decide(True, pe(0.1, 0.1, 0.4, 0.4), stores(6), okr)["row"] == 2)
    check("rows: ≥ 3 → 3 (accept F, gate i); 1–2 → 4; 0 → 5",
          decide(True, nostop, stores(3), okr)["row"] == 3 and "accept arm F" in decide(True, nostop, stores(3), okr)["action"]
          and decide(True, nostop, stores(2), okr)["row"] == 4 and decide(True, nostop, stores(1), okr)["row"] == 4
          and decide(True, nostop, stores(0), okr)["row"] == 5)
    d = decide(True, nostop, stores(3), {**okr, SELF_CAT[1]: {"confirms": False}})
    check("rows (F1): 3 seed-1 storers, one replicate fails → 2 → row 4", d["row"] == 4
          and d["replicate_failed"] == [SELF_CAT[1]])
    d = decide(True, nostop, stores(3), {SELF_CAT[0]: {"confirms": True}})
    check("rows (F1): missing replicates → pending, provisional row 3",
          d["row"] is None and d["seed2_needed"] == [SELF_CAT[1], SELF_CAT[2]]
          and d["provisional_if_all_confirm"]["row"] == 3)
    check("rows: the control never counts as a storer", decide(True, nostop, {**stores(2), CONTROL: True}, okr)["row"] == 4)
    st_ = {c: c in (1016, 1029) for c in SELF_CAT}
    d = decide(True, nostop, st_, okr)
    check("row 4 saturation flag (B11): storers 1016 (0.48), 1029 (0.76) < median 0.785 → 'saturation, not catalysis'",
          d["row"] == 4 and d["saturation"]["flag"] and abs(d["saturation"]["median"] - 0.785) < 1e-9)
    d = decide(True, nostop, {c: c in (1016, 1062) for c in SELF_CAT}, okr)
    check("row 4 saturation flag: a storer at 0.97 → no flag", d["row"] == 4 and not d["saturation"]["flag"])
    check("row 5 with an uninformative pilot keeps the flag (B14)",
          decide(True, pe(0.1, 0.1, 0.01, 0.01), stores(0), okr)["row"] == 5
          and decide(True, pe(0.1, 0.1, 0.01, 0.01), stores(0), okr)["pilot_uninformative"])
    # --- census, Λ̂, stratification (B8, B9)
    rng = np.random.Generator(np.random.PCG64(9))
    L = Z.box_L()
    Nn = 400
    pos = rng.uniform(0, L, (Nn, 2))
    pos[:40] = pos[0] + rng.uniform(-1.5, 1.5, (40, 2))
    pos %= L
    types = rng.integers(0, 3, Nn)
    lam = rng.uniform(0, 3, (3, 3, 3))
    lam = 0.5 * (lam + lam.transpose(0, 2, 1))
    i = np.arange(0, 20, dtype=np.int64)
    j = np.arange(20, 40, dtype=np.int64)
    mid = Z.midpoints(pos, i, j, L)
    n1, L1 = M.lam_at(mid, i, j, pos, types, lam, L)
    n2, L2, Lx = lam_at15(mid, i, j, pos, types, lam, L)
    brute = []
    for a, b, m in zip(i, j, mid):
        dd_ = pos - m
        dd_ -= L * np.round(dd_ / L)
        ins = (np.hypot(dd_[:, 0], dd_[:, 1]) < M.R_CAT) & (np.arange(Nn) != a) & (np.arange(Nn) != b)
        v = lam[types[ins], types[a], types[b]]
        brute.append((v.sum(), v.max() if len(v) else 0.0))
    check("lam_at15: Σ Λ and n identical to exp013.lam_at (bitwise); Λ̂ = brute-force max; Λ ≥ Λ̂",
          np.array_equal(L1, L2) and np.array_equal(n1, n2)
          and np.allclose(Lx, [b[1] for b in brute], atol=1e-12) and np.allclose(L2, [b[0] for b in brute], atol=1e-9)
          and np.all(L2 >= Lx - 1e-12) and (L2 > KAPPA0).any(), f"max Λ {L2.max():.2f}")
    ser = [{"t": 1500.0 + 10 * k, "keys": np.array([1, 2, 3, 4], np.int64), "far": np.array([True, True, True, False]),
            "lam": np.array([0.2, 2.5, 7.0, 0.0]), "lam_max": np.array([0.2, 1.5, 3.0, 0.0]),
            "n": np.array([1, 2, 4, 0])} for k in range(4)]
    ser[1]["keys"] = np.array([1, 3, 4], np.int64)        # key 2 gone at t = 1510, back at 1520
    ser[1]["far"] = np.array([True, True, False])
    ser[1]["lam"], ser[1]["lam_max"], ser[1]["n"] = np.array([0.2, 7.0, 0.0]), np.array([0.2, 3.0, 0.0]), np.array([1, 4, 0])
    ser[3]["keys"] = np.array([1], np.int64)
    ser[3]["far"], ser[3]["lam"], ser[3]["lam_max"], ser[3]["n"] = np.array([True]), np.array([0.2]), np.array([0.2]), np.array([1])
    sv = lam_survival(ser, (10.0, 20.0), 10.0)
    check("B8 survival: the open last bin has hi None (JSON-safe)", sv["10"][-1]["hi"] is None)
    b10 = {(x["lo"], x["hi"]): (x["n"], x["s"]) for x in sv["10"]}
    b20 = {(x["lo"], x["hi"]): (x["n"], x["s"]) for x in sv["20"]}
    check("B8 survival: 10 τ: Λ 0.2 bin n 3 s 3; Λ 2.5 (2–3) n 2 s 0; Λ 7 (6–9) n 3 s 2; far bonds only",
          b10[(0.0, 0.5)] == (3, 3) and b10[(2.0, 3.0)] == (2, 0) and b10[(6.0, 9.0)] == (3, 2)
          and sum(v[0] for v in b10.values()) == 8, str(b10))
    check("B8 survival: 20 τ: key 2 counted alive at 1520 although absent at 1510",
          b20[(2.0, 3.0)] == (1, 1) and b20[(0.0, 0.5)] == (2, 2) and b20[(6.0, 9.0)] == (2, 1), str(b20))
    cs = census15(ser)
    check("B9 census: n instances (far), Σ Λ mean, Λ_eff = min(Λ, 3), Λ̂ mean, P(Λ > κ₀), P(Λ_eff ≠ Λ̂)",
          cs["n_instances"] == 9 + 0 and abs(cs["Lam_sum_mean"] - (3 * 0.2 + 2 * 2.5 + 3 * 7.0 + 0.2) / 9) < 1e-12
          and abs(cs["Lam_eff_mean"] - (4 * 0.2 + 2 * 2.5 + 3 * 3.0) / 9) < 1e-12
          and abs(cs["P_Lam_gt_k0"] - 3 / 9) < 1e-12 and abs(cs["P_Lam_eff_ne_max"] - 2 / 9) < 1e-12,
          f"{cs['n_instances']} {cs['Lam_sum_mean']:.3f}")
    # --- snapshot statistics wrapper vs exp013.snap_stats
    vc = [[a * L, b * L] for a, b in Z.VENT_AT]
    ty = np.array([0, 1, 0, 1, 2, 0, 2, 1, 1], np.int64)
    P = np.array([[80.0, 80.0], [81.0, 80.0], [0.25 * L + 3, 0.25 * L], [0.25 * L + 4, 0.25 * L], [80.5, 81.0],
                  [10.0, 10.0], [80.5, 79.2], [100.0, 100.0], [100.9, 100.0]])
    bo = -np.ones((len(ty), 4), np.int64)

    def link(a, b):
        bo[a, (bo[a] >= 0).sum()] = b
        bo[b, (bo[b] >= 0).sum()] = a
    for a, b in ((0, 1), (2, 3), (5, 6), (7, 8), (0, 4)):
        link(a, b)
    Bt = np.array([[1.0, 3.0, 2.0], [3.0, 2.5, 0.5], [2.0, 0.5, 1.0]])
    lam3 = np.zeros((3, 3, 3))
    lam3[2, 0, 1] = lam3[2, 1, 0] = 2.0
    lam3[1, 0, 1] = lam3[1, 1, 0] = 1.5
    cih = {"K": 3, "pairs": [(0, 1), (1, 1)], "scarce": [0, 1], "_lam": lam3}
    s13 = M.snap_stats(P, bo, ty, L, vc, cih, Bt, [2, 1, 1])
    s15 = snap_stats15(P, bo, ty, L, vc, cih, Bt, [2, 1, 1])
    check("snap_stats15 = exp013.snap_stats (counts, far flags, Σ Λ) + Λ̂ and far bonds of all pairs",
          all(np.array_equal(np.asarray(s13[k]), np.asarray(s15[k])) for k in ("pair_far", "nt_far", "ends_ex", "eb_ex"))
          and np.array_equal(s13["series"]["lam"], s15["series"]["lam"])
          and np.array_equal(s13["series"]["far"], s15["series"]["far"]) and s15["bonds_all"] == 5
          and s15["bonds_far_all"] == 3 and abs(float(s15["series"]["lam"][0]) - 4.0) < 1e-12
          and abs(float(s15["series"]["lam_max"][0]) - 2.0) < 1e-12,
          f"far {s15['bonds_far_all']} Λ {s15['series']['lam']} Λ̂ {s15['series']['lam_max']}")
    # --- divergence attribution (B4)
    bA = bo.copy()
    bF = bo.copy()
    bF[0] = [4, -1, -1, -1]
    bF[1] = [-1, -1, -1, -1]
    at = attribute_divergence(P, bA, bF, ty, lam3, L)
    check("B4 attribution: the 0–1 bond present only in A, Λ 4.0 (two type-2 catalysts) > κ₀ → attributable",
          at["attributable"] and at["n_differing_pairs"] == 1 and abs(at["max_Lam"] - 4.0) < 1e-12
          and at["pairs"][0]["in_A"] and not at["pairs"][0]["in_F"])
    lam_lo = lam3 * 0.5
    check("B4 attribution: the same difference at Λ 2.0 ≤ κ₀ → not attributable (smoke fails)",
          not attribute_divergence(P, bA, bF, ty, lam_lo, L)["attributable"])
    bF2 = bF.copy()
    bF2[1] = [7, -1, -1, -1]
    bF2[7] = [8, 1, -1, -1]
    at2 = attribute_divergence(P, bA, bF2, ty, lam3, L)
    check("B4 attribution: a cascade (0–1 lost at Λ 4, 1–7 formed at Λ 0, sharing atom 1) is one component → "
          "attributable", at2["attributable"] and at2["n_differing_pairs"] == 2 and at2["n_components"] == 1)
    bF3 = bF.copy()
    bF3[7] = [-1, -1, -1, -1]
    bF3[8] = [-1, -1, -1, -1]
    at3 = attribute_divergence(P, bA, bF3, ty, lam3, L)
    check("B4 attribution: a second, separate difference (7–8, Λ 0) → not attributable",
          not at3["attributable"] and at3["n_components"] == 2 and at3["components_with_Lam_gt_k0"] == 1)
    tmpd = pathlib.Path(tempfile.mkdtemp())
    for nm, flip in (("a", None), ("f", 3)):
        (tmpd / nm / "snapshots").mkdir(parents=True)
        for k in range(5):
            bb = bo.astype("<i4").copy()
            if flip is not None and k >= flip:
                bb[0, 0] = 1 if bb[0, 0] != 1 else 4
            (tmpd / nm / "snapshots" / f"pos_{k}.f32").write_bytes(P.astype("<f4").tobytes())
            (tmpd / nm / "snapshots" / f"bonds_{k}.i32").write_bytes(bb.tobytes())
    fd = first_divergence(tmpd / "a", tmpd / "f", range(5))
    check("B4 first_divergence: first differing step 3, bonds only", fd == {"step": 3, "pos_differs": False,
                                                                           "bonds_differ": True})
    check("B4 first_divergence: identical runs → None", first_divergence(tmpd / "a", tmpd / "a", range(5)) is None)
    shutil.rmtree(tmpd)
    ca = {"N": 10, "kinetic_lock": {"arm": "A", "G1": 0.0, "dG": [[0.0]]}, "physics": {"x": 1}, "run_seed": 1}
    cfx = {"N": 10, "kinetic_lock": {"arm": "F", "G1": 0.0, "dG": [[0.0]]}, "physics": {"x": 1}, "run_seed": 1,
           "export_spec_version": SPEC_FL}
    ca["kinetic_lock"]["kappa0_cap"], cfx["kinetic_lock"]["kappa0_cap"] = None, 3.0
    check("B4 config_core: equal except the arm, the cap and labels; a G1 difference is caught",
          config_core(ca) == config_core(cfx)
          and config_core(ca) != config_core({**cfx, "kinetic_lock": {"arm": "F", "G1": 9.0, "dG": [[0.0]]}}))
    # --- ledger tolerance (F6)
    led = lambda cl, li: {"nominal_closure": {"abs_diff": cl}, "light": {"abs_diff": li}}
    sok = lambda o: bool(isinstance(o["nominal_closure"], dict) and o["nominal_closure"]["abs_diff"] <= CLOSURE_TOL
                         and o["light"]["abs_diff"] <= LIGHT_TOL)
    check("F6 tolerances: closure 1.5e-11 and light 0 pass; closure 3e-11 fails; light 1e-12 fails",
          sok(led(1.5e-11, 0.0)) and not sok(led(3e-11, 0.0)) and not sok(led(1e-12, 1e-12))
          and CLOSURE_TOL == 2e-11 and LIGHT_TOL == 0.0)
    # --- end to end on synthetic runs
    cis_ = {"K": 3, "pairs": [(0, 1), (1, 2)], "scarce": [0, 1], "fractions": [0.2, 0.3, 0.5], "valence": [1, 2, 2],
            "Estar": [3.0, 5.0, 7.0]}
    rng = np.random.Generator(np.random.PCG64(77))
    runs = synth_runs(rng, tp, cis_, {"F9": 0.10, "F0": 0.02, "A9": 0.03, "A0": 0.02}, noise=0.001)
    out = analyse_chem(1007, cis_, runs, tp)
    check("analyse_chem (synthetic): Δ ≈ 0.07 = 70 bonds, stores, n_sc from A0, check_ok, secondary descriptive",
          abs(out["storage"]["delta"] - 0.07) < 0.002 and out["stores"] and out["check_ok"]
          and abs(out["storage"]["n_sc_A0"] - 1000) < 1e-9 and out["secondary"][0]["role"].startswith("secondary"),
          f"Δ {out['storage']['delta']:.4f}")
    check("analyse_chem: S(100), census, survival (10, 30 τ), F7 [F0 − A0], organisation [F9 − A9] all present",
          set(out["S100"]) == set(ARMS) and out["census"]["F9"]["n_instances"] > 0
          and set(out["survival_by_lambda"]["F9"]) == {"10", "30"}
          and "far_bonds_all_pairs" in out["descriptive"]["F_slowdown_F0_minus_A0"]
          and "O1" in out["descriptive"]["organisation"])
    sm_ = chem_summary(out)
    check("summary: items, n_sc, S100 and census means per arm", {"items", "n_sc_A0", "S100", "census_means"} <= set(sm_))
    runs["F0"]["final_exc"]["far_unbonded"]["k"] = [int(round(0.5 * 500))] * 3
    out = analyse_chem(1007, cis_, runs, tp)
    check("row 1 input (F6): a broken excited fraction in F0 fails the dilute check → check_ok False",
          not out["dilute_ok"] and not out["check_ok"])
    # --- exports (if built)
    for c in CHEMS:
        for arm in ARMS:
            errs = check_export(arm, c)
            if errs is None:
                continue
            check(f"export {arm}-c{c} ({'exp-015' if own_export(arm, c) else 'exp-014'}): byte copies, meta = light "
                  f"law{' + arm F' if ARM_LOCK[arm] == 'F' else ''}, G1 {ARM_G1[arm]:g}", not errs, "; ".join(errs))
    bj = EXPORTS / "build.json"
    if bj.exists():
        b = json.loads(bj.read_text())
        orc = [e for e in b["exports"] if "oracle" in e]
        check(f"build: the oracle's sim_from_export saw the arm's lock arm, light T_L 3, G_x 10, G1 ({len(orc)} "
              "exports built in the last build)", all(e["oracle"]["lock_arm"] == ARM_LOCK[e["arm"]]
                                                     and e["oracle"]["T_L"] == T_L and e["oracle"]["G_x"] == G_X
                                                     and e["oracle"]["G1"] == ARM_G1[e["arm"]] for e in orc))
    n_fail = sum(1 for _, ok, _ in res if not ok)
    print(f"selftest: {len(res) - n_fail}/{len(res)} passed in {time.time() - t0:.1f}s")
    return n_fail == 0


def _raises(f):
    try:
        f()
    except (SystemExit, Exception):
        return True
    return False


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    sub.add_parser("selftest")
    sub.add_parser("smoke")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=("pilot", "main", "seed2"))
    p.add_argument("--chems", default=None, help="seed2: comma-separated chemistry seeds")
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--out")
    p.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.cmd == "build":
        sys.exit(0 if cmd_build(a.force) else 1)
    elif a.cmd == "selftest":
        sys.exit(0 if cmd_selftest() else 1)
    elif a.cmd == "smoke":
        sys.exit(0 if cmd_smoke() else 1)
    elif a.cmd == "run":
        if a.jobs > MAX_JOBS:
            print(f"--jobs {a.jobs} capped at {MAX_JOBS}", flush=True)
        chems = [int(x) for x in a.chems.split(",")] if a.chems else None
        sys.exit(0 if cmd_run(a.set, a.jobs, chems) else 1)
    elif a.cmd == "status":
        cmd_status()
    elif a.cmd == "analyze":
        if a.pilot:
            cmd_analyze_pilot(a.out, jobs=a.jobs)
        else:
            cmd_analyze(a.out, jobs=a.jobs)


if __name__ == "__main__":
    main()
