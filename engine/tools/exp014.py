"""exp-014 "Track B with light (ADR-0024): does a drive everywhere load the locks in the bulk, and does the bulk
organise?" on the GPU engine, as preregistered in lab/experiments/exp-014-light-trackB/README.md (draft 2026-12-21,
commit 04e981f) with the prereg-review changes F1–F7 (pre-run amendment A1). Spec v0.5-draft = v0.4 (ADR-0023 arm A)
+ ADR-0024 light (the §6.7 Flip accepted at the uniform T_L = 3, heat on its own ledger line); drawn chemistries
(Track B), nothing tuned. Adapted from exp013.py, whose functions are imported (as M) wherever possible.

    PY=oracle/.venv/bin/python
    $PY engine/tools/exp014.py build [--force]                # L9, L0 exports per chemistry (CPU, oracle-checked)
    $PY engine/tools/exp014.py selftest                       # synthetic known-answer tests + export checks (CPU)
    $PY engine/tools/exp014.py smoke                          # GPU: reuse reproduction, light ledger, equilibrium,
                                                              #      determinism, continuation, pipeline, steps/s
    $PY engine/tools/exp014.py run --set pilot|main|ext|seed2 [--chems 1003,1011] [--jobs 4]   # GPU, resumable
    $PY engine/tools/exp014.py status
    $PY engine/tools/exp014.py analyze --pilot                # pilot-diagnostics.json + stop rule
    $PY engine/tools/exp014.py analyze [--out DIR] [--jobs 4] # result.json + media/*.png

Detached: nohup caffeinate -i $PY engine/tools/exp014.py run --set pilot --jobs 4 >/dev/null 2>&1 &
  (runner log runs/exp-014-<set>.stdout, status runs/exp-014-runner.json, engine logs runs/exp-014-logs/).
GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox. At most 4 GPU jobs.
READ-ONLY on runs/exp-013-*: the O arms of the main set are exp-013's D9/D0 runs, only read; the L exports are byte
copies of exp-013's D9/D0 exports (runs/exp-013-exports) with the light law added to meta.json.

Arms (README "Setup", 2 × 2 light × lock), per chemistry s and run seed (1, or 2 for the replicate):
  L9  light on (T_L = 3), G1 = 9   export runs/exp-014-exports/L9-c<s>  (= exp-013 D9-c<s> + light)   NEW
  L0  light on (T_L = 3), G1 = 0   export runs/exp-014-exports/L0-c<s>  (= exp-013 D0-c<s> + light)   NEW
  O9  light off (v0.4),   G1 = 9   main set seed 1: REUSED run exp-013-c<s>-D9; otherwise NEW from exp-013 D9-c<s>
  O0  light off (v0.4),   G1 = 0   main set seed 1: REUSED run exp-013-c<s>-D0; otherwise NEW from exp-013 D0-c<s>
  Every arm: exp-003 D start state (700 τ), 4 vents T_v = 3, excitation on (G_x = 10, drawn E*), kinetic lock arm A,
  3000 τ from step 700 000, exp-013's observation cadence (hist + xpair every 25 τ, profile + exc every τ,
  snapshots every 10 τ, late-window keep set of 151). Run ids exp-014-c<s>-<arm>, seed 2 exp-014-c<s>-<arm>s2.
  Sets: pilot = 1003, 1007 (L9, L0; part of the main set); main = 1011, 1016, 1029, 1034 (L9, L0); ext (row 4 only,
  F5) = 1037, 1041, 1043, 1044, 1055, 1060 × all four arms (24 new runs: no exp-013 runs there); seed2 (F2) = the
  chemistries given by --chems (default: result.json's list of storing chemistries) × all four arms at run seed 2.

Analysis (README "Outcome → action", "Measurements", F1–F7). t is τ past the start (700 τ).
  pair, scarce  exp-013's primary pair and scarce type (exp013.chem_info; selftest-checked).
  stock    (F6) per snapshot: far primary-pair bonds, FAR BY BOND MIDPOINT (canonical torus midpoint, d ≥ ℓ_S = 4.7σ
           from the vent edge r_e = 9.6σ) / far scarce atoms (by position) in the same snapshot; 15 blocks of 100 τ
           over [1500, 3000] τ, end-labelled (exp013.block_mean).
  Δ_s      d_i = [L9 − O9] − [L0 − O0] per block (paired by index); Δ_s = mean d; z = exp013.ar1_sample (AR(1) n_eff,
           A2.2/A3) — a screen. Floors (F6): n_sc = mean far scarce-atom count per late-window block snapshot in O0;
           Δ_s × n_sc ≥ 10 bonds AND Δ_s ≥ 0.05 × (mean O0 far stock per atom). Stores (seed 1) iff floors and
           z ≥ 3.5 (3.68 over 12, A8) and the last-500 τ Δ also clears both floors (A5: full-window n_sc and base).
  replicate (F2) all four arms rerun at run seed 2; Δ, n_sc and the O0 base computed within seed 2 only. Confirms iff
           Δ_s2 > 0 (the seed-1 sign) and both floors pass; no z. A chemistry counts as storing only if seed 1 stores
           and the replicate confirms; with a replicate missing the decision is pending (provisional row reported).
  O1–O3    far zone (atoms by position, bonds counted at their far ends), decision versions EXCLUDE bonds of every
           storage-capable pair of s (R6 / exp-013 R1); composition-standardised to O0's far type fractions (F6);
           O2 = bond-weighted mean size of far molecules. Decision contrast (README) d_i = L9 − O9 per block,
           Δ = mean d / |mean O9|; effect iff |Δ| ≥ 0.02 and |z| ≥ 3.8 (3.97 over 12). Chemistry organises iff any of
           O1–O3 has an effect. Descriptive (F4): [L0 − O0] (Δ relative to |mean O0|) and the interaction
           [L9 − O9] − [L0 − O0] (Δ relative to |mean O9|, B7), both with z; an organising metric is "lock-mediated"
           if its interaction passes the same |Δ| ≥ 0.02 and |z| ≥ 3.8, else "light-driven" (the chemistry is
           lock-mediated if any organising metric is). The row decision does not use the attribution.
  row 1    (B3) any check fails: a ledger (progress ledger_error 0, every ledger.csv row ok, nominal closure within
           1e-3 kT, and with light on Q_light = Σ flip ΔeE* exactly from rxn_hist and entropy_prod_light = −Q_L/T_L);
           a config check; a snapshot check; the smoke's reuse reproduction, light-ledger or equilibrium checks; or
           the dilute-type check (F3, B4) in any L0.
  rows     n = number of storing chemistries (seed 1 + replicate). n ≥ 3: row 2 if ≥ 1 storing chemistry organises,
           else row 3 (A7 flag); n = 2: row 4 (ext; 12 chemistries: ≥ 6 → rows 2/3, ≤ 2 → row 5, else mixed with the
           Clopper–Pearson CI); n ≤ 1: row 5. exp013.decide_main / decide_ext, actions reworded for exp-014.

ADR-0024 R5 measurements (per arm; descriptive): flip up/down counts (whole run per type from events.json; far and
all-zone late window from rxn_hist xcnt); far excited fraction per type (late window, profile exc / atoms, all far
atoms) against p*_t = 1/(1 + e^{E*_t/T_L}) (E* at f32); far coupled Forms/Breaks of the primary pair and the coupled
share of births (exp013.coupled_stat); branching = far coupled Forms (all pairs) per far flip-up, late window, plus the
primary pair's far coupled Forms per far flip-up and per type coupled Forms per flip-up (whole run, all zones); S(100)
of far primary-pair bonds (exp-012e estimator) in L9, O9 (L0, O0 alongside); Λ census at far primary-pair bonds in the
late snapshots (exp013.census_stat; B9); Σ_env split from metrics.csv: light = entropy_prod_light, chemistry and
vents = entropy_prod − entropy_prod_light (late window and whole run). Descriptive: whole-world stocks and their
difference of differences; near-vent (d < ℓ_S, by position) O1/O3 with the same three contrasts; valence saturation;
stock profile; steps/s.

Pilot (`analyze --pilot`, README "Pilot and stopping rule"): ledger checks (all four arms); far excited fraction per
primary-pair type, L arms against O arms; far coupled primary-pair Forms L9 against O9 (whole run, late window);
steps/s; block SE of Δ_s and the minimum detectable Δ (Δ itself not reported). Stop (B10) iff in BOTH pilot
chemistries every primary-pair type has (mean of L9, L0 far excited fraction, whole run) < 3 × (mean of O9, O0), OR
in BOTH far coupled primary-pair Forms (whole run) L9 ≤ O9.

Ambiguities inherited from exp013.py (A1–A21) apply unchanged where the same code runs: A3 far/near, A5 last-500
floor, A8 Bonferroni over 12, A9 CP interval, A10 whole-run Forms for the stop rule, A11 coupled attribution, A12
census, A14 block-snapshot means, A15/A16 f32 E* and 1-ULP ΔG/E* tolerance, A17 zero variance, A18 ρ clips,
A19 frozen numerator (floors are the guard), A20 null modes (with L9 in the D9 role), A21 calibration note.
New ones (decided before any run; the lead may overrule):
  B1  Smoke reuse check (F1): exp-013 pruned its 20 τ snapshots, so the full state hash at 20 τ comes from exp-013's
      own smoke run runs/exp-013-smoke/D9 (same export D9-c1003, run seed 1, 20 τ), which is tied to the reused run
      exp-013-c1003-D9 by its 21 metrics.csv and ledger.csv rows (all columns but steps_per_sec, string = bit
      equality). The light-off run must match exp-013-smoke/D9 in final pos/bonds/e, all 21 snapshots, event totals
      and rxn_hist.jsonl bytes, and exp-013-c1003-D9 in every metrics.csv and ledger.csv row 0–20 τ (U, U_booked,
      Q_cold, Q_hot, R_integrator, entropy_prod, counts, excited counts, flips), and its config's E* and ΔG must equal
      exp-013's exactly and after the f32 cast. The compared values are written to smoke.json.
  B2  Equilibrium smoke (light on at T_L = 1 with T_v = 1): started from exp-013-c1003-E9's final state (3700 τ at
      T = 1, so the excitation is already equilibrated; the E9 *export* starts all-ground and would show a transient
      uptake that is relaxation, not drive). Pass iff (a) the trajectory equals the light-off twin from the same
      state bit for bit (final pos/bonds/e, snapshots, event totals) and the total entropy_prod is equal (ADR-0024
      R2: at T_L = T the Flip heat only moves to the light line); (b) |Q_light| ≤ 4·E*_max·√(flip-ups + flip-downs)
      over the 20 τ (net light uptake within flip shot noise); (c) Σ_env over the 20 τ lies within mean ± 4 sd of
      the non-overlapping 20 τ increments of entropy_prod in exp-013-c1003-E9's late window (the light-off
      equilibrium reference). Σ_env is NOT ≈ 0 at equilibrium in this engine: the Langevin integrator's residual R
      (≈ 28 kT/τ at N = 10⁴, T = 1) is booked as heat to the bath; (c) checks that light adds nothing to it, and
      smoke.json reports Σ_env, R and Q_light.
  B3  Row 1 has no E-arm gradient check (exp-014 has no E arms); its checks are the ones listed above.
  B4  Dilute-type check (F3), mechanical: in every analysed L0 (seed 1) the final-state snapshot (3000 τ, inside the
      late window; the only snapshot with the excitation state) gives, per type t, n_t = far unbonded atoms (far by
      position, degree 0) and f_t = their excited fraction. Prediction p*_t = 1/(1 + e^{E*_t/T_L}) (E* f32).
      SE_t = √(p*_t (1 − p*_t)/n_t) (binomial at the prediction: flips are independent per atom, Philox keyed by atom
      id, and one snapshot has no time correlation). Types with n_t ≥ 100 are tested; every type is reported. Fails
      iff |f_t − p*_t| > max(0.03, 3·SE_t) (the tolerance) or |f_t − p*_t| > 0.1 (gross, regardless of SE); either
      triggers row 1. Justification (ADR-0024 rates): the radiative relaxation rate is k_rad = 1000·p_x/2·
      e^{−G_x/T_L}(1 + e^{−E*/T_L}) ≈ 1.8–2.4 per τ, the coupled moves that also change e run at ≲ 0.05 per τ per
      excited atom (R4), and plain moves never change e, so the systematic deviation of f from p* is ≲ 0.05/1.8 ≈ 3%
      relative (≤ 0.008 absolute at p* ≤ 0.27); 0.03 absolute is about 4× that bound and 3·SE covers sampling. The
      measured coupled rate per atom / k_rad is reported per type as the bias bound. The same rule applied to the
      time-averaged far excited fraction of ALL atoms (rxn_hist profile) is reported for every arm, descriptively.
  B5  O-arm reuse (main set, seed 1) needs exp-013's run done (its exp013 sidecar, kept snapshots) and passes this
      tool's config check (law_light off, spec v0.4, run seed 1, the exp-013 export's E*, ΔG, G1, G_x). Extension
      O arms and every seed-2 arm are new runs from the exp-013 exports; seed 2 is `--run-seed 2` (the export says 1).
  B6  Seed 2 (F2): the replicate's floors use the seed-2 O0 (n_sc and base), the last-500 part is reported but not
      required, and the replicate also covers extension storers (thresholds unchanged: no z).
  B7  Organisation Δ denominators: decision [L9 − O9] relative to |mean O9| (README "relative to O9"); [L0 − O0]
      relative to |mean O0|; the interaction relative to |mean O9| so its 0.02 floor is on the decision's scale.
  B8  Near-vent organisation (descriptive): O1/O3 over near atoms (d < ℓ_S by position, vent interior included, as
      exp-013 A3); no near O2 (exp013.snap_stats keeps only the far molecules).
  B9  "Λ̂ at coupled events": the engine records no catalyst sum per event, so Λ is reported as exp-013 did, at far
      primary-pair bonds in the late snapshots (exp013.census_stat), per arm.
  B10 Pilot stop rule: "far excited fraction of the pair types" = whole-run, far bins, each primary-pair type; L =
      mean of L9 and L0, O = mean of O9 and O0; light "does not reach" a chemistry iff every primary-pair type has
      L < 3·O (O = 0 counts as reached when L > 0). Stop iff it does not reach in both pilot chemistries, or if far
      coupled primary-pair Forms (whole run, A10) are L9 ≤ O9 in both.
  B11 Throughput is measured in the smoke with 4 concurrent 20 τ light-on jobs (the pilot and main sets are all
      light-on); projections are batches of 4.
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
import exp010b as X  # noqa: E402  (bins, run_done, now_iso, git_commit)
import exp012b as Y  # noqa: E402  (geometry, nominal_energy, Q32)
import exp012c as E  # noqa: E402  (zone_bins, std_series, z_equiv)
import exp012e as Z  # noqa: E402  (TP, Hist, RunCtx, survival, final_hashes, …)
import exp013 as M   # noqa: E402  (the previous experiment's tool: statistics, exports, snapshot stats, rows)

REPO, BIN, RUNS = X.REPO, X.BIN, X.RUNS
EXP_DIR = REPO / "lab" / "experiments" / "exp-014-light-trackB"
EXPORTS = RUNS / "exp-014-exports"
LOG_ROOT = RUNS / "exp-014-logs"
STATUS = RUNS / "exp-014-runner.json"
SMOKE_DIR = RUNS / "exp-014-smoke"
SIDECAR = "exp014-run.json"
EXP013_SMOKE_D9 = RUNS / "exp-013-smoke" / "D9"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ============================================================================ preregistered constants (one block)
MAIN, PILOT, EXTENSION = M.MAIN, M.PILOT, M.EXTENSION
ARMS = ("L9", "L0", "O9", "O0")
LIGHT_ARMS = ("L9", "L0")
ARM_LIGHT = {"L9": True, "L0": True, "O9": False, "O0": False}
ARM_G1 = {"L9": 9.0, "L0": 0.0, "O9": 9.0, "O0": 0.0}
ARM_SRC = {"L9": "D9", "L0": "D0", "O9": "D9", "O0": "D0"}   # exp-013 export (and, reused, run) of each arm
T_L = 3.0                                                     # ADR-0024 §9: T_L = T_v = 3
SPEC_LIGHT = "v0.5-draft"
SPEC_V06 = "v0.6"                 # spec v0.6 run label: excitation, lock arm F and light all on
# Accepted engine labels of a light-on run, by lock arm. Arm-F runs made before the v0.6 label (exp-015) say v0.5-draft.
LIGHT_LABELS = {"A": (SPEC_LIGHT,), "F": (SPEC_V06, SPEC_LIGHT)}
SPEC_OFF = "v0.4"
G_X, P_X = M.G_X, 0.1
START_STEP, RUN_TAU = M.START_STEP, M.RUN_TAU
TP_MAIN, TP_SMOKE = M.TP_MAIN, M.TP_SMOKE
REL_FLOOR, BOND_FLOOR = M.REL_FLOOR, M.BOND_FLOOR             # 5 % of the O0 stock; 10 bonds (F6)
Z_STORE, ORG_Z, ORG_DELTA = M.Z_STORE, M.ORG_Z, M.ORG_DELTA   # 3.5, 3.8, 0.02
ORG_METRICS = M.ORG_METRICS
MDD_Z = M.MDD_Z
N_BOOT, BOOT_SEED = M.N_BOOT, 14014
ELL_S = M.ELL_S
CLOSURE_TOL = M.CLOSURE_TOL
LIGHT_CLOSURE_TOL = 1e-6        # Q_light vs Σ flip ΔeE* (both exact fixed point; kT)
DIL_ABS, DIL_SE_K, DIL_GROSS, DIL_MIN_N = 0.03, 3.0, 0.1, 100     # F3 / B4
EQ_K = 4.0                      # B2: noise multiple of the equilibrium checks
STOP_EXC_RATIO = 3.0            # README stop rule
MAX_JOBS = 4
SMOKE_CHEM = 1003
SMOKE_TAU = 20
SMOKE_HIST_EVERY, SMOKE_SNAP_EVERY = M.SMOKE_HIST_EVERY, M.SMOKE_SNAP_EVERY
POLL_S = 20.0
SEED2_SUFFIX = "s2"

ACTIONS = {
    1: "Check fails: stop and debug. Nothing is interpreted.",
    2: "Accept ADR-0024 (spec v0.5): light gives bulk storage, and storage organises. Next: condensate detector "
       "and an organisation study on v0.5.",
    3: "Accept ADR-0024 (spec v0.5). Record 'light gives bulk storage; no organisation at N = 10⁴, 3000 τ'. Next: "
       "day/night (light on and off in time) and scale (larger N), each value-checked.",
    4: "Exactly 2 of 6 store: run the extension set (24 new runs, all four arms) and apply rows 2, 3 and 5 at ≥ 6 "
       "and ≤ 2 of 12.",
    5: "ADR-0024 is not accepted as is. Diagnose with the R5 measurements (did light raise the far excited fraction, "
       "the coupled-Form rate, or neither?). Next: a design question.",
}
MIXED_ACTION = ("Stays mixed after the extension: report the storing fraction with its CI and compare storers with "
                "non-storers.")
DEFINITIONS = {   # F6: written into every output
    "far_bond": "bond midpoint (canonical torus midpoint) at d ≥ ℓ_S = 4.7σ from the nearest vent edge (r_e = 9.6σ)",
    "far_atom": "atom position at d ≥ ℓ_S",
    "stock": "far primary-pair bonds / far scarce atoms, per snapshot; block = mean of the 10 snapshots in "
             "(1500 + 100i, 1600 + 100i] τ",
    "delta_s": "mean over 15 blocks of [L9 − O9] − [L0 − O0]",
    "n_sc_denominator": "mean far scarce-atom count per late-window block snapshot in O0 (seed 2: in O0s2)",
    "relative_floor": "0.05 × mean O0 far stock per atom (over the 15 blocks)",
    "bond_floor": "Δ_s × n_sc ≥ 10 bonds",
    "organisation_standardisation": "O1/O3 composition-standardised to O0's far type fractions (late-window "
                                    "block snapshots); decision versions exclude bonds of every storage-capable pair",
    "organisation_decision": "[L9 − O9] / |mean O9|, |Δ| ≥ 0.02 and |z| ≥ 3.8 (3.97 over 12)",
}


def tstep(t):
    return int(round(t * 1000))


def sha(p):
    return M.sha(p)


def pstar(Estar, t_l=T_L):
    """ADR-0024: stationary excited fraction of a free atom, 1/(1 + e^{E*/T_L}), E* at the kernels' f32."""
    e = np.asarray(Estar, float).astype(np.float32).astype(float)
    return 1.0 / (1.0 + np.exp(e / float(t_l)))


def k_rad(Estar, t_l=T_L, p_x=P_X, g_x=G_X):
    """B4: radiative relaxation rate per τ, (up + down) = 1000·p_x/2·e^{−G_x/T_L}(1 + e^{−E*/T_L})."""
    e = np.asarray(Estar, float)
    return 1000.0 * p_x * 0.5 * math.exp(-g_x / t_l) * (1.0 + np.exp(-e / t_l))


def ci_full(chem):
    ci = M.ci_light(chem)
    ci["Estar"] = [float(x) for x in M.chem_info(chem)["Estar"]]
    return ci


# ============================================================================ exports
def export_dir(arm, chem):
    """L arms: exp-014 exports; O arms: exp-013's own D9/D0 exports (read only)."""
    if ARM_LIGHT[arm]:
        return EXPORTS / f"{arm}-c{chem}"
    return M.export_dir(ARM_SRC[arm], chem)


def light_label():
    sys.path.insert(0, str(REPO / "oracle"))
    import ark_oracle.config as oc
    return oc.spec_version_for(True, True, "A", True)


EXPORT_ALLOWED = {"spec_version", "law_light", "physics", "physics_overrides", "experiment", "condition",
                  "source_export"}


def light_meta(src_meta, t_l, condition, src, lock_arm="A", experiment="exp-014", spec=None):
    """The source meta with the light law added. exp-015 (ADR-0025) also uses it for arm F: lock_arm "F" sets
    kinetic_lock_arm (the engine and the oracle read the arm from the export) and spec the export's own label."""
    m = json.loads(json.dumps(src_meta))
    m["spec_version"] = spec or light_label()
    m["law_light"] = True
    if lock_arm != src_meta.get("kinetic_lock_arm", "A"):
        m["kinetic_lock_arm"] = lock_arm
    m["physics"] = {**m["physics"], "T_L": float(t_l)}
    # the pitfall (ark_export.sim_from_export rebuilds physics from physics_overrides only): T_L goes in BOTH, so
    # the oracle and the engine (physics_overrides first, then physics) read the same value
    m["physics_overrides"] = {**(m.get("physics_overrides") or {}), "T_L": float(t_l)}
    m.update({"experiment": experiment, "condition": condition, "source_export": str(src)})
    return m


def meta_diff_errors(m, src_meta, t_l, lock_arm="A", spec=SPEC_LIGHT):
    """Meta changes = the light law only (+ for lock_arm F: kinetic_lock_arm, exp-015)."""
    errs = []
    changed = sorted(k for k in set(m) | set(src_meta) if m.get(k) != src_meta.get(k))
    allowed = EXPORT_ALLOWED | ({"kinetic_lock_arm"} if lock_arm != "A" else set())
    if not set(changed) <= allowed:
        errs.append(f"meta keys changed beyond the light law: {sorted(set(changed) - allowed)}")
    if lock_arm != "A" and (m.get("kinetic_lock_arm") != lock_arm or src_meta.get("kinetic_lock_arm") != "A"):
        errs.append(f"lock arm {src_meta.get('kinetic_lock_arm')} -> {m.get('kinetic_lock_arm')} (want A -> {lock_arm})")
    pch = sorted(k for k in set(m["physics"]) | set(src_meta["physics"])
                 if m["physics"].get(k) != src_meta["physics"].get(k))
    if pch != ["T_L"] or m["physics"]["T_L"] != t_l:
        errs.append(f"physics changes {pch}")
    po, so = m.get("physics_overrides") or {}, src_meta.get("physics_overrides") or {}
    och = sorted(k for k in set(po) | set(so) if po.get(k) != so.get(k))
    if och != ["T_L"] or po["T_L"] != t_l:
        errs.append(f"override changes {och}")
    if m.get("law_light") is not True or m.get("spec_version") != spec:
        errs.append(f"law_light {m.get('law_light')} spec {m.get('spec_version')}")
    return errs


def build_light_export(src, out, t_l, g1, condition, step=START_STEP, oracle_check=True, lock_arm="A",
                       experiment="exp-014", spec=None):
    """A source export or final_state (exp-013) with the ADR-0024 light law added: law_light, spec v0.5-draft, T_L in
    physics and physics_overrides; pos, types, bonds, e, events are byte copies. oracle_check: the oracle's
    sim_from_export of the new export has the light law on at T_L, G_x = 10, the arm's G1, the export's ΔG and E*.
    exp-015: lock_arm "F" also switches the ADR-0023 arm (checked in the oracle), spec = the export's label."""
    src, out = pathlib.Path(src), pathlib.Path(out)
    sm = json.loads((src / "meta.json").read_text())
    assert sm["step"] == step and sm.get("law_excitation") and sm.get("law_kinetic_lock"), (sm["step"], src)
    assert not sm.get("law_light"), f"{src} already has light"
    assert sm["physics"]["G1"] == g1 and (sm.get("physics_overrides") or {}).get("G_x") == G_X
    m = light_meta(sm, t_l, condition, src, lock_arm, experiment, spec)
    errs = meta_diff_errors(m, sm, t_l, lock_arm, m["spec_version"])
    assert not errs, errs
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    files = ("pos.f64", "types.i32", "bonds.i32", "e.i8", "events.json")
    for f in files:
        shutil.copyfile(src / f, tmp / f)
    (tmp / "meta.json").write_text(json.dumps(m, indent=1))
    info = {"dir": str(out), "source": str(src), "T_L": t_l, "G1": g1, "spec_version": m["spec_version"]}
    if oracle_check:
        import ark_export as ax
        # overrides = the T_L already in physics_overrides (a no-op) so that sim_from_export's exact ΔG assert is
        # replaced by ours: exact for exp-013 exports; ≤ 1e-12 and equal after the f32 cast (A16) for an engine-written
        # final state, whose ΔG went through serde_json's parser
        sim = ax.sim_from_export(tmp, p_att=None, overrides={"T_L": float(t_l)})
        ph = sim.phys
        assert sim.law_light and ph.T_L == t_l and sim.light_slot == len(sim.class_T), (sim.law_light, ph.T_L)
        assert ph.G_x == G_X and ph.G1 == g1 and sim.law_lock and sim.lock_arm == lock_arm and sim.law_x
        a, b = np.asarray(sim.dG, float), np.asarray(m["dG"], float)
        if step == START_STEP:
            assert np.array_equal(a, b), "ΔG differs from the exp-013 export"
        else:
            assert np.abs(a - b).max() <= 1e-12 and np.array_equal(a.astype(np.float32), b.astype(np.float32))
        info["dG_max_abs_diff_vs_oracle"] = float(np.abs(a - b).max())
        assert [float(x) for x in sim.Estar] == [float(x) for x in m["Estar"]]
        info["oracle"] = {"law_light": True, "T_L": ph.T_L, "G_x": ph.G_x, "G1": ph.G1, "light_slot": sim.light_slot,
                          "lock_arm": sim.lock_arm,
                          "n_bath_classes": len(sim.class_T)}
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    info["byte_copies"] = all(sha(out / f) == sha(src / f) for f in files)
    return info


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep, missing = [], []
    for chem in tuple(MAIN) + tuple(EXTENSION):
        for arm in LIGHT_ARMS:
            src = M.export_dir(ARM_SRC[arm], chem)
            if not (src / "meta.json").exists():
                missing.append(f"{ARM_SRC[arm]}-c{chem}")
                continue
            d = export_dir(arm, chem)
            if (d / "meta.json").exists() and not force:
                r = {"arm": arm, "chem": chem, "dir": str(d), "existing": True}
            else:
                t0 = time.time()
                r = build_light_export(src, d, T_L, ARM_G1[arm], arm)
                r.update(arm=arm, chem=chem, seconds=round(time.time() - t0, 1))
            rep.append(r)
            print(json.dumps(r), flush=True)
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "exports": rep, "missing_exp013_exports": missing}, indent=1))
    if missing:
        print(f"MISSING exp-013 exports {missing}: run exp013.py build first", flush=True)
    return not missing


def check_export(arm, chem):
    """Selftest: an L export against its exp-013 source (byte copies, meta changes = the light law only)."""
    d = export_dir(arm, chem)
    if not (d / "meta.json").exists():
        return None
    src = M.export_dir(ARM_SRC[arm], chem)
    errs = [f"{f} not a byte copy" for f in ("pos.f64", "types.i32", "bonds.i32", "e.i8", "events.json")
            if sha(d / f) != sha(src / f)]
    m, sm = json.loads((d / "meta.json").read_text()), json.loads((src / "meta.json").read_text())
    errs += meta_diff_errors(m, sm, T_L)
    errs += M.check_export(ARM_SRC[arm], chem) or []       # the exp-013 source itself is still as preregistered
    if m["physics"]["G1"] != ARM_G1[arm]:
        errs.append("G1")
    return errs


# ============================================================================ runs
def arm_run(arm, chem, seed=1):
    """The run record of one arm. O arms of the main set at seed 1 are exp-013's runs (reused, read only)."""
    base = {"arm": arm, "chem": chem, "seed": seed, "start_step": START_STEP, "steps": tstep(RUN_TAU),
            "light": ARM_LIGHT[arm], "G1": ARM_G1[arm], "src13": ARM_SRC[arm], "state": str(export_dir(arm, chem))}
    if not ARM_LIGHT[arm] and seed == 1 and chem in MAIN:
        r13 = M.all_runs()[(chem, ARM_SRC[arm])]
        assert r13["state"] == base["state"]
        return {**base, "id": r13["id"], "reused": True, "r13": r13}
    return {**base, "id": f"exp-014-c{chem}-{arm}" + (SEED2_SUFFIX if seed == 2 else ""), "reused": False}


def plan(which, chems=None):
    if which == "pilot":
        rs = [arm_run(a, c) for c in PILOT for a in LIGHT_ARMS]
    elif which == "main":
        rs = [arm_run(a, c) for c in MAIN if c not in PILOT for a in LIGHT_ARMS]
    elif which == "ext":
        rs = [arm_run(a, c) for c in EXTENSION for a in ARMS]
    elif which == "seed2":
        if not chems:
            raise SystemExit("seed2 needs --chems (or a result.json listing storing chemistries)")
        bad = [c for c in chems if c not in MAIN + EXTENSION]
        if bad:
            raise SystemExit(f"not an exp-014 chemistry: {bad}")
        rs = [arm_run(a, c, 2) for c in chems for a in ARMS]
    else:
        raise SystemExit(f"unknown set {which}")
    for r in rs:
        r["set"] = which
        assert not r["reused"] and r["id"].startswith("exp-014-"), r["id"]
    return rs


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None, snap_every=None):
    """exp013.engine_cmd (same cadence) with experiment exp-014 and --run-seed for seed 2."""
    cmd = M.engine_cmd(r, out=out, run_id_=run_id_ or r.get("id"), steps=steps or r.get("steps"),
                       hist_every=hist_every, snap_every=snap_every)
    cmd[cmd.index("--experiment") + 1] = "exp-014"
    if int(r.get("seed", 1)) != 1:
        cmd += ["--run-seed", str(int(r["seed"]))]
    return cmd


def read_sidecar(rdir):
    try:
        return json.loads((pathlib.Path(rdir) / SIDECAR).read_text())
    except Exception:
        return None


def is_done(r, root=None):
    if r.get("reused"):
        return M.is_done(r["r13"], root)
    rdir = pathlib.Path(root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    if sc is None:
        return False
    return (X.run_done(rdir, r["start_step"] + r["steps"]) and M.kept_complete(rdir)
            and all(sc.get(k) == r[k] for k in ("arm", "chem", "seed", "start_step", "steps", "state")))


def check_config(r, rdir, t_l=T_L, lock_arm="A"):
    """exp013.check_config (excitation G_x and E*, lock arm A and G1 of the exp-013 source arm, ΔG = the export's at
    1 ULP and after the f32 cast, vents, type counts, chemistry seed) + the light law: L arms law_light true, light
    block T_L == t_l, spec v0.5-draft (arm F: also v0.6); O arms law_light off, no light block, spec v0.4; run seed; start step."""
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    r13 = {"arm": r.get("src13", ARM_SRC.get(r["arm"])), "chem": r["chem"], "state": r["state"]}
    errs = [e for e in M.check_config(r13, rdir, lock_arm=lock_arm) if not e.startswith("spec ")]
    light = r.get("light", ARM_LIGHT.get(r["arm"]))
    li = cfg.get("light") or {}
    if light:
        if cfg.get("law_light") is not True or li.get("T_L") is None or float(li["T_L"]) != float(t_l):
            errs.append(f"light law_light {cfg.get('law_light')} T_L {li.get('T_L')} (want {t_l})")
        if cfg.get("spec_version") not in LIGHT_LABELS[lock_arm]:
            errs.append(f"spec {cfg.get('spec_version')} (want {' or '.join(LIGHT_LABELS[lock_arm])})")
    else:
        if cfg.get("law_light") or cfg.get("light") is not None:
            errs.append(f"light on in a light-off arm ({cfg.get('law_light')})")
        if cfg.get("spec_version") != SPEC_OFF:
            errs.append(f"spec {cfg.get('spec_version')} (want {SPEC_OFF})")
    if int(cfg.get("run_seed", -1)) != int(r.get("seed", 1)):
        errs.append(f"run seed {cfg.get('run_seed')} (want {r.get('seed', 1)})")
    if "start_step" in r and int(cfg.get("start_step", -1)) != int(r["start_step"]):
        errs.append(f"start step {cfg.get('start_step')}")
    return errs


def in_progress_elsewhere(r, stale_s=600):
    return M.in_progress_elsewhere(r, stale_s)


def run_jobs(runs, jobs, log, which):
    """exp013.run_jobs with this tool's ids, config check, sidecar and status file. Reused runs are never touched."""
    assert not any(r.get("reused") for r in runs)
    jobs = max(1, min(int(jobs), MAX_JOBS))
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    todo = [r for r in runs if not is_done(r)]
    busy = [r["id"] for r in todo if in_progress_elsewhere(r)]
    if busy:
        log(f"skipping runs in progress elsewhere: {busy}")
    queue = [r for r in todo if r["id"] not in busy]
    st = {"done": len(runs) - len(todo), "failed": [], "running": [], "skipped_busy": busy}
    lock = threading.Lock()
    keep = M.keep_steps()

    def status():
        STATUS.write_text(json.dumps({"experiment": "exp-014", "set": which, "updated": X.now_iso(), "jobs": jobs,
                                      "total": len(runs), **st}, indent=1))

    def finish(r, rdir):
        errs = check_config(r, rdir)
        if errs:
            log(f"{r['id']}: config.json does not match the arm ({'; '.join(errs)}); not marked done")
            return
        n = Z.prune_snapshots(rdir, keep)
        (rdir / SIDECAR).write_text(json.dumps({
            **{k: r[k] for k in ("arm", "chem", "seed", "set", "start_step", "steps", "state", "light", "G1")},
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
            with open(LOG_ROOT / f"{r['id']}.log", "w") as lf:
                p = subprocess.Popen(engine_cmd(r), stdout=lf, stderr=subprocess.STDOUT)
                while p.poll() is None:
                    time.sleep(POLL_S)
                    Z.prune_snapshots(rdir, keep)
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
    if which == "seed2" and not chems:
        chems = seed2_default()
    runs = plan(which, chems)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    log = Z.Logger(RUNS / f"exp-014-{which}.stdout")
    log(f"[{X.now_iso()}] exp-014 run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs, git "
        f"{X.git_commit()}")
    return run_jobs(runs, jobs, log, which)


def all_records(seed=1):
    return {(c, a): arm_run(a, c, seed) for c in tuple(MAIN) + tuple(EXTENSION) for a in ARMS}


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


# ============================================================================ per-run summaries
def near_stats(pos, bonds, types, L, vc, ci, Bt):
    """B8: per type near atoms' (d < ℓ_S by position) bond ends and Σ B over them, with and without the
    storage-capable pairs (exp013.snap_stats' far quantities, mirrored)."""
    N, K = len(types), ci["K"]
    ii, kk = np.nonzero(bonds >= 0)
    jj = bonds[ii, kk].astype(np.int64)
    m = ii < jj
    i, j = ii[m].astype(np.int64), jj[m]
    ti, tj = types[i], types[j]
    pidx = np.minimum(ti, tj) * K + np.maximum(ti, tj)
    stor = np.isin(pidx, np.array([a * K + b for a, b in ci["pairs"]], np.int64))
    Bb = Bt[ti, tj]
    near = ~Z.is_far(Z.vent_d(pos, L, vc))
    tn = types[near]
    out = {}
    for key, sel in (("in", np.ones(len(i), bool)), ("ex", ~stor)):
        deg = np.bincount(i[sel], minlength=N) + np.bincount(j[sel], minlength=N)
        eb = np.bincount(i[sel], Bb[sel], minlength=N) + np.bincount(j[sel], Bb[sel], minlength=N)
        out[f"near_ends_{key}"] = np.bincount(tn, deg[near], minlength=K)
        out[f"near_eb_{key}"] = np.bincount(tn, eb[near], minlength=K)
    return out


def xhist(rdir):
    """rxn_hist.jsonl excitation counters: step, xcnt and xes [line, kind (0 up, 1 down, 2 coupled Form, 3 coupled
    Break), vent, bin] (cumulative)."""
    rdir = pathlib.Path(rdir)
    h = json.loads((rdir / "config.json").read_text())["rxn_hist"]
    nv, nd = h["nvents"], h["nbins"]
    st, xc, xe = [], [], []
    with open(rdir / "rxn_hist.jsonl") as f:
        for line in f:
            x = json.loads(line)
            if "xcnt" not in x:
                return None
            st.append(int(x["step"]))
            xc.append(x["xcnt"])
            xe.append(x["xes"])
    n = len(st)
    return {"step": np.array(st), "xcnt": np.array(xc, np.int64).reshape(n, 4, nv, nd),
            "xes": np.array(xe, np.int64).reshape(n, 4, nv, nd)}


def xwin(xh, a_step, b_step):
    """Counts per kind and bin between two histogram lines (summed over vents)."""
    ia, ib = np.where(xh["step"] == a_step)[0], np.where(xh["step"] == b_step)[0]
    if len(ia) == 0 or len(ib) == 0:
        raise ValueError(f"no histogram line at step {a_step} / {b_step}")
    return (xh["xcnt"][ib[0]] - xh["xcnt"][ia[0]]).sum(1)


def flip_heat(xh):
    """Σ ΔeE* of the Flip events over the whole run (kinds 0, 1), kT; with light on this is the light line Q_L."""
    return float((xh["xes"][-1, :2] - xh["xes"][0, :2]).sum() / Y.Q32)


def ledger_check(rdir, state, light, xh=None):
    """exp013.ledger_check (progress ledger_error 0, every ledger.csv row ok, nominal closure) + with light on:
    progress Q_light = Σ flip ΔeE* from rxn_hist (exact fixed point both sides), entropy_prod_light = −Q_L/T_L,
    ledger.csv carries Q_light and its last row equals progress' at the same step; light off: no Q_light."""
    rdir = pathlib.Path(rdir)
    out = M.ledger_check(rdir, state)
    try:
        pr = json.loads((rdir / "progress.json").read_text())
        lt = pr.get("latest") or {}
        cfg = json.loads((rdir / "config.json").read_text())
        if light:
            t_l = float(cfg["light"]["T_L"])
            xh = xh if xh is not None else xhist(rdir)
            q, fh = float(lt["Q_light"]), flip_heat(xh)
            rows = list(csv.DictReader(open(rdir / "ledger.csv")))
            last_ok = "Q_light" in rows[-1] and (int(rows[-1]["step"]) != int(lt["step"])
                                                  or float(rows[-1]["Q_light"]) == q)
            out["light"] = {"Q_light": q, "flip_heat_from_rxn_hist": fh, "abs_diff": abs(q - fh),
                            "entropy_prod_light": lt.get("entropy_prod_light"), "T_L": t_l,
                            "ledger_csv_has_Q_light": "Q_light" in rows[0], "ledger_csv_last_row_matches": last_ok}
            out["light_ok"] = bool(abs(q - fh) <= LIGHT_CLOSURE_TOL
                                   and abs(float(lt["entropy_prod_light"]) + q / t_l) <= 1e-9 * max(1.0, abs(q))
                                   and "Q_light" in rows[0] and last_ok)
        else:
            out["light_ok"] = "Q_light" not in lt and not cfg.get("law_light")
    except Exception as e:
        out["light_error"] = repr(e)
        out["light_ok"] = False
    out["ok_without_light"] = out.get("ok", False)
    out["ok"] = bool(out.get("ok") and out["light_ok"])
    return out


def metrics_rows(rdir):
    return {int(r["step"]): r for r in csv.DictReader(open(pathlib.Path(rdir) / "metrics.csv"))}


MET_FIELDS = ("entropy_prod", "entropy_prod_light", "Q_light", "Q_cold", "Q_hot", "R_integrator", "flip_up_events",
              "flip_down_events", "xform_events", "xbreak_events", "U", "U_excited")


def light_summary(rdir, tp, start, xh, ci, light, t_l):
    """R5 from metrics.csv, rxn_hist xcnt and events.json (reads only)."""
    rdir = pathlib.Path(rdir)
    K = ci["K"]
    rows = metrics_rows(rdir)
    st = sorted(rows)
    a, b = start + tstep(tp.late[0]), start + tstep(tp.late[1])
    f = lambda r, k: float(r[k]) if k in r and r[k] != "" else 0.0
    out = {"late": {k: f(rows[b], k) - f(rows[a], k) for k in MET_FIELDS},
           "whole": {k: f(rows[st[-1]], k) - f(rows[st[0]], k) for k in MET_FIELDS}}
    for w in ("late", "whole"):
        v = out[w]
        v["sigma_env_split"] = {"total": v["entropy_prod"], "light": v["entropy_prod_light"],
                                "chemistry_and_vents": v["entropy_prod"] - v["entropy_prod_light"]}
    late_rows = [rows[s] for s in st if a < s <= b]
    counts = np.bincount(np.fromfile(rdir / "final_state" / "types.i32", "<i4"), minlength=K)
    out["excited_fraction_world_late"] = [float(np.mean([float(r[f"n_excited_t{t}"]) for r in late_rows]) / counts[t])
                                          if counts[t] else None for t in range(K)]
    far = E.zone_bins(Y.geometry())["far"]
    if xh is not None:
        wl = xwin(xh, a, b)
        ww = (xh["xcnt"][-1] - xh["xcnt"][0]).sum(1)
        names = ("flip_up", "flip_down", "coupled_form", "coupled_break")
        out["x_far_late"] = {n: int(wl[k][far].sum()) for k, n in enumerate(names)}
        out["x_all_late"] = {n: int(wl[k].sum()) for k, n in enumerate(names)}
        out["x_far_whole"] = {n: int(ww[k][far].sum()) for k, n in enumerate(names)}
        fu = out["x_far_late"]["flip_up"]
        out["branching_far_late_all_pairs"] = out["x_far_late"]["coupled_form"] / fu if fu else None
    ev = json.loads((rdir / "final_state" / "events.json").read_text()).get("excitation")
    sev = {}
    try:
        sev = json.loads((pathlib.Path(json.loads((rdir / "config.json").read_text())["state_dir"])
                          / "events.json").read_text()).get("excitation") or {}
    except Exception:
        pass
    if ev:
        nb = int(ev["nbins"])
        g = lambda e, k, shape: np.array(e.get(k, np.zeros(int(np.prod(shape)))), np.int64).reshape(shape)
        fl = g(ev, "xflip_cnt", (K, 2)) - (g(sev, "xflip_cnt", (K, 2)) if sev else 0)
        xf = g(ev, "xform_cnt", (K, K, nb)).sum((1, 2)) - (g(sev, "xform_cnt", (K, K, nb)).sum((1, 2)) if sev else 0)
        xb = g(ev, "xbreak_cnt", (K, K, nb)).sum((1, 2)) - (g(sev, "xbreak_cnt", (K, K, nb)).sum((1, 2)) if sev else 0)
        run_tau = (st[-1] - st[0]) / 1000.0
        out["per_type_whole"] = {str(t): {"flip_up": int(fl[t, 0]), "flip_down": int(fl[t, 1]),
                                          "coupled_form": int(xf[t]), "coupled_break": int(xb[t]),
                                          "branching": float(xf[t] / fl[t, 0]) if fl[t, 0] else None,
                                          "coupled_rate_per_atom_tau": float((xf[t] + xb[t]) / (counts[t] * run_tau))
                                          if counts[t] and run_tau else None} for t in range(K)}
    out["light"], out["T_L"] = bool(light), t_l
    return out


def final_excitation(rdir, ctx):
    """B4: the final-state snapshot (the only one with e): per type far unbonded / far / all atoms and excited."""
    fs = pathlib.Path(rdir) / "final_state"
    N = ctx.N
    pos = np.fromfile(fs / "pos.f64", "<f8").reshape(N, 2)
    bonds = np.fromfile(fs / "bonds.i32", "<i4").reshape(N, 4)
    e = np.fromfile(fs / "e.i8", "i1") != 0
    ty = ctx.types
    K = int(ty.max()) + 1
    far = Z.is_far(Z.vent_d(pos, ctx.L, ctx.vc))
    unb = (bonds >= 0).sum(1) == 0
    out = {}
    for name, sel in (("far_unbonded", far & unb), ("far", far), ("all", np.ones(N, bool))):
        out[name] = {"n": np.bincount(ty[sel], minlength=K).tolist(), "k": np.bincount(ty[sel & e], minlength=K).tolist()}
    out["step"] = json.loads((fs / "meta.json").read_text())["step"]
    return out


def summarise_run(job):
    """Everything the analysis needs from one run directory (a worker process; reads only): exp013's snapshot
    statistics (+ the near-vent ends), exp013's histogram summary, the ledger with the light line, R5 counters and
    the final-state excitation."""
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
        s = M.snap_stats(pos, bonds, ctx.types, ctx.L, ctx.vc, ci, ctx.Bt, valence, census=job.get("census", True))
        s.update(near_stats(pos, bonds, ctx.types, ctx.L, ctx.vc, ci, ctx.Bt))
        rows.append(s)
    S = {"id": pathlib.Path(rdir).name, "t": np.array(times, float), "snapshot_errors": errs,
         "counts": np.bincount(ctx.types, minlength=ci["K"])}
    for f in ("pair_far", "pair_near", "nt_far", "nt_near", "ends_in", "ends_ex", "eb_in", "eb_ex", "sat_far",
              "sat_all", "o2_bw", "o2_aw", "near_ends_in", "near_ends_ex", "near_eb_in", "near_eb_ex"):
        S[f] = np.array([r[f] for r in rows], float)
    S["prof_bonds"] = np.sum([r["prof_bonds"] for r in rows], 0)
    S["prof_scarce"] = np.sum([r["prof_scarce"] for r in rows], 0)
    S["series"] = [{**r["series"], "t": float(t)} for r, t in zip(rows, times)]
    S["hist"] = M.hist_summary(rdir, ci, tp, start / 1000.0)
    xh = xhist(rdir)
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    light = bool(cfg.get("law_light"))
    t_l = float((cfg.get("light") or {}).get("T_L", T_L)) if light else T_L
    S["ledger"] = ledger_check(rdir, state, light, xh)
    S["light"] = light_summary(rdir, tp, start, xh, ci, light, t_l)
    S["final_exc"] = final_excitation(rdir, ctx)
    S["config_errors"] = check_config({**job["rec"]}, rdir, t_l) if job.get("rec") else []
    try:
        S["steps_per_sec"] = json.loads((pathlib.Path(rdir) / "progress.json").read_text()).get("steps_per_sec")
        S["engine_median_steps_per_sec"] = Z.engine_sps(rdir)
    except Exception:
        S["steps_per_sec"] = None
    return S


# ============================================================================ statistics
def storage_stat(L9, L0, O9, O0, tp, z_thr, nsc):
    """Δ_s = mean_i ([L9 − O9] − [L0 − O0]); A2.2 AR(1) z (screen); floors (F6) relative to the O0 stock and in bonds
    with nsc = mean far scarce atoms per block snapshot in O0; R2 last-500 part (floors only, A5)."""
    L9, L0, O9, O0 = (np.asarray(x, float) for x in (L9, L0, O9, O0))
    dd = (L9 - O9) - (L0 - O0)
    r = M.ar1_sample(dd)
    base = float(O0.mean())
    nsc = float(nsc)
    rel = REL_FLOOR * base
    bond_pa = BOND_FLOOR / nsc if nsc > 0 else math.inf

    def floor_ok(x):
        return bool(x >= rel and nsc > 0 and x * nsc >= BOND_FLOOR)
    nl = int(round(tp.last_part / tp.block))
    rl = M.ar1_sample(dd[-nl:])
    means = {"L9": float(L9.mean()), "L0": float(L0.mean()), "O9": float(O9.mean()), "O0": base}
    r.update({"delta": r["mean"], "X9_L9_minus_O9": float((L9 - O9).mean()), "X0_L0_minus_O0": float((L0 - O0).mean()),
              "stock_means": means, "stock_means_in_bonds": {a: v * nsc for a, v in means.items()},
              "base_O0": base, "far_scarce_atoms_O0_mean": nsc,
              "rel_floor": rel, "bond_floor_bonds": BOND_FLOOR, "bond_floor_per_atom": bond_pa,
              "floor": max(rel, bond_pa), "delta_in_bonds": r["mean"] * nsc, "rel_floor_in_bonds": rel * nsc,
              "floor_in_bonds": max(rel, bond_pa) * nsc, "z_threshold": z_thr,
              "pass_rel_floor": bool(r["mean"] >= rel), "pass_bond_floor": bool(nsc > 0 and r["mean"] * nsc >= BOND_FLOOR),
              "pass_floor": floor_ok(r["mean"]), "pass_z": bool(r["z"] >= z_thr),
              "pass_z_uncorrected": bool(r["z_uncorrected"] >= z_thr),
              "last500": {"delta": rl["mean"], "delta_in_bonds": rl["mean"] * nsc, "n_blocks": rl["n"],
                          "z_descriptive": rl["z"], "z_uncorrected_descriptive": rl["z_uncorrected"],
                          "pass_floor": floor_ok(rl["mean"])},
              "min_detectable_delta": MDD_Z * r["se"], "min_detectable_delta_uncorrected": MDD_Z * r["se_uncorrected"],
              "min_detectable_delta_tcrit": M.t_for_z(z_thr, r["df"]) * r["se"] if r["df"] > 0 and z_thr > 0 else None,
              "blocks_dd": dd.tolist()})
    r["pass_full"] = bool(r["pass_floor"] and r["pass_z"])
    r["stores"] = bool(r["pass_full"] and r["last500"]["pass_floor"])
    return r


def replicate_stat(L9, L0, O9, O0, tp, nsc, sign1=1.0):
    """F2: the seed-2 replicate, entirely within seed 2: confirms iff Δ has the seed-1 sign and clears both floors
    (relative to the seed-2 O0 stock, and 10 bonds with the seed-2 O0 n_sc); no z."""
    r = storage_stat(L9, L0, O9, O0, tp, 0.0, nsc)
    r["same_sign"] = bool(np.sign(r["delta"]) == np.sign(sign1) and r["delta"] != 0)
    r["confirms"] = bool(r["same_sign"] and r["pass_rel_floor"] and r["pass_bond_floor"])
    r.pop("stores", None)
    r.pop("pass_full", None)
    r["note"] = "replicate: floors only (no z); last500 descriptive"
    return r


def org_contrast(a, b, base_arr, z_thr):
    d = np.asarray(a, float) - np.asarray(b, float)
    r = M.ar1_sample(d)
    base = float(np.mean(base_arr))
    delta = r["mean"] / abs(base) if base else float("nan")
    r.update({"delta": delta, "base": base, "z_threshold": z_thr, "delta_threshold": ORG_DELTA,
              "effect": bool(np.isfinite(delta) and abs(delta) >= ORG_DELTA and abs(r["z"]) >= z_thr),
              "effect_uncorrected": bool(np.isfinite(delta) and abs(delta) >= ORG_DELTA
                                         and abs(r["z_uncorrected"]) >= z_thr)})
    return r


def org_metric(s4, z_thr):
    """README decision [L9 − O9] (relative to O9) + F4 descriptive [L0 − O0] (relative to O0) and the interaction
    [L9 − O9] − [L0 − O0] (relative to O9, B7); attribution of an effect."""
    L9, L0, O9, O0 = (np.asarray(s4[a], float) for a in ARMS)
    dec = org_contrast(L9, O9, O9, z_thr)
    l0 = org_contrast(L0, O0, O0, z_thr)
    it = org_contrast(L9 - O9, L0 - O0, O9, z_thr)
    return {"decision_L9_minus_O9": dec, "L0_minus_O0": l0, "interaction": it, "effect": dec["effect"],
            "delta": dec["delta"], "z": dec["z"], "z_uncorrected": dec["z_uncorrected"], "n_eff": dec["n_eff"],
            "attribution": ("lock-mediated" if it["effect"] else "light-driven") if dec["effect"] else None,
            "means": {a: float(np.mean(s4[a])) for a in ARMS}}


ZONE_KEYS = {"far": {"nt": "nt_far", "O1": "ends_ex", "O3": "eb_ex", "O1_incl": "ends_in", "O3_incl": "eb_in"},
             "near": {"nt": "nt_near", "O1": "near_ends_ex", "O3": "near_eb_ex", "O1_incl": "near_ends_in",
                      "O3_incl": "near_eb_in"}}


def organisation(runs, ci, tp, z_thr, zone="far"):
    """O1/O3 standardised to O0's type fractions in the zone (F6), O2 (far only); decision versions exclude the
    storage-capable pairs (R6)."""
    zk = ZONE_KEYS[zone]
    at = {a: M.block_sum(runs[a]["t"], runs[a][zk["nt"]], tp) for a in ARMS}
    f0 = at["O0"].sum(0) / at["O0"].sum()
    out = {"zone": zone, "f0_O0_type_fractions": f0.tolist(),
           "type_fractions": {a: (at[a].sum(0) / at[a].sum()).tolist() for a in ARMS}}
    for name in ("O1", "O3", "O1_incl", "O3_incl"):
        s4, miss = {}, {}
        for a in ARMS:
            s4[a], miss[a] = M.std_blocks(at[a], M.block_sum(runs[a]["t"], runs[a][zk[name]], tp), f0)
        r = org_metric(s4, z_thr)
        r["missing_type_blocks"] = miss
        r["blocks"] = {a: np.asarray(s4[a]).tolist() for a in ARMS}
        out[name] = r
    if zone == "far":
        out["O2"] = org_metric({a: M.block_mean(runs[a]["t"], runs[a]["o2_bw"], tp) for a in ARMS}, z_thr)
        out["O2_atom_weighted"] = org_metric({a: M.block_mean(runs[a]["t"], runs[a]["o2_aw"], tp) for a in ARMS}, z_thr)
        out["effect_metrics"] = [m for m in ORG_METRICS if out[m]["effect"]]
        out["effect"] = bool(out["effect_metrics"])
        att = [out[m]["attribution"] for m in out["effect_metrics"]]
        out["attribution"] = (None if not att else "lock-mediated" if "lock-mediated" in att else "light-driven")
        out["attribution_by_metric"] = {m: out[m]["attribution"] for m in out["effect_metrics"]}
    return out


def dilute_check(fe, Estar, t_l=T_L, key="far_unbonded"):
    """F3 / B4 on one final-state snapshot: per type n, f = k/n against p*, SE = √(p*(1 − p*)/n); tested if n ≥ 100;
    fail iff |f − p*| > max(0.03, 3 SE) or > 0.1 (gross)."""
    ps = pstar(Estar, t_l)
    n, k = np.asarray(fe[key]["n"], float), np.asarray(fe[key]["k"], float)
    types, fail, gross = {}, [], []
    for t in range(len(ps)):
        se = math.sqrt(ps[t] * (1 - ps[t]) / n[t]) if n[t] > 0 else None
        f = float(k[t] / n[t]) if n[t] > 0 else None
        tested = bool(n[t] >= DIL_MIN_N)
        dev = None if f is None else f - float(ps[t])
        tol = max(DIL_ABS, DIL_SE_K * se) if se is not None else None
        ok_t = (not tested) or (abs(dev) <= tol and abs(dev) <= DIL_GROSS)
        types[str(t)] = {"n": int(n[t]), "k": int(k[t]), "f_obs": f, "p_star": float(ps[t]), "deviation": dev,
                         "se_binomial": se, "tolerance": tol, "tested": tested, "pass": bool(ok_t),
                         "gross": bool(tested and abs(dev) > DIL_GROSS)}
        if not ok_t:
            fail.append(t)
        if types[str(t)]["gross"]:
            gross.append(t)
    return {"key": key, "T_L": t_l, "types": types, "failing_types": fail, "gross_types": gross,
            "n_tested": sum(v["tested"] for v in types.values()), "fail": bool(fail)}


def profile_exc_check(exc_far, at_far_n, Estar, t_l=T_L):
    """Descriptive R5: time-averaged far excited fraction (all far atoms, rxn_hist profile) against p* with the B4
    tolerance (SE from the atom count in one sample: conservative, ignores time averaging)."""
    ps = pstar(Estar, t_l)
    out = {}
    for t in range(len(ps)):
        f = float(exc_far[t]) if np.isfinite(exc_far[t]) else None
        n = float(at_far_n[t])
        se = math.sqrt(ps[t] * (1 - ps[t]) / n) if n > 0 else None
        tol = max(DIL_ABS, DIL_SE_K * se) if se else None
        out[str(t)] = {"f_obs": f, "p_star": float(ps[t]), "deviation": None if f is None else f - float(ps[t]),
                       "within_tolerance": None if (f is None or tol is None) else bool(abs(f - ps[t]) <= tol),
                       "ratio_obs_over_pstar": None if f is None else f / float(ps[t])}
    return out


def bias_bound(per_type, Estar, t_l=T_L):
    """B4: measured coupled-event rate per atom / k_rad per type (the systematic deviation bound, relative)."""
    kr = k_rad(Estar, t_l)
    return {t: (v["coupled_rate_per_atom_tau"] / float(kr[int(t)]) if v.get("coupled_rate_per_atom_tau") is not None
                else None) for t, v in per_type.items()}


def decide_main(check_ok, stores, org):
    d = M.decide_main(check_ok, stores, org)
    d["action"] = ACTIONS[d["row"]]
    return d


def decide_ext(check_ok, stores, org):
    d = M.decide_ext(check_ok, stores, org)
    d["action"] = ACTIONS[d["row"]] if isinstance(d["row"], int) else MIXED_ACTION
    return d


def confirmed_stores(stores1, reps):
    """F2: storing = seed 1 stores AND the seed-2 replicate confirms. reps[c] = replicate dict or None (missing).
    Returns (confirmed {c: bool}, missing [c])."""
    conf, missing = {}, []
    for c, s in stores1.items():
        if not s:
            conf[c] = False
        elif reps.get(c) is None:
            conf[c] = None
            missing.append(c)
        else:
            conf[c] = bool(reps[c]["confirms"])
    return conf, missing


def assemble_decision(check_ok, stores1, reps, org, ext=False):
    conf, missing = confirmed_stores(stores1, reps)
    f = decide_ext if ext else decide_main
    if missing:
        prov = f(check_ok, {c: (True if v is None else v) for c, v in conf.items()}, org)
        return {"row": None, "why": f"seed-2 replicates missing for {missing}", "seed2_needed": missing,
                "provisional_if_all_confirm": prov, "seed1_storing": [c for c in stores1 if stores1[c]],
                "row1_would_fail": not check_ok}
    d = f(check_ok, conf, org)
    d["seed1_storing"] = [c for c in stores1 if stores1[c]]
    d["replicate_confirmed"] = [c for c in conf if conf[c]]
    d["replicate_failed"] = [c for c in stores1 if stores1[c] and not conf[c]]
    return d


def pilot_stop(per):
    """B10. per[c] = {"exc_L": {t: f}, "exc_O": {t: f}, "cf_L9": n, "cf_O9": n} over the primary-pair types."""
    no_reach, no_conv = [], []
    for c, v in per.items():
        reach = any((v["exc_L"][t] or 0.0) >= STOP_EXC_RATIO * (v["exc_O"][t] or 0.0) and (v["exc_L"][t] or 0.0) > 0
                    for t in v["exc_L"])
        if not reach:
            no_reach.append(c)
        if v["cf_L9"] <= v["cf_O9"]:
            no_conv.append(c)
    n = len(per)
    stop_a, stop_b = n == len(PILOT) and len(no_reach) == n, n == len(PILOT) and len(no_conv) == n
    return {"light_not_reaching": no_reach, "conversion_not_rising": no_conv, "stop_light": stop_a,
            "stop_conversion": stop_b, "stop": bool(stop_a or stop_b)}


# ============================================================================ per chemistry
def analyse_chem(chem, ci, runs, tp, z_s, z_o, t_l=T_L):
    out = {"chem": chem, "pairs": [list(p) for p in ci["pairs"]], "primary": list(ci["pairs"][0]),
           "scarce": ci["scarce"], "z_store_threshold": z_s, "z_org_threshold": z_o, "definitions": DEFINITIONS}
    pair_res, blk = [], {}
    for p in range(len(ci["pairs"])):
        sc = ci["scarce"][p]
        nsc = M.mean_count(runs["O0"], "nt_far", sc, tp)          # F6: O0
        b = {a: M.block_mean(runs[a]["t"], M.stock_snap(runs[a], p, ci), tp) for a in ARMS}
        blk[p] = b
        r = storage_stat(b["L9"], b["L0"], b["O9"], b["O0"], tp, z_s, nsc)
        r.update(pair=list(ci["pairs"][p]), scarce_type=sc, role="primary" if p == 0 else "secondary (descriptive)",
                 far_pair_bonds_mean={a: float(np.asarray(runs[a]["pair_far"], float)[M.bmask(runs[a], tp), p].mean())
                                      for a in ARMS},
                 far_scarce_atoms_mean={a: M.mean_count(runs[a], "nt_far", sc, tp) for a in ARMS},
                 blocks={a: b[a].tolist() for a in ARMS})
        pair_res.append(r)
    out["storage"], out["secondary"], out["stores"] = pair_res[0], pair_res[1:], pair_res[0]["stores"]
    out["organisation"] = organisation(runs, ci, tp, z_o, "far")
    out["organises"] = out["organisation"]["effect"]
    out["organisation_attribution"] = out["organisation"]["attribution"]
    h9 = runs["L9"].get("hist")
    far_cf = int(h9["far_cf_total"][0]) if h9 else None
    out["null_mode"] = M.null_mode(out["stores"], far_cf, pair_res[0]["far_pair_bonds_mean"]["L9"])
    out["null_mode_inputs"] = {"far_coupled_primary_forms_L9_whole_run": far_cf,
                               "far_primary_bonds_L9_mean": pair_res[0]["far_pair_bonds_mean"]["L9"]}
    fl = {"storage": M.ar1_flags(pair_res[0])}
    fl.update({m: M.ar1_flags(out["organisation"][m]["decision_L9_minus_O9"]) for m in ORG_METRICS})
    out["ar1_flags"] = fl
    out["rho_clipped"] = [k for k, v in fl.items() if v["rho_clipped"]]
    out["neff_floored"] = [k for k, v in fl.items() if v["neff_floored"]]
    out["zero_variance"] = [k for k, v in fl.items() if v["degenerate_zero_variance"]]
    # row 1 inputs
    out["ledger"] = {a: runs[a]["ledger"] for a in ARMS}
    out["ledger_ok"] = all(runs[a]["ledger"]["ok"] for a in ARMS)
    out["config_errors"] = {a: runs[a].get("config_errors") for a in ARMS if runs[a].get("config_errors")}
    out["config_ok"] = not out["config_errors"]
    out["snapshot_errors"] = {a: runs[a]["snapshot_errors"] for a in ARMS if runs[a]["snapshot_errors"]}
    Es = ci["Estar"]
    out["dilute_check_L0"] = dilute_check(runs["L0"]["final_exc"], Es, t_l) if runs["L0"].get("final_exc") else None
    out["dilute_ok"] = bool(out["dilute_check_L0"] is not None and not out["dilute_check_L0"]["fail"])
    out["check_ok"] = bool(out["ledger_ok"] and out["config_ok"] and not out["snapshot_errors"] and out["dilute_ok"])
    # R5
    r5 = {"p_star": pstar(Es, t_l).tolist(), "k_rad_per_tau": k_rad(Es, t_l).tolist()}
    sel_types = sorted({t for pr in ci["pairs"] for t in pr})
    r5["excited_fraction"] = {}
    for a in ARMS:
        hs = runs[a].get("hist")
        if not hs:
            continue
        r5["excited_fraction"][a] = {z: {str(t): float(hs["exc"][z][t]) for t in range(ci["K"])}
                                     for z in ("far_late", "far_all", "core_late", "core_all")}
        r5["excited_fraction"][a]["world_late"] = runs[a]["light"]["excited_fraction_world_late"]
        nfar = np.asarray(runs[a]["nt_far"], float)[M.bmask(runs[a], tp)].mean(0)
        r5["excited_fraction"][a]["far_late_vs_pstar"] = profile_exc_check(hs["exc"]["far_late"], nfar, Es, t_l)
    if all(a in r5["excited_fraction"] for a in ARMS):
        L = lambda t: 0.5 * sum(r5["excited_fraction"][a]["far_late"][str(t)] for a in ("L9", "L0"))
        O = lambda t: 0.5 * sum(r5["excited_fraction"][a]["far_late"][str(t)] for a in ("O9", "O0"))
        r5["far_excited_ratio_L_over_O_pair_types"] = {str(t): (L(t) / O(t) if O(t) > 0 else None) for t in sel_types}
    r5["dilute_check_L9_descriptive"] = dilute_check(runs["L9"]["final_exc"], Es, t_l) if runs["L9"].get("final_exc") else None
    r5["flips_and_coupled"] = {a: {k: runs[a]["light"].get(k) for k in
                                   ("x_far_late", "x_all_late", "x_far_whole", "branching_far_late_all_pairs",
                                    "per_type_whole")} for a in ARMS}
    for a in LIGHT_ARMS:
        pt = runs[a]["light"].get("per_type_whole")
        if pt:
            r5["flips_and_coupled"][a]["bias_bound_rel"] = bias_bound(pt, Es, t_l)
    r5["coupled_primary"] = {}
    for a in ARMS:
        hs = runs[a].get("hist")
        if hs:
            c = M.coupled_stat(hs["units"][0], seed=BOOT_SEED)
            c["far_coupled_forms_whole_run"] = hs["far_cf_total"][0]
            fu = runs[a]["light"].get("x_far_late", {}).get("flip_up")
            c["branching_far_late_primary_per_far_flip_up"] = c.get("coupled_forms", 0) / fu if fu else None
            r5["coupled_primary"][a] = c
    r5["S100"] = {}
    for a in ARMS:
        ser = runs[a]["series"]
        st = Z.s_stat(Z.survival_windows(ser, tp, Z.tracking(ser)), seed=BOOT_SEED, nboot=N_BOOT)
        st.pop("pass", None)
        r5["S100"][a] = st
    r5["census"] = {a: M.census_stat(runs[a]["series"]) for a in ARMS}
    r5["sigma_env_split"] = {a: {w: runs[a]["light"][w]["sigma_env_split"] for w in ("late", "whole")} for a in ARMS}
    r5["Q_light"] = {a: {w: runs[a]["light"][w]["Q_light"] for w in ("late", "whole")} for a in ARMS}
    out["R5"] = r5
    # descriptive
    d = {}
    sc0 = ci["scarce"][0]
    ws = {a: M.block_mean(runs[a]["t"], M.ratio(runs[a]["pair_far"][:, 0] + runs[a]["pair_near"][:, 0],
                                                 runs[a]["nt_far"][:, sc0] + runs[a]["nt_near"][:, sc0]), tp)
          for a in ARMS}
    n_all = float(runs["O0"]["counts"][sc0])
    wst = storage_stat(ws["L9"], ws["L0"], ws["O9"], ws["O0"], tp, z_s, n_all)
    d["whole_world_stock"] = {k: wst[k] for k in ("delta", "delta_in_bonds", "z", "z_uncorrected", "stock_means",
                                                  "stock_means_in_bonds", "X9_L9_minus_O9", "X0_L0_minus_O0")}
    d["whole_world_stock"]["scarce_atoms"] = n_all
    on = organisation(runs, ci, tp, z_o, "near")
    d["near_vent_organisation"] = {m: {k: on[m][k] for k in ("delta", "z", "z_uncorrected", "attribution", "means")}
                                   | {"L0_minus_O0": {k: on[m]["L0_minus_O0"][k] for k in ("delta", "z")},
                                      "interaction": {k: on[m]["interaction"][k] for k in ("delta", "z")},
                                      "effect_if_decision_rule": on[m]["effect"]}
                                   for m in ("O1", "O3", "O1_incl", "O3_incl")}
    d["L0_minus_O0_organisation"] = {m: {k: out["organisation"][m]["L0_minus_O0"][k] for k in ("delta", "z", "effect")}
                                     for m in ORG_METRICS}
    d["valence_saturation"] = {}
    for a in ARMS:
        S = runs[a]
        d["valence_saturation"][a] = {str(t): {"far": float(S["sat_far"][:, t].sum() / max(S["nt_far"][:, t].sum(), 1)),
                                               "all": float(S["sat_all"][:, t].sum() / (S["counts"][t] * len(S["t"])))
                                               if S["counts"][t] else None, "valence": ci["valence"][t]}
                                      for t in sel_types}
    geo = Y.geometry()
    d["stock_profile"] = {"d": geo["d"].tolist(),
                          **{a: M.ratio(runs[a]["prof_bonds"], runs[a]["prof_scarce"]).tolist() for a in ARMS}}
    d["steps_per_sec"] = {a: runs[a].get("steps_per_sec") for a in ARMS}
    out["descriptive"] = d
    return out


def chem_summary(pc):
    st, org = pc["storage"], pc["organisation"]
    dl = pc.get("dilute_check_L0") or {}
    return {"pair": pc["primary"], "scarce_type": pc["scarce"][0], "stores_seed1": pc["stores"],
            "null_mode": pc["null_mode"], "delta": st["delta"], "delta_in_bonds": st["delta_in_bonds"], "z": st["z"],
            "z_uncorrected": st["z_uncorrected"], "rho_hat": st["rho_hat"], "n_eff": st["n_eff"],
            "floor": st["floor"], "floor_in_bonds": st["floor_in_bonds"], "pass_rel_floor": st["pass_rel_floor"],
            "pass_bond_floor": st["pass_bond_floor"], "pass_z": st["pass_z"],
            "last500_in_bonds": st["last500"]["delta_in_bonds"], "last500_pass_floor": st["last500"]["pass_floor"],
            "X9_L9_minus_O9": st["X9_L9_minus_O9"], "X0_L0_minus_O0": st["X0_L0_minus_O0"],
            "far_primary_bonds_mean": st["far_pair_bonds_mean"], "far_scarce_atoms_O0": st["far_scarce_atoms_O0_mean"],
            "org_effects": org["effect_metrics"], "org_attribution": org["attribution"],
            "org": {m: {"delta": org[m]["delta"], "z": org[m]["z"], "z_uncorrected": org[m]["z_uncorrected"],
                        "interaction_delta": org[m]["interaction"]["delta"], "interaction_z": org[m]["interaction"]["z"]}
                    for m in ORG_METRICS},
            "dilute_check_failing_types": dl.get("failing_types"), "check_ok": pc["check_ok"],
            "replicate": pc.get("replicate_summary"),
            "rho_clipped": pc["rho_clipped"], "neff_floored": pc["neff_floored"], "zero_variance": pc["zero_variance"]}


# ============================================================================ analyze
def chem_jobs(chem, root, seed=1, tp=TP_MAIN, census=True):
    ci = ci_full(chem)
    jobs = []
    for arm in ARMS:
        r = arm_run(arm, chem, seed)
        jobs.append({"rdir": str(pathlib.Path(root) / r["id"]), "state": r["state"], "ci": ci, "tp": tp,
                     "start_step": START_STEP, "census": census, "arm": arm, "chem": chem, "seed": seed,
                     "rec": {k: r[k] for k in ("arm", "chem", "seed", "state", "light", "src13", "start_step")}})
    return ci, jobs


def load_chems(chems, root, jobs_n, seed=1, tp=TP_MAIN):
    root = pathlib.Path(root)
    have, missing, todo, cis = {}, {}, [], {}
    for c in chems:
        miss = [arm_run(a, c, seed)["id"] for a in ARMS if not is_done(arm_run(a, c, seed), root)]
        if miss:
            missing[c] = miss
            continue
        cis[c], js = chem_jobs(c, root, seed, tp)
        todo += js
    res = {}
    if todo:
        pool = None
        if jobs_n > 1:
            import exp014 as _mod
            try:
                pool = cf.ProcessPoolExecutor(max_workers=min(jobs_n, len(todo)))
            except (OSError, PermissionError) as e:
                print(f"process pool unavailable ({e}); summarising serially", flush=True)
        if pool is not None:
            with pool as ex:
                for j, s in zip(todo, ex.map(_mod.summarise_run, todo)):
                    res[(j["chem"], j["arm"])] = s
        else:
            for j in todo:
                res[(j["chem"], j["arm"])] = summarise_run(j)
    for c in cis:
        have[c] = (cis[c], {a: res[(c, a)] for a in ARMS})
    return have, missing


def smoke_flags(root=None):
    p = (root or SMOKE_DIR) / "smoke.json"
    if not p.exists():
        return {"present": False}
    try:
        s = json.loads(p.read_text())
        return {"present": True, "reuse_reproduces": bool(s["reuse"]["identical"]),
                "light_ledger_ok": bool(s["light"]["ok"]), "equilibrium_ok": bool(s["equilibrium"]["pass"]),
                "pass": bool(s["pass"])}
    except Exception as e:
        return {"present": True, "error": repr(e), "pass": False}


def replicates(chems, root, jobs, tp, seeds1):
    """F2: seed-2 replicate stats for the chemistries whose four seed-2 runs are done."""
    out = {}
    have, missing = load_chems(chems, root, jobs, seed=2, tp=tp)
    for c, (ci, runs) in have.items():
        sc = ci["scarce"][0]
        b = {a: M.block_mean(runs[a]["t"], M.stock_snap(runs[a], 0, ci), tp) for a in ARMS}
        r = replicate_stat(b["L9"], b["L0"], b["O9"], b["O0"], tp, M.mean_count(runs["O0"], "nt_far", sc, tp),
                           seeds1.get(c, 1.0))
        r["ledger_ok"] = all(runs[a]["ledger"]["ok"] for a in ARMS)
        r["config_errors"] = {a: runs[a]["config_errors"] for a in ARMS if runs[a]["config_errors"]}
        r["far_scarce_atoms_O0s2_mean"] = r["far_scarce_atoms_O0_mean"]
        out[c] = r
    return out, missing


def cmd_analyze(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    zs6, zo6 = M.z_store_thr(len(MAIN)), M.z_org_thr(len(MAIN))
    n12 = len(MAIN) + len(EXTENSION)
    zs12, zo12 = M.z_store_thr(n12), M.z_org_thr(n12)
    doc = {"id": "exp-014", "analysis_git_commit": X.git_commit(), "created": X.now_iso(), "definitions": DEFINITIONS,
           "constants": {"T_L": T_L, "REL_FLOOR": REL_FLOOR, "BOND_FLOOR": BOND_FLOOR, "Z_STORE_6": zs6, "Z_ORG_6": zo6,
                         "Z_STORE_12": zs12, "Z_ORG_12": zo12, "ORG_DELTA": ORG_DELTA, "DILUTE": [DIL_ABS, DIL_SE_K,
                                                                                                  DIL_GROSS, DIL_MIN_N],
                         "N_BOOT": N_BOOT, "BOOT_SEED": BOOT_SEED, "time_plan": dataclasses.asdict(tp)}}
    have, missing = load_chems(MAIN, root, jobs, tp=tp)
    doc["main_missing"] = {str(c): v for c, v in missing.items()}
    per = {c: analyse_chem(c, ci, runs, tp, zs6, zo6) for c, (ci, runs) in have.items()}
    sm = smoke_flags()
    check_ok = bool(per and all(per[c]["check_ok"] for c in per) and sm.get("pass") is True)
    doc["row1_checks"] = {"smoke": sm, "per_chemistry": {str(c): {
        "ledger_ok": per[c]["ledger_ok"], "config_ok": per[c]["config_ok"],
        "snapshot_ok": not per[c]["snapshot_errors"], "dilute_ok": per[c]["dilute_ok"],
        "dilute_failing_types": (per[c]["dilute_check_L0"] or {}).get("failing_types")} for c in per},
        "pass": check_ok}
    stores1 = {c: per[c]["stores"] for c in per}
    storing1 = [c for c in MAIN if stores1.get(c)]
    reps, rmiss = replicates(storing1, root, jobs, tp, {c: 1.0 for c in storing1}) if storing1 else ({}, {})
    for c in per:
        if c in reps:
            per[c]["replicate"] = reps[c]
            per[c]["replicate_summary"] = {k: reps[c][k] for k in ("delta", "delta_in_bonds", "floor_in_bonds",
                                                                    "pass_rel_floor", "pass_bond_floor", "same_sign",
                                                                    "confirms", "ledger_ok")}
    rep_checks_ok = all(r["ledger_ok"] and not r["config_errors"] for r in reps.values())
    doc["seed2"] = {"needed": storing1, "done": sorted(reps), "missing": {str(c): v for c, v in rmiss.items()},
                    "checks_ok": rep_checks_ok}
    doc["per_chemistry"] = {str(c): per[c] for c in per}
    doc["summary"] = {str(c): chem_summary(per[c]) for c in per}
    if missing:
        doc["decision"] = {"row": None, "why": f"main set incomplete: missing {sorted(missing)}",
                           "row1_would_fail": not check_ok}
    else:
        dm = assemble_decision(check_ok and rep_checks_ok, stores1, {c: reps.get(c) for c in MAIN},
                               {c: per[c]["organises"] for c in MAIN})
        doc["decision"] = dm
        if dm.get("row") == 4:
            hx, mx = load_chems(EXTENSION, root, jobs, tp=tp)
            doc["extension_missing"] = {str(c): v for c, v in mx.items()}
            if mx:
                dm["next"] = "run --set ext, then analyze again"
            else:
                per12 = {c: analyse_chem(c, ci, runs, tp, zs12, zo12) for c, (ci, runs) in {**have, **hx}.items()}
                ck12 = bool(all(per12[c]["check_ok"] for c in per12) and sm.get("pass") is True)
                s12 = {c: per12[c]["stores"] for c in per12}
                st12 = [c for c in s12 if s12[c]]
                reps12, rm12 = replicates(st12, root, jobs, tp, {c: 1.0 for c in st12}) if st12 else ({}, {})
                doc["seed2"]["needed_extension"] = st12
                doc["seed2"]["missing_extension"] = {str(c): v for c, v in rm12.items()}
                ok12 = all(r["ledger_ok"] and not r["config_errors"] for r in reps12.values())
                dx = assemble_decision(ck12 and ok12, s12, {c: reps12.get(c) for c in per12},
                                       {c: per12[c]["organises"] for c in per12}, ext=True)
                st = {c for c in per12 if s12[c]}
                doc["extension"] = {"per_chemistry": {str(c): per12[c] for c in per12},
                                    "summary": {str(c): chem_summary(per12[c]) for c in per12},
                                    "row1_pass": ck12, "decision": dx,
                                    "storers_vs_non_storers": {"storers": sorted(st), "non_storers": sorted(set(per12) - st)}}
    doc["seconds"] = round(time.time() - t0, 1)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    try:
        plots(per, out_dir / "media", tp)
    except Exception as e:
        print(f"plots failed: {e}")
    print(json.dumps(M.strip({k: doc.get(k) for k in ("decision", "row1_checks", "seed2", "summary", "main_missing")}),
                     indent=1, default=float)[:8000])
    return doc


def cmd_analyze_pilot(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    have, missing = load_chems(PILOT, root, jobs, tp=tp)
    doc = {"id": "exp-014", "analysis": "pilot (README 'Pilot and stopping rule')", "created": X.now_iso(),
           "analysis_git_commit": X.git_commit(), "missing": {str(c): v for c, v in missing.items()},
           "definitions": DEFINITIONS, "per_chemistry": {}}
    stop_in = {}
    for c, (ci, runs) in have.items():
        pt = sorted(set(ci["pairs"][0]))
        ex = {a: runs[a]["hist"]["exc"] for a in ARMS}
        b = {a: M.block_mean(runs[a]["t"], M.stock_snap(runs[a], 0, ci), tp) for a in ARMS}
        nsc = M.mean_count(runs["O0"], "nt_far", ci["scarce"][0], tp)
        r3 = storage_stat(b["L9"], b["L0"], b["O9"], b["O0"], tp, Z_STORE, nsc)
        exc_L = {t: 0.5 * (float(ex["L9"]["far_all"][t]) + float(ex["L0"]["far_all"][t])) for t in pt}
        exc_O = {t: 0.5 * (float(ex["O9"]["far_all"][t]) + float(ex["O0"]["far_all"][t])) for t in pt}
        h9, o9 = runs["L9"]["hist"], runs["O9"]["hist"]
        stop_in[c] = {"exc_L": exc_L, "exc_O": exc_O, "cf_L9": h9["far_cf_total"][0], "cf_O9": o9["far_cf_total"][0]}
        doc["per_chemistry"][str(c)] = {
            "primary_pair": list(ci["pairs"][0]), "scarce_type": ci["scarce"][0],
            "ledger": {a: runs[a]["ledger"] for a in ARMS}, "ledger_ok": all(runs[a]["ledger"]["ok"] for a in ARMS),
            "config_errors": {a: runs[a]["config_errors"] for a in ARMS if runs[a]["config_errors"]},
            "far_excited_fraction_pair_types": {
                "p_star": {str(t): float(pstar(ci["Estar"])[t]) for t in pt},
                **{a: {w: {str(t): float(ex[a][w][t]) for t in pt} for w in ("far_all", "far_late")} for a in ARMS},
                "L_mean_far_all": {str(t): v for t, v in exc_L.items()},
                "O_mean_far_all": {str(t): v for t, v in exc_O.items()},
                "ratio_L_over_O": {str(t): (exc_L[t] / exc_O[t] if exc_O[t] > 0 else None) for t in pt}},
            "far_coupled_primary_forms": {a: {"whole_run": runs[a]["hist"]["far_cf_total"][0],
                                              "late_window": runs[a]["hist"]["far_cf_late"][0],
                                              "by_500tau": runs[a]["hist"]["far_cf_by_500"][0]} for a in ("L9", "O9")},
            "steps_per_sec": {a: runs[a].get("steps_per_sec") for a in ARMS},
            "power": {"block_SE_of_delta": r3["se"], "block_SE_uncorrected": r3["se_uncorrected"],
                      "rho_hat": r3["rho_hat"], "n_eff": r3["n_eff"], "neff_floored": r3["neff_floored"],
                      "min_detectable_delta_z3.5": r3["min_detectable_delta"],
                      "min_detectable_delta_in_bonds": r3["min_detectable_delta"] * nsc,
                      "far_scarce_atoms_O0_mean": nsc, "floor": r3["floor"], "floor_in_bonds": r3["floor_in_bonds"],
                      "mdd_exceeds_floor": bool(r3["min_detectable_delta"] > r3["floor"]),
                      "note": "Δ_s itself is not computed or reported in the pilot (SE and ρ̂ only)"}}
    doc["stop_rule"] = pilot_stop(stop_in) if stop_in else None
    doc["stop"] = bool(doc["stop_rule"] and doc["stop_rule"]["stop"])
    doc["verdict"] = ("incomplete pilot" if missing else
                      ("STOP and diagnose before the main set" if doc["stop"] else
                       "continue: run the main set unchanged"))
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(M.strip(doc), indent=1, default=float))
    print(json.dumps(M.strip(doc), indent=1, default=float)[:6000])
    return doc


def plots(per, media, tp):
    if not per:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    col = {"L9": "tab:red", "L0": "tab:orange", "O9": "0.2", "O0": "0.6"}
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
        r5 = per[c]["R5"]
        K = len(r5["p_star"])
        ax.plot(range(K), r5["p_star"], "k_", ms=14, label="p* = 1/(1+e^{E*/T_L})")
        for a in ARMS:
            ef = r5["excited_fraction"].get(a)
            if ef:
                ax.plot(range(K), [ef["far_late"][str(t)] for t in range(K)], "o", color=col[a], ms=4, label=a)
        ax.set_title(f"c{c}: far excited fraction per type", fontsize=8)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(media / "excited_fraction.png", dpi=110)
    plt.close(fig)


# ============================================================================ smoke (GPU)
def run_engine(r, out, rid, steps, hist_every=SMOKE_HIST_EVERY, snap_every=SMOKE_SNAP_EVERY):
    shutil.rmtree(out / rid, ignore_errors=True)
    cmd = engine_cmd(r, out=out, run_id_=rid, steps=steps, hist_every=hist_every, snap_every=snap_every)
    t0 = time.time()
    with open(out / f"{rid}.log", "w") as lf:
        rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
    if rc:
        raise SystemExit(f"engine failed ({rid}), see {out / (rid + '.log')}")
    return time.time() - t0


def run_batch(specs, out, steps):
    """Concurrent engine runs: specs = [(record, run id)]; returns wall seconds."""
    t0 = time.time()
    procs = []
    for r, rid in specs:
        shutil.rmtree(out / rid, ignore_errors=True)
        lf = open(out / f"{rid}.log", "w")
        procs.append((rid, subprocess.Popen(engine_cmd(r, out=out, run_id_=rid, steps=steps,
                                                       hist_every=SMOKE_HIST_EVERY, snap_every=SMOKE_SNAP_EVERY),
                                            stdout=lf, stderr=subprocess.STDOUT), lf))
    for rid, p, lf in procs:
        p.wait()
        lf.close()
        if p.returncode:
            raise SystemExit(f"engine failed ({rid}), see {out / (rid + '.log')}")
    return time.time() - t0


def compare_csv(new, ref, steps, ignore=("steps_per_sec",)):
    """F1/B1: rows of two CSVs at the given steps, every common column but `ignore`, as strings (the engine writes
    shortest round-trip floats, so string equality is bit equality)."""
    def load(p):
        rows = list(csv.reader(open(p)))
        h = rows[0]
        return h, {int(r[0]): r for r in rows[1:]}
    hn, rn = load(new)
    hr, rr = load(ref)
    cols = [c for c in hn if c in hr and c not in ignore]
    mism, miss = [], []
    for s in steps:
        if s not in rn or s not in rr:
            miss.append(s)
            continue
        for c in cols:
            a, b = rn[s][hn.index(c)], rr[s][hr.index(c)]
            if a != b:
                mism.append({"step": s, "column": c, "new": a, "ref": b})
    return {"n_steps": len(steps), "n_columns": len(cols), "columns": cols, "missing_steps": miss,
            "extra_columns_new": [c for c in hn if c not in hr], "extra_columns_ref": [c for c in hr if c not in hn],
            "mismatches": mism[:20], "n_mismatches": len(mism),
            "identical": bool(not mism and not miss and steps and cols)}


def compared_values(new, ref, steps, cols=("U", "U_booked", "Q_cold", "Q_hot", "R_integrator", "entropy_prod",
                                           "n_bonds", "flip_up_events", "flip_down_events", "xform_events")):
    rn, rr = metrics_rows(new.parent), metrics_rows(ref.parent)
    return [{"step": s, "new": {c: rn[s].get(c) for c in cols}, "ref": {c: rr[s].get(c) for c in cols}}
            for s in steps if s in rn and s in rr]


def config_equal_to_ref(new_dir, ref_dir):
    """F1: E* and ΔG used by the engine equal exp-013's exactly and after the f32 cast; laws and G1, arm, G_x."""
    a = json.loads((pathlib.Path(new_dir) / "config.json").read_text())
    b = json.loads((pathlib.Path(ref_dir) / "config.json").read_text())
    ea, eb = np.array(a["excitation"]["Estar"], float), np.array(b["excitation"]["Estar"], float)
    da, db = np.array(a["kinetic_lock"]["dG"], float), np.array(b["kinetic_lock"]["dG"], float)
    out = {"Estar_equal": bool(np.array_equal(ea, eb)),
           "Estar_f32_equal": bool(np.array_equal(ea.astype(np.float32), eb.astype(np.float32))),
           "dG_equal": bool(np.array_equal(da, db)),
           "dG_f32_equal": bool(np.array_equal(da.astype(np.float32), db.astype(np.float32))),
           "same": {k: [a.get(k), b.get(k)] for k in ("spec_version", "law_excitation", "law_kinetic_lock", "run_seed",
                                                       "start_step", "state_dir")},
           "lock": [{k: a["kinetic_lock"].get(k) for k in ("G1", "arm", "dG_source")},
                    {k: b["kinetic_lock"].get(k) for k in ("G1", "arm", "dG_source")}],
           "G_x": [a["excitation"]["G_x"], b["excitation"]["G_x"]], "law_light": a.get("law_light")}
    out["ok"] = bool(out["Estar_equal"] and out["Estar_f32_equal"] and out["dG_equal"] and out["dG_f32_equal"]
                     and out["lock"][0] == out["lock"][1] and out["G_x"][0] == out["G_x"][1]
                     and all(v[0] == v[1] for k, v in out["same"].items() if k != "state_dir")
                     and out["same"]["state_dir"][0] == out["same"]["state_dir"][1] and not a.get("law_light"))
    return out


def equilibrium_eval(on_dir, off_dir, ref_run, Estar, window_tau=SMOKE_TAU, k=EQ_K):
    """B2 (a)–(c) on the T_L = 1 run and its light-off twin, against the light-off E9 equilibrium reference."""
    on_dir, off_dir = pathlib.Path(on_dir), pathlib.Path(off_dir)
    ho, hf = Z.final_hashes(on_dir), Z.final_hashes(off_dir)
    po = json.loads((on_dir / "progress.json").read_text())["latest"]
    pf = json.loads((off_dir / "progress.json").read_text())["latest"]
    rows = metrics_rows(on_dir)
    st = sorted(rows)
    g = lambda k: float(rows[st[-1]][k]) - float(rows[st[0]][k])
    sig = g("entropy_prod")
    up, down = g("flip_up_events"), g("flip_down_events")
    q = float(po.get("Q_light", float("nan")))
    sigma_q = max(Estar) * math.sqrt(max(up + down, 0.0))
    ref = metrics_rows(ref_run)
    rs = [s for s in sorted(ref) if s >= START_STEP + tstep(TP_MAIN.late[0])]
    w = tstep(window_tau)
    incs = [float(ref[s + w]["entropy_prod"]) - float(ref[s]["entropy_prod"]) for s in rs[::int(w // 1000)]
            if s + w in ref]
    mu, sd = float(np.mean(incs)), float(np.std(incs, ddof=1))
    a_ok = bool(ho == hf and abs(float(po["entropy_prod"]) - float(pf["entropy_prod"])) <= 1e-9 * max(1.0, abs(float(pf["entropy_prod"]))))
    b_ok = bool(np.isfinite(q) and abs(q) <= k * sigma_q) if sigma_q > 0 else bool(q == 0.0)
    c_ok = bool(abs(sig - mu) <= k * sd)
    return {"a_same_as_light_off": {"ok": a_ok, "hashes_on": ho, "hashes_off": hf,
                                    "entropy_prod_on": po["entropy_prod"], "entropy_prod_off": pf["entropy_prod"]},
            "b_net_light_uptake": {"ok": b_ok, "Q_light": q, "flip_up": up, "flip_down": down,
                                   "bound": k * sigma_q, "Estar_max": max(Estar)},
            "c_sigma_env": {"ok": c_ok, "sigma_env_20tau": sig, "ref_mean": mu, "ref_sd": sd, "ref_n_windows": len(incs),
                            "band": [mu - k * sd, mu + k * sd], "R_integrator_20tau": g("R_integrator"),
                            "entropy_prod_light": po.get("entropy_prod_light"),
                            "note": "Σ_env ≠ 0 at equilibrium: the integrator residual R is booked as bath heat (B2)"},
            "pass": bool(a_ok and b_ok and c_ok)}


def cmd_smoke():
    """README preconditions with F1 and B1/B2, on chemistry 1003, 20 τ each:
    (1) reuse: light off reproduces exp-013-c1003-D9 (B1);  (2) light on: ledger closes with Q_light, config carries
    the light block (L9 and L0);  (3) equilibrium: light on at T_L = 1, T_v = 1 (B2);  plus determinism under 4
    concurrent jobs, continuation 10 + 10 τ, throughput (B11) and the analysis pipeline on the smoke runs."""
    out = SMOKE_DIR
    (out / "exports").mkdir(parents=True, exist_ok=True)
    chem, steps = SMOKE_CHEM, tstep(SMOKE_TAU)
    for a in ARMS:
        if not (export_dir(a, chem) / "meta.json").exists():
            raise SystemExit("exports missing: run `build` first")
    ref_main = RUNS / f"exp-013-c{chem}-D9"
    ref_e9 = RUNS / f"exp-013-c{chem}-E9"
    for p in (ref_main / "metrics.csv", EXP013_SMOKE_D9 / "final_state" / "meta.json",
              ref_e9 / "final_state" / "meta.json"):
        if not p.exists():
            raise SystemExit(f"missing exp-013 evidence {p}")
    ci = ci_full(chem)
    rep = {"chem": chem, "steps": steps, "tau": SMOKE_TAU, "git_commit": X.git_commit(),
           "engine_binary_mtime": time.ctime(BIN.stat().st_mtime), "checks": {}}
    ck = rep["checks"]
    rec = lambda arm, seed=1: {**arm_run(arm, chem, seed), "start_step": START_STEP}
    # (1) reuse reproduction (B1)
    run_engine(rec("O9"), out, "O9", steps)
    h_new, h_ref = Z.final_hashes(out / "O9"), Z.final_hashes(EXP013_SMOKE_D9)
    st = [START_STEP + 1000 * k for k in range(SMOKE_TAU + 1)]
    mc = compare_csv(out / "O9" / "metrics.csv", ref_main / "metrics.csv", st)
    lc = compare_csv(out / "O9" / "ledger.csv", ref_main / "ledger.csv", st)
    link_m = compare_csv(EXP013_SMOKE_D9 / "metrics.csv", ref_main / "metrics.csv", st)
    link_l = compare_csv(EXP013_SMOKE_D9 / "ledger.csv", ref_main / "ledger.csv", st)
    cfg_eq = config_equal_to_ref(out / "O9", ref_main)
    hist_same = (out / "O9" / "rxn_hist.jsonl").read_bytes() == (EXP013_SMOKE_D9 / "rxn_hist.jsonl").read_bytes()
    o9_cfg = check_config(rec("O9"), out / "O9")
    rep["reuse"] = {"state_hash_vs_exp013_smoke_D9": {"new": h_new, "ref": h_ref, "identical": h_new == h_ref},
                    "rxn_hist_bytes_identical_vs_exp013_smoke_D9": hist_same,
                    "metrics_rows_vs_exp013_c1003_D9": mc, "ledger_rows_vs_exp013_c1003_D9": lc,
                    "link_exp013_smoke_D9_to_main_run": {"metrics": link_m["identical"], "ledger": link_l["identical"]},
                    "config_vs_exp013_c1003_D9": cfg_eq, "config_errors": o9_cfg,
                    "compared_values": compared_values(out / "O9" / "metrics.csv", ref_main / "metrics.csv", st)}
    rep["reuse"]["identical"] = bool(h_new == h_ref and hist_same and mc["identical"] and lc["identical"]
                                     and link_m["identical"] and link_l["identical"] and cfg_eq["ok"] and not o9_cfg)
    ck["(1) light off ≡ exp-013-c1003-D9, 0–20 τ (state hash via exp-013 smoke D9; 21 metrics + ledger rows; "
       "E*/ΔG f32)"] = rep["reuse"]["identical"]
    # (2) light on, 4 concurrent (throughput, determinism)
    batch = [(rec("L9"), "L9"), (rec("L0"), "L0"), (rec("L9"), "L9-dup"), (rec("L0"), "L0-dup")]
    wall4 = run_batch(batch, out, steps)
    per = {rid: {"engine_median_steps_per_s": Z.engine_sps(out / rid),
                 "progress_steps_per_s": json.loads((out / rid / "progress.json").read_text()).get("steps_per_sec")}
           for _, rid in batch}
    agg = sum(v["engine_median_steps_per_s"] for v in per.values())
    pj = agg / len(per)
    hrs = lambda nruns: round(math.ceil(nruns / MAX_JOBS) * tstep(RUN_TAU) / pj / 3600, 2)
    exp13 = json.loads((ref_main / "progress.json").read_text()).get("steps_per_sec")
    rep["throughput"] = {"jobs": len(per), "per_job": per, "aggregate_engine_steps_per_s": round(agg, 1),
                         "per_job_mean_steps_per_s": round(pj, 1), "wall_s": round(wall4, 1),
                         "exp013_c1003_D9_steps_per_s_in_its_batch": exp13,
                         "ratio_to_exp013": round(pj / exp13, 3) if exp13 else None,
                         "hours_per_batch_of_4_x_3M_steps": hrs(4),
                         "projected_hours": {"pilot_4_runs": hrs(4), "main_8_runs": hrs(8), "pilot_plus_main_12": hrs(12),
                                             "seed2_per_chemistry_4_runs": hrs(4), "ext_24_runs": hrs(24)}}
    ck["(2) determinism: concurrent L9 ≡ L9-dup and L0 ≡ L0-dup"] = bool(
        Z.final_hashes(out / "L9") == Z.final_hashes(out / "L9-dup")
        and Z.final_hashes(out / "L0") == Z.final_hashes(out / "L0-dup"))
    # (3) O0 (pipeline), equilibrium pair, continuation first half — concurrently
    e9_src = ref_e9 / "final_state"
    eq_on_dir, eq_off_dir = out / "exports" / f"E9final-TL1-c{chem}", out / "exports" / f"E9final-off-c{chem}"
    eq_info = build_light_export(e9_src, eq_on_dir, 1.0, 9.0, "E9 final state, light on at T_L = 1 (smoke B2)",
                                 step=START_STEP + tstep(RUN_TAU))
    shutil.rmtree(eq_off_dir, ignore_errors=True)
    shutil.copytree(e9_src, eq_off_dir)
    eq_rec_on = {"arm": "Leq", "chem": chem, "seed": 1, "state": str(eq_on_dir), "light": True, "src13": "E9",
                 "start_step": START_STEP + tstep(RUN_TAU)}
    eq_rec_off = {**eq_rec_on, "arm": "Oeq", "state": str(eq_off_dir), "light": False}
    half = steps // 2
    run_batch([(rec("O0"), "O0"), (eq_rec_on, "eq-TL1"), (eq_rec_off, "eq-off")], out, steps)
    run_engine(rec("L9"), out, "cont-a", half)
    run_engine({"state": str(out / "cont-a" / "final_state"), "seed": 1}, out, "cont-b", steps - half)
    hb, h9 = Z.final_hashes(out / "cont-b"), Z.final_hashes(out / "L9")
    cb_cfg = json.loads((out / "cont-b" / "config.json").read_text())
    rep["continuation"] = {"bit_identical": all(h9[x] == hb[x] for x in ("pos", "bonds", "e")),
                           "cont_b_light": [cb_cfg.get("law_light"), (cb_cfg.get("light") or {}).get("T_L")]}
    ck["(2) continuation L9 10 + 10 τ ≡ 20 τ (pos, bonds, e); the final state carries light at T_L = 3"] = bool(
        rep["continuation"]["bit_identical"] and cb_cfg.get("law_light") is True
        and float((cb_cfg.get("light") or {}).get("T_L", -1)) == T_L)
    # light ledger and configs
    led = {a: ledger_check(out / a, str(export_dir(a, chem)), ARM_LIGHT[a]) for a in ARMS}
    cfgs = {a: check_config(rec(a), out / a) for a in ARMS}
    q9 = json.loads((out / "L9" / "progress.json").read_text())["latest"]
    rep["light"] = {"ledger": led, "config_errors": cfgs,
                    "light_block_L9": json.loads((out / "L9" / "config.json").read_text()).get("light"),
                    "spec_L9": json.loads((out / "L9" / "config.json").read_text()).get("spec_version"),
                    "Q_light_L9_20tau": q9.get("Q_light"), "entropy_prod_light_L9": q9.get("entropy_prod_light"),
                    "entropy_prod_L9": q9.get("entropy_prod"),
                    "light_changes_state": Z.final_hashes(out / "L9")["pos"] != h_new["pos"]}
    rep["light"]["ok"] = bool(all(led[a]["ok"] for a in ARMS) and not any(cfgs.values())
                              and rep["light"]["light_changes_state"] and float(q9.get("Q_light", 0)) > 0)
    ck["(2) light on: ledger closes incl. Q_light (= Σ flip ΔeE*), config light block T_L 3, v0.5-draft (L9, L0); "
       "light-off arms ledger and config ok; light changes the state, Q_light > 0"] = rep["light"]["ok"]
    # (3) equilibrium
    eq = equilibrium_eval(out / "eq-TL1", out / "eq-off", ref_e9, ci["Estar"])
    eq["export"] = eq_info
    eq["config_errors"] = check_config(eq_rec_on, out / "eq-TL1", 1.0)
    eq["config_errors_off"] = check_config(eq_rec_off, out / "eq-off")
    eq["ledger"] = ledger_check(out / "eq-TL1", str(eq_on_dir), True)
    eq["pass"] = bool(eq["pass"] and not eq["config_errors"] and not eq["config_errors_off"] and eq["ledger"]["ok"])
    rep["equilibrium"] = eq
    ck["(3) light on at T_L = 1, T_v = 1 (from exp-013 E9 final state): ≡ light off, net uptake within noise, "
       "Σ_env in the light-off equilibrium band, ledger, config"] = eq["pass"]
    # pipeline
    try:
        runs = {}
        for a in ARMS:
            r = rec(a)
            runs[a] = summarise_run({"rdir": str(out / a), "state": r["state"], "ci": ci, "tp": TP_SMOKE,
                                     "start_step": START_STEP, "census": True,
                                     "rec": {k: r[k] for k in ("arm", "chem", "seed", "state", "light", "src13",
                                                               "start_step")}})
        res = analyse_chem(chem, ci, runs, TP_SMOKE, M.z_store_thr(6), M.z_org_thr(6))
        rep["pipeline"] = {"ok": True, **M.strip({
            "storage": {k: res["storage"][k] for k in ("delta", "delta_in_bonds", "z", "z_uncorrected", "floor_in_bonds",
                                                        "stock_means", "far_pair_bonds_mean", "far_scarce_atoms_O0_mean")},
            "check_ok": res["check_ok"], "dilute_check_L0": res["dilute_check_L0"],
            "excited_fraction_far_late": {a: res["R5"]["excited_fraction"][a]["far_late"] for a in ARMS},
            "p_star": res["R5"]["p_star"], "coupled_primary": res["R5"]["coupled_primary"],
            "flips": {a: res["R5"]["flips_and_coupled"][a]["x_far_late"] for a in ARMS},
            "sigma_env_split": res["R5"]["sigma_env_split"], "org": {m: {k: res["organisation"][m][k] for k in
                                                                        ("delta", "z", "attribution")} for m in ORG_METRICS},
            "snapshot_errors": res["snapshot_errors"], "config_errors": res["config_errors"]})}
    except Exception as e:
        import traceback
        rep["pipeline"] = {"ok": False, "error": repr(e), "trace": traceback.format_exc()}
    ck["(4) analysis pipeline runs on the smoke runs (scaled plan)"] = rep["pipeline"]["ok"]
    rep["pass"] = all(ck.values())
    (out / "smoke.json").write_text(json.dumps(M.strip(rep), indent=1, default=float))
    print(json.dumps(M.strip({k: rep[k] for k in ("checks", "throughput", "pass")}), indent=1, default=float))
    return rep["pass"]


# ============================================================================ selftest (CPU, synthetic)
def synth_runs(rng, tp, ci, stock, nsc=1000.0, noise=0.002, o_shift=None, trend=None):
    """exp013.synth_runs with this experiment's arm names (+ near fields and light summaries)."""
    m13 = {"L9": "D9", "L0": "D0", "O9": "E9", "O0": "E0"}
    r13 = M.synth_runs(rng, tp, ci, {m13[a]: v for a, v in stock.items()}, nsc, noise,
                       {m13[a]: v for a, v in (o_shift or {}).items()}, {m13[a]: v for a, v in (trend or {}).items()})
    runs = {}
    K = ci["K"]
    for a in ARMS:
        S = dict(r13[m13[a]])
        for k in ("ends_in", "ends_ex", "eb_in", "eb_ex"):
            S[f"near_{k}"] = S[k].copy()
        z = {"entropy_prod": 0.0, "entropy_prod_light": 0.0, "Q_light": 0.0}
        S["light"] = {"late": {**z, "sigma_env_split": {}}, "whole": {**z, "sigma_env_split": {}},
                      "excited_fraction_world_late": [0.0] * K}
        n_unb = [500] * K
        ps = pstar(ci["Estar"])
        S["final_exc"] = {"far_unbonded": {"n": n_unb, "k": [int(round(p * 500)) for p in ps]},
                          "far": {"n": n_unb, "k": [0] * K}, "all": {"n": n_unb, "k": [0] * K}}
        S["config_errors"] = []
        runs[a] = S
    return runs


def write_cfg(d, cfg, meta):
    d = pathlib.Path(d)
    (d / "run").mkdir(parents=True, exist_ok=True)
    (d / "state").mkdir(parents=True, exist_ok=True)
    (d / "run" / "config.json").write_text(json.dumps(cfg))
    (d / "state" / "meta.json").write_text(json.dumps(meta))
    return d / "run", d / "state"


def good_cfg(light, g1=9.0, t_l=T_L, seed=1, arm="A"):
    Es = [3.6704344477682143, 5.123700480046253]
    dG = [[0.0, float(g1)], [float(g1), 0.0]]
    cfg = {"excitation": {"on": True, "G_x": G_X, "Estar": Es, "p_x_effective": 0.1}, "law_kinetic_lock": True,
           "kinetic_lock": {"arm": arm, "G1": g1, "dG": dG, "dG_source": "export"},
           "spec_version": SPEC_LIGHT if light else SPEC_OFF, "vents": [{"T": 3.0}] * 4, "type_counts": [5, 5],
           "chemistry": {"seed": 1003}, "law_light": bool(light), "light": {"T_L": t_l, "ledger_slot": 2} if light else None,
           "run_seed": seed, "start_step": START_STEP}
    meta = {"Estar": Es, "dG": dG, "type_counts": [5, 5]}
    return cfg, meta


def cmd_selftest():
    t0 = time.time()
    res = []

    def check(name, cond, info=""):
        res.append((name, bool(cond), info))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)

    tp = TP_MAIN
    # --- chemistries, pairs, prediction
    prim = {c: tuple(M.chem_info(c)["pairs"][0][k] for k in ("a", "b")) for c in MAIN}
    check("same six chemistries and primary pairs as exp-013: 1003 (4,5), 1007 (0,1), 1011 (1,1), 1016 (0,5), "
          "1029 (2,6), 1034 (6,6)", MAIN == (1003, 1007, 1011, 1016, 1029, 1034)
          and [prim[c] for c in MAIN] == [(4, 5), (0, 1), (1, 1), (0, 5), (2, 6), (6, 6)], str(prim))
    check("extension set = exp-013's 1037, 1041, 1043, 1044, 1055, 1060; pilot 1003, 1007",
          EXTENSION == (1037, 1041, 1043, 1044, 1055, 1060) and PILOT == (1003, 1007))
    ps = pstar([3.0, 5.0, 7.0])
    check("p* = 1/(1 + e^{E*/3}): 27% at E* 3, 16% at 5, 9% at 7 (ADR-0024)",
          abs(ps[0] - 0.2689) < 1e-3 and abs(ps[1] - 0.1589) < 1e-3 and abs(ps[2] - 0.0884) < 1e-3, str(ps))
    kr = k_rad([5.0])
    check("k_rad at T_L 3, E* 5: down 1.78/τ + up 0.34/τ ≈ 2.1/τ (ADR-0024 1.8 down, 0.3 up)",
          abs(kr[0] - (1.7836 + 0.3376)) < 0.01, f"{kr[0]:.3f}")
    # --- arms, plans, reuse paths
    r = arm_run("O9", 1003)
    check("reuse (B5): O9 / O0 of a main chemistry at seed 1 = exp-013-c<s>-D9 / D0 runs and exports, flagged reused",
          r["reused"] and r["id"] == "exp-013-c1003-D9" and r["state"].endswith("exp-013-exports/D9-c1003")
          and arm_run("O0", 1034)["id"] == "exp-013-c1034-D0" and r["r13"] == M.all_runs()[(1003, "D9")])
    r = arm_run("L9", 1003)
    check("L arms: new ids exp-014-c<s>-L9/L0, exports runs/exp-014-exports/<arm>-c<s>, not reused",
          not r["reused"] and r["id"] == "exp-014-c1003-L9" and r["state"].endswith("exp-014-exports/L9-c1003")
          and arm_run("L0", 1007)["state"].endswith("exp-014-exports/L0-c1007"))
    r = arm_run("O0", 1037)
    check("F5: extension O arms are new exp-014 runs from the exp-013 exports",
          not r["reused"] and r["id"] == "exp-014-c1037-O0" and r["state"].endswith("exp-013-exports/D0-c1037"))
    r2 = [arm_run(a, 1011, 2) for a in ARMS]
    check("F2: seed 2 = all four arms new, ids …s2, seed 2, O arms from the exp-013 exports",
          all(not x["reused"] and x["seed"] == 2 and x["id"].endswith("s2") for x in r2)
          and r2[2]["id"] == "exp-014-c1011-O9s2" and r2[2]["state"].endswith("exp-013-exports/D9-c1011"))
    pp, pm, pe, p2 = plan("pilot"), plan("main"), plan("ext"), plan("seed2", [1003, 1011])
    check("plans: pilot 4 (1003, 1007 × L9, L0), main 8, ext 24 (all four arms), seed2 4 per chemistry; no plan "
          "contains a reused (exp-013) run", len(pp) == 4 and len(pm) == 8 and len(pe) == 24 and len(p2) == 8
          and {x["chem"] for x in pp} == set(PILOT) and {x["arm"] for x in pm} == set(LIGHT_ARMS)
          and {x["arm"] for x in pe} == set(ARMS) and all(x["id"].startswith("exp-014-") for x in pp + pm + pe + p2))
    check("plans: 3 M steps from step 700 000; seed2 refuses an unknown chemistry",
          all(x["start_step"] == 700_000 and x["steps"] == 3_000_000 for x in pp + pm + pe + p2)
          and _raises(lambda: plan("seed2", [1001])) and _raises(lambda: plan("seed2", [])))
    c1 = engine_cmd(pp[0])
    c2 = engine_cmd(p2[0])
    check("engine command: exp-013 cadence (hist 25 τ, profile 1 τ, snapshots 10 τ), experiment exp-014; "
          "--run-seed 2 only for seed 2", c1[c1.index("--experiment") + 1] == "exp-014" and "--run-seed" not in c1
          and c1[c1.index("--hist-every") + 1] == "25000" and c1[c1.index("--snapshot-every") + 1] == "10000"
          and c1[c1.index("--profile-every") + 1] == "1000" and c2[c2.index("--run-seed") + 1] == "2"
          and c1[c1.index("--state") + 1].endswith("exp-014-exports/L9-c1003"))
    check("status / log / runner paths are exp-014's own", STATUS.name == "exp-014-runner.json"
          and LOG_ROOT.name == "exp-014-logs" and SIDECAR != M.SIDECAR and STATUS != M.STATUS)
    tmpd = pathlib.Path(tempfile.mkdtemp())
    check("is_done: a new run without a sidecar is not done", not is_done(arm_run("L9", 1003), tmpd))
    shutil.rmtree(tmpd)
    have13 = [c for c in MAIN if all((RUNS / M.run_id(a, c)).exists() for a in ("D9", "D0"))]
    if have13:
        check(f"reuse: exp-013 O-arm runs present and done (exp013 sidecar, kept snapshots) for {have13}",
              all(is_done(arm_run(a, c)) for c in have13 for a in ("O9", "O0")))
    # --- config checks (F6 plus light)
    tmpd = pathlib.Path(tempfile.mkdtemp())

    def cfg_errs(light, mut=None, mmut=None, r_over=None, t_l=T_L):
        cfg, meta = good_cfg(light, 9.0)
        if mut:
            mut(cfg)
        if mmut:
            mmut(meta)
        rd, sd = write_cfg(tmpd / str(len(res)) / str(np.random.randint(1 << 30)), cfg, meta)
        rr = {"arm": "L9" if light else "O9", "chem": 1003, "seed": 1, "state": str(sd), "start_step": START_STEP}
        rr.update(r_over or {})
        return check_config(rr, rd, t_l)
    check("config: a correct light-on L9 and light-off O9 pass", not cfg_errs(True) and not cfg_errs(False),
          f"{cfg_errs(True)} {cfg_errs(False)}")
    check("config: L arm with law_light false fails", bool(cfg_errs(True, lambda c: c.update(law_light=False))))
    check("config: L arm with T_L 2.999 fails; light block missing fails",
          bool(cfg_errs(True, lambda c: c["light"].update(T_L=2.999)))
          and bool(cfg_errs(True, lambda c: c.update(light=None))))
    check("config: L arm labelled v0.4 fails; O arm labelled v0.5-draft fails; O arm with light on fails",
          bool(cfg_errs(True, lambda c: c.update(spec_version="v0.4")))
          and bool(cfg_errs(False, lambda c: c.update(spec_version=SPEC_LIGHT)))
          and bool(cfg_errs(False, lambda c: c.update(law_light=True, light={"T_L": 3.0}))))
    check("config: E* 1 ULP off passes (A16); 1e-9 off fails; G_x 8 fails",
          not cfg_errs(True, lambda c: c["excitation"].update(Estar=[np.nextafter(3.6704344477682143, 4.0),
                                                                      5.123700480046253]))
          and bool(cfg_errs(True, lambda c: c["excitation"].update(Estar=[3.6704344477682143 + 1e-9, 5.123700480046253])))
          and bool(cfg_errs(True, lambda c: c["excitation"].update(G_x=8.0))))
    check("config: ΔG 1 ULP off passes; G1 0 in a G1 = 9 arm fails; run seed 2 in a seed-1 arm fails; the seed-2 "
          "record with run seed 2 passes",
          not cfg_errs(True, lambda c: c["kinetic_lock"].update(dG=[[0.0, np.nextafter(9.0, 10.0)], [9.0, 0.0]]))
          and bool(cfg_errs(True, lambda c: c["kinetic_lock"].update(G1=0.0)))
          and bool(cfg_errs(True, lambda c: c.update(run_seed=2)))
          and not cfg_errs(True, lambda c: c.update(run_seed=2), r_over={"seed": 2}))
    check("config: equilibrium smoke at T_L = 1 needs T_L 1 (3 fails)",
          not cfg_errs(True, lambda c: c["light"].update(T_L=1.0), t_l=1.0) and bool(cfg_errs(True, t_l=1.0)))
    shutil.rmtree(tmpd)
    # --- export meta diff (light law only)
    sm = {"spec_version": "v0.4", "physics": {"G1": 9.0, "G_x": 10.0}, "physics_overrides": {"G_x": 10.0},
          "Estar": [3.0], "law_excitation": True}
    mm = light_meta(sm, T_L, "L9", "/x")
    check("light export meta: law_light, T_L in physics AND physics_overrides (the sim_from_export pitfall), spec "
          "v0.5-draft, nothing else changed", not meta_diff_errors(mm, sm, T_L) and mm["physics_overrides"]["T_L"] == 3.0
          and mm["physics"]["T_L"] == 3.0 and mm["spec_version"] == SPEC_LIGHT)
    bad = json.loads(json.dumps(mm))
    bad["physics"]["G1"] = 0.0
    bad2 = json.loads(json.dumps(mm))
    del bad2["physics_overrides"]["T_L"]
    check("light export meta: a G1 change or a missing T_L override is caught",
          bool(meta_diff_errors(bad, sm, T_L)) and bool(meta_diff_errors(bad2, sm, T_L)))
    # --- storage statistic (F6 definitions)
    nb = 15
    g = lambda m, sd, sh: m + sd * np.random.Generator(np.random.PCG64(sh)).standard_normal(nb)
    L9, L0, O9, O0 = g(0.10, 0.002, 1), g(0.02, 0.002, 2), g(0.03, 0.002, 3), g(0.02, 0.002, 4)
    r = storage_stat(L9, L0, O9, O0, tp, 3.5, 1000.0)
    dd = (L9 - O9) - (L0 - O0)
    check("Δ_s = mean of [L9 − O9] − [L0 − O0]; stores", abs(r["delta"] - dd.mean()) < 1e-15 and r["stores"],
          f"Δ {r['delta']:.4f} z {r['z']:.1f}")
    check("F6: relative floor = 0.05 × mean O0 stock (not L0's); bond floor with n_sc (O0)",
          abs(r["rel_floor"] - 0.05 * O0.mean()) < 1e-15 and abs(r["base_O0"] - O0.mean()) < 1e-15
          and abs(r["delta_in_bonds"] - 1000 * r["delta"]) < 1e-9 and abs(r["floor_in_bonds"] - max(10.0, 50 * O0.mean())) < 1e-9)
    r = storage_stat(g(1.03, 1e-4, 5), g(1.0, 1e-4, 6), g(0.0, 1e-4, 7), g(0.0, 1e-4, 8), tp, 3.5, 1000.0)
    check("F6: L0 large and O0 ≈ 0 → relative floor tiny (O0 base) → Δ 0.03 passes", r["pass_rel_floor"] and r["stores"],
          f"base {r['base_O0']:.4f}")
    r = storage_stat(g(1.03, 1e-4, 5), g(0.0, 1e-4, 6), g(0.0, 1e-4, 7), g(1.0, 1e-4, 8), tp, 3.5, 1000.0)
    check("relative floor: Δ = 1.03 + 1.0 ≥ 0.05·1.0 passes; Δ 0.03 with O0 = 1.0 fails",
          r["stores"] and not storage_stat(g(1.03, 1e-4, 5), g(1.0, 1e-4, 6), g(1.0, 1e-4, 7), g(1.0, 1e-4, 8), tp, 3.5,
                                           1000.0)["pass_rel_floor"])
    r = storage_stat(g(0.0099, 1e-6, 9), np.zeros(15), np.zeros(15), np.zeros(15), tp, 3.5, 1000.0)
    check("bond floor: 9.9 bonds fails, 10.1 passes",
          not r["stores"] and not r["pass_bond_floor"]
          and storage_stat(g(0.0101, 1e-6, 9), np.zeros(15), np.zeros(15), np.zeros(15), tp, 3.5, 1000.0)["stores"])
    r = storage_stat(g(0.11, 0.2, 13), g(0, 0.2, 14), g(0, 0.2, 15), g(0, 0.2, 16), tp, 3.5, 1000.0)
    check("z < 3.5 fails although both floors pass (z is a screen, still required)", not r["stores"]
          and r["pass_floor"] and not r["pass_z"])
    ramp = np.concatenate([np.full(10, 0.2), np.full(5, 0.005)])
    r = storage_stat(ramp + g(0, 1e-4, 17), np.zeros(15), np.zeros(15), np.zeros(15), tp, 0.0, 1000.0)
    check("R2: last-500 Δ = 5 bonds < 10 → not stores though the full window passes", r["pass_full"] and not r["stores"])
    r = storage_stat(np.full(15, -0.1) + g(0, 1e-3, 22), np.zeros(15), np.zeros(15), np.zeros(15), tp, 3.5, 1000.0)
    check("negative Δ never stores (one-sided)", not r["stores"] and r["z"] < 0)
    check("A8 thresholds: 3.5 / 3.8 at 6, 3.68 / 3.97 at 12",
          abs(M.z_store_thr(6) - 3.5) < 1e-9 and abs(M.z_org_thr(6) - 3.8) < 1e-9
          and abs(M.z_store_thr(12) - 3.68) < 0.01 and abs(M.z_org_thr(12) - 3.97) < 0.01)
    # --- replicate (F2)
    rp = replicate_stat(g(0.05, 0.05, 30), np.zeros(15), np.zeros(15), np.zeros(15), tp, 1000.0)
    check("F2 replicate: floors only, no z: noisy Δ ≈ 0.05 with z small still confirms", rp["confirms"]
          and rp["same_sign"] and "stores" not in rp, f"z {rp['z']:.2f}")
    rp = replicate_stat(np.full(15, 0.009), np.zeros(15), np.zeros(15), np.zeros(15), tp, 1000.0)
    check("F2 replicate: 9 bonds fails the bond floor", not rp["confirms"] and not rp["pass_bond_floor"])
    rp = replicate_stat(np.full(15, -0.05), np.zeros(15), np.zeros(15), np.zeros(15), tp, 1000.0)
    check("F2 replicate: opposite sign fails", not rp["confirms"] and not rp["same_sign"])
    rp = replicate_stat(np.full(15, 0.02), np.full(15, 1.0), np.zeros(15), np.full(15, 1.0), tp, 1000.0)
    check("F2 replicate: relative floor against the seed-2 O0 (0.02 < 0.05 × 1.0) fails",
          not rp["confirms"] and not rp["pass_rel_floor"] and rp["pass_bond_floor"])
    conf, miss = confirmed_stores({1: True, 2: True, 3: False}, {1: {"confirms": True}, 2: None})
    check("F2 confirmation: storing needs seed 1 AND the replicate; missing replicate → pending",
          conf == {1: True, 2: None, 3: False} and miss == [2])
    # --- rows
    st6 = lambda k: {c: i < k for i, c in enumerate(MAIN)}
    no = {c: False for c in MAIN}
    okr = {c: {"confirms": True} for c in MAIN}
    d = assemble_decision(True, st6(3), okr, {**no, MAIN[0]: True})
    check("rows: row 2 (≥ 3 confirmed store, a storing one organises), action accepts ADR-0024",
          d["row"] == 2 and "Accept ADR-0024" in d["action"])
    check("rows: row 3 (≥ 3 store, none organises); row 1 wins over everything",
          assemble_decision(True, st6(4), okr, no)["row"] == 3
          and assemble_decision(False, st6(6), okr, {**no, MAIN[0]: True})["row"] == 1)
    check("rows: row 4 exactly 2; row 5 ≤ 1",
          assemble_decision(True, st6(2), okr, no)["row"] == 4 and assemble_decision(True, st6(1), okr, no)["row"] == 5
          and assemble_decision(True, st6(0), okr, no)["row"] == 5)
    d = assemble_decision(True, st6(3), {**okr, MAIN[2]: {"confirms": False}}, no)
    check("rows (F2): 3 store at seed 1 but one replicate fails → 2 confirmed → row 4",
          d["row"] == 4 and d["replicate_failed"] == [MAIN[2]])
    d = assemble_decision(True, st6(3), {MAIN[0]: {"confirms": True}}, no)
    check("rows (F2): a missing replicate → decision pending with the list and a provisional row",
          d["row"] is None and d["seed2_needed"] == [MAIN[1], MAIN[2]] and d["provisional_if_all_confirm"]["row"] == 3)
    d = assemble_decision(True, st6(3), okr, {**no, MAIN[4]: True})
    check("rows: A7 — organisation only in a non-storing chemistry → row 3 with flag", d["row"] == 3 and "flag_A7" in d)
    st12 = lambda k: {c: i < k for i, c in enumerate(MAIN + EXTENSION)}
    ok12 = {c: {"confirms": True} for c in MAIN + EXTENSION}
    no12 = {c: False for c in MAIN + EXTENSION}
    check("extension: ≥ 6 of 12 → 2/3, ≤ 2 → 5, 3–5 mixed (exp-014 action)",
          assemble_decision(True, st12(6), ok12, {**no12, MAIN[0]: True}, ext=True)["row"] == 2
          and assemble_decision(True, st12(7), ok12, no12, ext=True)["row"] == 3
          and assemble_decision(True, st12(2), ok12, no12, ext=True)["row"] == 5
          and assemble_decision(True, st12(4), ok12, no12, ext=True)["action"] == MIXED_ACTION)
    # --- organisation (F4, F6)
    base = {a: 1.0 + 1e-3 * np.random.Generator(np.random.PCG64(50 + k)).standard_normal(15) for k, a in enumerate(ARMS)}
    s4 = {**base, "L9": base["L9"] + 0.03}
    om = org_metric(s4, 3.8)
    check("F4: decision [L9 − O9]/|O9| ≈ 0.03 → effect; interaction also ≈ 0.03 → lock-mediated",
          om["effect"] and abs(om["delta"] - 0.03) < 0.003 and om["interaction"]["effect"]
          and om["attribution"] == "lock-mediated", f"Δ {om['delta']:.4f}, inter {om['interaction']['delta']:.4f}")
    s4 = {**base, "L9": base["L9"] + 0.03, "L0": base["L0"] + 0.03}
    om = org_metric(s4, 3.8)
    check("F4: L9 and L0 both +3% → effect, interaction ≈ 0 → light-driven; [L0 − O0] reported with its own effect",
          om["effect"] and not om["interaction"]["effect"] and om["attribution"] == "light-driven"
          and om["L0_minus_O0"]["effect"])
    s4 = {**base, "L0": base["L0"] + 0.03}
    om = org_metric(s4, 3.8)
    check("F4: only [L0 − O0] moves → no decision effect (row decision unchanged), attribution None",
          not om["effect"] and om["attribution"] is None and om["L0_minus_O0"]["effect"])
    s4 = {**base, "L9": base["L9"] - 0.03}
    check("org: two-sided", org_metric(s4, 3.8)["effect"] and org_metric(s4, 3.8)["delta"] < 0)
    s4 = {**base, "L9": base["L9"] + 0.012}
    check("org: |Δ| < 0.02 fails despite large z", not org_metric(s4, 3.8)["effect"]
          and abs(org_metric(s4, 3.8)["z"]) > 3.8)
    s4 = {**base, "O9": base["O9"] * 2.0, "L9": base["O9"] * 2.0 + 0.06}
    check("B7: decision Δ is relative to |mean O9| (0.06 / 2.0 = 0.03)", abs(org_metric(s4, 3.8)["delta"] - 0.03) < 0.003)
    # --- end to end on synthetic runs
    cis = {"K": 3, "pairs": [(0, 1), (1, 2)], "scarce": [0, 1], "fractions": [0.2, 0.3, 0.5], "valence": [1, 2, 2],
           "Estar": [3.0, 5.0, 7.0]}
    rng = np.random.Generator(np.random.PCG64(77))
    runs = synth_runs(rng, tp, cis, {"L9": 0.10, "L0": 0.02, "O9": 0.03, "O0": 0.02}, noise=0.001)
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("analyse_chem (synthetic): Δ ≈ 0.07 = 70 bonds, stores; n_sc from O0; secondary descriptive",
          abs(out["storage"]["delta"] - 0.07) < 0.002 and out["stores"]
          and abs(out["storage"]["far_scarce_atoms_O0_mean"] - 1000) < 1e-9 and out["secondary"][0]["role"].startswith("secondary"))
    sm_ = chem_summary(out)
    check("summary: Δ, z and uncorrected z, floors in bonds, attribution, dilute result, X9/X0",
          {"delta_in_bonds", "z", "z_uncorrected", "floor_in_bonds", "org_attribution", "dilute_check_failing_types",
           "X9_L9_minus_O9", "X0_L0_minus_O0", "far_scarce_atoms_O0"} <= set(sm_))
    check("analyse_chem: no organisation on null data; dilute check passes at p*; check_ok",
          not out["organises"] and out["dilute_ok"] and out["check_ok"] and out["dilute_check_L0"]["n_tested"] == 3)
    runs["O0"]["nt_far"] = runs["O0"]["nt_far"] * 2.0
    out2 = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("F6 end to end: doubling O0's far scarce count doubles n_sc and halves the per-atom bond floor",
          abs(out2["storage"]["far_scarce_atoms_O0_mean"] - 2000) < 1e-9
          and abs(out2["storage"]["bond_floor_per_atom"] - 0.005) < 1e-12)
    runs = synth_runs(rng, tp, cis, {"L9": 0.03, "L0": 0.02, "O9": 0.03, "O0": 0.02}, noise=0.001, o_shift={"L9": 0.05})
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("analyse_chem: O1 +5% in L9 only → O1 and O3 effects, lock-mediated (interaction passes), not storing",
          "O1" in out["organisation"]["effect_metrics"] and "O3" in out["organisation"]["effect_metrics"]
          and out["organisation_attribution"] == "lock-mediated" and not out["stores"])
    runs = synth_runs(rng, tp, cis, {"L9": 0.03, "L0": 0.02, "O9": 0.03, "O0": 0.02}, noise=0.001,
                      o_shift={"L9": 0.05, "L0": 0.05})
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("analyse_chem: O1 +5% in L9 and L0 → effect, light-driven",
          out["organises"] and out["organisation_attribution"] == "light-driven")
    runs["L0"]["final_exc"]["far_unbonded"]["k"] = [int(round(0.5 * 500))] * 3
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("row 1 input: a broken excited fraction in L0 (0.5 vs p*) fails the dilute check → check_ok False",
          not out["dilute_ok"] and not out["check_ok"] and out["dilute_check_L0"]["gross_types"] == [0, 1, 2])
    # --- dilute check (F3 / B4)
    E3 = [3.0, 5.0, 7.0]
    p3 = pstar(E3)
    mk = lambda n, f: {"far_unbonded": {"n": n, "k": [int(round(a * b)) for a, b in zip(n, f)]}}
    dc = dilute_check(mk([1000] * 3, p3), E3)
    check("dilute: exact p* passes, every type reported", not dc["fail"] and len(dc["types"]) == 3 and dc["n_tested"] == 3)
    dc = dilute_check(mk([1000] * 3, p3 + np.array([0.029, -0.029, 0.0])), E3)
    check("dilute: |dev| 0.029 < max(0.03, 3 SE) passes", not dc["fail"], str([v["tolerance"] for v in dc["types"].values()]))
    dc = dilute_check(mk([10000] * 3, p3 + np.array([0.035, 0.0, 0.0])), E3)
    check("dilute: |dev| 0.035 with n 10⁴ (3 SE = 0.013) fails the tolerance (row 1), not gross",
          dc["fail"] and dc["failing_types"] == [0] and not dc["gross_types"])
    dc = dilute_check(mk([150] * 3, p3 + np.array([0.08, 0.0, 0.0])), E3)
    check("dilute: n 150 → 3 SE = 0.109 > 0.08 → passes the tolerance", not dc["fail"],
          f"tol {dc['types']['0']['tolerance']:.3f}")
    dc = dilute_check(mk([120] * 3, p3 + np.array([0.105, 0.0, 0.0])), E3)
    check("dilute: gross > 0.1 fails even when 3 SE (0.12) would allow it", dc["fail"] and dc["gross_types"] == [0]
          and dc["types"]["0"]["tolerance"] > 0.105)
    dc = dilute_check(mk([99, 1000, 1000], [0.9, p3[1], p3[2]]), E3)
    check("dilute: a type with n < 100 is reported but not tested", not dc["fail"] and not dc["types"]["0"]["tested"]
          and dc["types"]["0"]["f_obs"] is not None)
    check("dilute: p* uses E* at f32", dilute_check(mk([1000], [0.2]), [3.1092379484713697])["types"]["0"]["p_star"]
          == float(1 / (1 + np.exp(float(np.float32(3.1092379484713697)) / 3.0))))
    bb = bias_bound({"0": {"coupled_rate_per_atom_tau": 0.05}}, [5.0])
    check("B4 bias bound: 0.05 coupled events per atom per τ / k_rad 2.12 ≈ 2.4% relative", abs(bb["0"] - 0.05 / 2.1212) < 1e-3)
    # --- smoke comparison logic (F1 / B1)
    tmpd = pathlib.Path(tempfile.mkdtemp())
    hdr = "step,time,U,Q_cold,steps_per_sec\n"
    rows = "".join(f"{700000 + 1000 * k},{700 + k}.0,{-13061.565734529635 + k},{-1.5 * k},{1000 + k}\n" for k in range(21))
    (tmpd / "a.csv").write_text(hdr + rows)
    (tmpd / "b.csv").write_text(hdr + rows.replace(",1005,", ",9999,"))
    stp = [700000 + 1000 * k for k in range(21)]
    check("compare: identical rows (steps_per_sec ignored) → identical", compare_csv(tmpd / "a.csv", tmpd / "b.csv", stp)["identical"])
    u = repr(np.nextafter(-13061.565734529635 + 3, 0.0))
    (tmpd / "c.csv").write_text(hdr + rows.replace(f",{-13061.565734529635 + 3},", f",{u},"))
    cc = compare_csv(tmpd / "a.csv", tmpd / "c.csv", stp)
    check("compare: one U 1 ULP off → not identical, the mismatch recorded", not cc["identical"]
          and cc["n_mismatches"] == 1 and cc["mismatches"][0]["column"] == "U")
    (tmpd / "d.csv").write_text(hdr + rows.splitlines(True)[0] + "".join(rows.splitlines(True)[2:]))
    check("compare: a missing step → not identical", not compare_csv(tmpd / "a.csv", tmpd / "d.csv", stp)["identical"]
          and compare_csv(tmpd / "a.csv", tmpd / "d.csv", stp)["missing_steps"] == [701000])
    (tmpd / "e.csv").write_text("step,time,U,Q_cold,Q_light,steps_per_sec\n" + "".join(
        f"{700000 + 1000 * k},{700 + k}.0,{-13061.565734529635 + k},{-1.5 * k},0.0,{1000 + k}\n" for k in range(21)))
    ce = compare_csv(tmpd / "e.csv", tmpd / "a.csv", stp)
    check("compare: common columns only; an extra column is listed", ce["identical"] and ce["extra_columns_new"] == ["Q_light"])
    shutil.rmtree(tmpd)
    if (EXP013_SMOKE_D9 / "metrics.csv").exists() and (RUNS / "exp-013-c1003-D9" / "metrics.csv").exists():
        lk = compare_csv(EXP013_SMOKE_D9 / "metrics.csv", RUNS / "exp-013-c1003-D9" / "metrics.csv",
                         [START_STEP + 1000 * k for k in range(SMOKE_TAU + 1)])
        lk2 = compare_csv(EXP013_SMOKE_D9 / "ledger.csv", RUNS / "exp-013-c1003-D9" / "ledger.csv",
                          [START_STEP + 1000 * k for k in range(SMOKE_TAU + 1)])
        check("B1 link: exp-013's smoke D9 equals the reused exp-013-c1003-D9 in all 21 metrics and ledger rows",
              lk["identical"] and lk2["identical"] and lk["n_columns"] >= 25, f"{lk['n_columns']} columns")
    # --- equilibrium logic (B2) on synthetic run dirs
    tmpd = pathlib.Path(tempfile.mkdtemp())

    def fake_run(d, sig_end, q, up, down, pos=b"p"):
        d.mkdir(parents=True)
        (d / "final_state").mkdir()
        (d / "snapshots").mkdir()
        for f in ("pos.f64", "bonds.i32", "e.i8"):
            (d / "final_state" / f).write_bytes(pos + f.encode())
        (d / "final_state" / "events.json").write_text(json.dumps({"totals": {"form": 1, "break": 1, "swap": 1}}))
        (d / "progress.json").write_text(json.dumps({"latest": {"entropy_prod": sig_end, "Q_light": q,
                                                                "entropy_prod_light": -q}}))
        (d / "metrics.csv").write_text("step,entropy_prod,flip_up_events,flip_down_events,R_integrator\n"
                                       f"3700000,0.0,0,0,0.0\n3720000,{sig_end},{up},{down},500.0\n")
    ref = tmpd / "ref"
    ref.mkdir()
    rr = np.random.Generator(np.random.PCG64(5))
    vals = np.cumsum(28.0 + 10.0 * rr.standard_normal(3001))
    (ref / "metrics.csv").write_text("step,entropy_prod\n" + "".join(f"{700000 + 1000 * k},{vals[k]}\n" for k in range(3001)))
    fake_run(tmpd / "on", 560.0, 12.0, 10, 8)
    fake_run(tmpd / "off", 560.0, 0.0, 10, 8)
    ev = equilibrium_eval(tmpd / "on", tmpd / "off", ref, [3.0, 5.0])
    check("B2: same state, Σ in band, |Q_L| 12 ≤ 4·5·√18 → pass; band from 75 non-overlapping 20 τ windows",
          ev["pass"] and ev["c_sigma_env"]["ref_n_windows"] == 75 and abs(ev["c_sigma_env"]["ref_mean"] - 560) < 30,
          f"band {ev['c_sigma_env']['band']}")
    shutil.rmtree(tmpd / "on")
    fake_run(tmpd / "on", 560.0, 200.0, 10, 8)
    check("B2: net light uptake 200 > 4·5·√18 = 85 → fail", not equilibrium_eval(tmpd / "on", tmpd / "off", ref, [3.0, 5.0])["pass"])
    shutil.rmtree(tmpd / "on")
    fake_run(tmpd / "on", 560.0, 1.0, 10, 8, pos=b"q")
    check("B2: a different final state from the light-off twin → fail",
          not equilibrium_eval(tmpd / "on", tmpd / "off", ref, [3.0, 5.0])["a_same_as_light_off"]["ok"])
    shutil.rmtree(tmpd / "on")
    shutil.rmtree(tmpd / "off")
    fake_run(tmpd / "on", 3000.0, 1.0, 10, 8)
    fake_run(tmpd / "off", 3000.0, 1.0, 10, 8)
    check("B2: Σ_env 3000 over 20 τ (a driven world) is outside the equilibrium band → fail",
          not equilibrium_eval(tmpd / "on", tmpd / "off", ref, [3.0, 5.0])["c_sigma_env"]["ok"])
    shutil.rmtree(tmpd)
    # --- light ledger arithmetic
    xh = {"step": np.array([0, 1]), "xes": np.zeros((2, 4, 1, 2), np.int64), "xcnt": np.zeros((2, 4, 1, 2), np.int64)}
    xh["xes"][1, 0, 0, 0] = int(3 * 5.0 * Y.Q32)
    xh["xes"][1, 1, 0, 1] = -int(1 * 5.0 * Y.Q32)
    xh["xes"][1, 2, 0, 1] = -int(7 * Y.Q32)
    check("light closure: Q_L = Σ flip ΔeE* (kinds 0, 1 only; coupled moves excluded) = 3·5 − 5 = 10",
          abs(flip_heat(xh) - 10.0) < 1e-12)
    xh["xcnt"][1, 0, 0, :] = [4, 6]
    xh["xcnt"][1, 2, 0, :] = [1, 2]
    w = xwin(xh, 0, 1)
    check("xwin: counts per kind and bin between two lines (vents summed)", w.shape == (4, 2) and list(w[0]) == [4, 6]
          and list(w[2]) == [1, 2])
    # --- snapshot statistics (F6: far bonds by midpoint) via exp013.snap_stats + near_stats
    L = Z.box_L()
    vc = [[a * L, b * L] for a, b in Z.VENT_AT]
    types = np.array([0, 1, 0, 1, 2, 0, 2, 1, 1], np.int64)
    P = np.array([[80.0, 80.0], [81.0, 80.0], [0.25 * L + 3, 0.25 * L], [0.25 * L + 4, 0.25 * L], [80.5, 81.0],
                  [10.0, 10.0], [80.5, 79.2], [100.0, 100.0], [100.9, 100.0]])
    bo = -np.ones((len(types), 4), np.int64)

    def link(a, b):
        bo[a, (bo[a] >= 0).sum()] = b
        bo[b, (bo[b] >= 0).sum()] = a
    for a, b in ((0, 1), (2, 3), (5, 6), (7, 8), (0, 4)):
        link(a, b)
    Bt = np.array([[1.0, 3.0, 2.0], [3.0, 2.5, 0.5], [2.0, 0.5, 1.0]])
    cih = {"K": 3, "pairs": [(0, 1), (1, 1)], "scarce": [0, 1], "_lam": np.zeros((3, 3, 3))}
    s = M.snap_stats(P, bo, types, L, vc, cih, Bt, [2, 1, 1])
    ns = near_stats(P, bo, types, L, vc, cih, Bt)
    check("F6: far primary bonds by midpoint (keys [1, 21] far [True, False]); far atoms by position",
          list(s["series"]["far"]) == [True, False] and list(s["nt_far"]) == [2, 3, 2] and list(s["nt_near"]) == [1, 1, 0])
    check("B8 near ends: the near (0,1) bond's two near ends; excl. storage pairs = 0",
          list(ns["near_ends_in"]) == [1, 1, 0] and list(ns["near_ends_ex"]) == [0, 0, 0]
          and np.allclose(ns["near_eb_in"], [3.0, 3.0, 0.0]), f"{ns['near_ends_in']} {ns['near_eb_in']}")
    # --- pilot stop rule (B10)
    pr = lambda eL, eO, cL, cO: {"exc_L": eL, "exc_O": eO, "cf_L9": cL, "cf_O9": cO}
    s_ = pilot_stop({1003: pr({4: 0.13, 5: 0.15}, {4: 0.02, 5: 0.03}, 50, 10), 1007: pr({0: 0.2, 1: 0.2}, {0: 0.03, 1: 0.03}, 40, 8)})
    check("stop rule: light reaches (≥ 3×) and Forms rise in both → continue", not s_["stop"])
    s_ = pilot_stop({1003: pr({4: 0.05, 5: 0.05}, {4: 0.02, 5: 0.03}, 50, 10), 1007: pr({0: 0.05, 1: 0.05}, {0: 0.03, 1: 0.03}, 40, 8)})
    check("stop rule: every pair type < 3× in both → stop (light not reaching)", s_["stop"] and s_["stop_light"])
    s_ = pilot_stop({1003: pr({4: 0.05, 5: 0.05}, {4: 0.02, 5: 0.03}, 50, 10), 1007: pr({0: 0.2, 1: 0.05}, {0: 0.03, 1: 0.03}, 40, 8)})
    check("stop rule: one chemistry reaches → no light stop", not s_["stop_light"])
    s_ = pilot_stop({1003: pr({4: 0.13}, {4: 0.02}, 10, 10), 1007: pr({0: 0.2}, {0: 0.03}, 7, 8)})
    check("stop rule: far coupled Forms L9 ≤ O9 in both → stop (conversion)", s_["stop"] and s_["stop_conversion"])
    s_ = pilot_stop({1003: pr({4: 0.13}, {4: 0.0}, 10, 10)})
    check("stop rule: an incomplete pilot (one chemistry) never stops; O = 0 counts as reached",
          not s_["stop"] and s_["light_not_reaching"] == [])
    # --- exports (if built)
    for c in tuple(MAIN) + tuple(EXTENSION):
        for arm in LIGHT_ARMS:
            errs = check_export(arm, c)
            if errs is None:
                continue
            check(f"export {arm}-c{c}: byte copies of exp-013 {ARM_SRC[arm]}-c{c}, meta = light law only "
                  "(T_L 3 in physics and overrides, v0.5-draft)", not errs, "; ".join(errs))
    bj = EXPORTS / "build.json"
    if bj.exists():
        b = json.loads(bj.read_text())
        orc = [e for e in b["exports"] if "oracle" in e]
        check(f"build: the oracle's sim_from_export saw light on, T_L 3, G_x 10 and the arm's G1 ({len(orc)} exports "
              "built in the last build)", all(e["oracle"]["law_light"] and e["oracle"]["T_L"] == T_L
                                             and e["oracle"]["G_x"] == G_X and e["oracle"]["G1"] == ARM_G1[e["arm"]]
                                             for e in orc))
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
    p.add_argument("--set", required=True, choices=("pilot", "main", "ext", "seed2"))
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
