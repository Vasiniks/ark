"""exp-013 "Track B on spec v0.4: do drawn chemistries store carrier energy far from the vents, and does storage
organise the bulk?" on the GPU engine, as preregistered in lab/experiments/exp-013-storage-trackB/README.md
(commit 570885e; pre-run amendments R1–R5, commit 054a497; A2, commit 16caa7d; A3, commit f1c39c9). Spec v0.4 (ADR-0023 arm A, G1 = 9) with the v0.3
excitation channel on; drawn chemistries (Track B), nothing tuned.

    PY=oracle/.venv/bin/python        # screen / build need the oracle; the rest numpy (+ matplotlib for media)
    $PY engine/tools/exp013.py screen                         # table-only screen of seeds 1001–1120 → screen.json
    $PY engine/tools/exp013.py build [--force]                # D9, E9, D0, E0 exports per chemistry (CPU)
    $PY engine/tools/exp013.py selftest                       # synthetic known-answer tests + export checks (CPU)
    $PY engine/tools/exp013.py smoke                          # GPU: nesting, lock table, locked run, steps/s
    $PY engine/tools/exp013.py run --set pilot|main|ext [--jobs 4]   # GPU, resumable, detached-friendly
    $PY engine/tools/exp013.py status
    $PY engine/tools/exp013.py analyze --pilot                # pilot-diagnostics.json (README "Pilot") only
    $PY engine/tools/exp013.py analyze [--out DIR] [--jobs 4] # result.json + media/*.png (README "Measurements")

Detached: nohup caffeinate -i $PY engine/tools/exp013.py run --set pilot --jobs 4 >/dev/null 2>&1 &
  (the runner writes its own log to runs/exp-013-<set>.stdout; per-run engine logs in runs/exp-013-logs/).
GPU commands (smoke, run) need the Metal device: outside the Claude Code sandbox. At most 4 GPU jobs (MAX_JOBS).
READ-ONLY on runs/exp-003-*: start states are only read (byte copies into runs/exp-013-exports/).

Arms (README "Setup"), per chemistry s; export runs/exp-013-exports/<arm>-c<s>, run runs/exp-013-c<s>-<arm>:
  D9  G1 = 9, T_v = 3, start exp-003-c<s>-D final (700 τ)      E9  G1 = 9, T_v = 1, start exp-003-c<s>-E final
  D0  G1 = 0, T_v = 3, start exp-003-c<s>-D final              E0  G1 = 0, T_v = 1, start exp-003-c<s>-E final
  Every export: positions, types, bonds and events.json are byte copies of the exp-003 final state; e.i8 = 0 (all
  ground); meta.json adds the excitation law (E*_t = the oracle's §3.6 CHEM group-4 draw, G_x = 10 set explicitly)
  and the kinetic-lock law, arm A, in EVERY arm: χ_t = the §3.1 CHEM group-5 draw and ΔG = the oracle Simulation's
  own §3.7 table, which is G1·max(0, cos(χa + χb))^8 at G1 = 9 (= Chemistry.lock_table(), checked exactly) in the *9
  arms, and all zeros with the override G1 = 0 in the *0 arms. Lock flag on with G1 = 0 and arm A is v0.3 bit for
  bit (§6.9); the smoke checks it against a lock-off twin. So D9/D0 (and E9/E0) share every random number.
  Runs: 3000 τ from step 700 000 (run seed 1, Philox counters continuing from the exp-003 state, as exp-012c),
  histogram with xpair every 25 τ (0.4 σ bins), profile with exc every τ, snapshots every 10 τ; only the late-window
  snapshots ([1500, 3000] τ past the start, 151) are kept. Sets (A2.1): pilot = 1003, 1007 (part of the main set);
  main = 1011, 1016, 1029, 1034 (the pilot runs count, they are not rerun); ext = 1037, 1041, 1043, 1044, 1055, 1060.

Analysis (README "Outcome → action", "Measurements", amendments R1–R5, A2, A3). t is τ past the start (700 τ).
  pair     primary pair of s: the storage-capable pair (screen rule) with the largest B, ties lower a then lower b;
           the others are secondary (descriptive). Scarce type (R5): the pair type with the smaller global
           (drawn) fraction, ties to the lower index; for a homo-pair a–a it is a.
  stock    per snapshot: far primary-pair bonds (bond midpoint, canonical torus midpoint, d ≥ ℓ_S = 4.7 σ from the
           vent edge r_e = 9.6 σ) / far scarce atoms (by position) in the same snapshot; block i = the snapshots in
           (1500 + 100i, 1600 + 100i] (10 each; exp-012c's end-labelled rule); block value = mean of its snapshots.
  z (A2.2, A3 F1/F2) every block-based z: ρ̂ = lag-1 autocorrelation of the block series d, clipped to [0, 0.98];
           n_eff = n(1 − ρ̂)/(1 + ρ̂) ≥ 2; SE = sd/√n_eff; t = mean/SE, df = n_eff − 1 → equivalent z
           (exp012c.z_equiv). The uncorrected z (n_eff = n = 15, df 14) is reported alongside; flags rho_clipped and
           neff_floored per decision z (ar1_sample).
  Δ_s      d_i = [D9 − E9] − [D0 − E0] per block i (paired by index across the four arms); Δ_s = mean d, z as above.
           Floor (A2.3, F3): Δ_s ≥ 0.05 × mean D0 stock AND Δ_s × n_sc ≥ 10 bonds, n_sc = mean far scarce-atom count
           per snapshot in D0. Stores (R2) iff floor and z ≥ 3.5 and Δ_s over blocks 11–15 (last 500 τ) passes the
           same floor (no z on the last part). Null mode of a non-storing chemistry (F4): i_no_mechanism (0 far
           coupled primary Forms in D9, whole run), ii_sparse (mean far D9 primary bonds < 10), else iii_undetected.
  O1–O3    far zone, d ≥ ℓ_S. O1 = bond ends of far atoms / (2 × far atoms), O3 = Σ B over those bond ends / (2 × far
           atoms), per type, composition-standardised to D0's far-zone type fractions (exp012c.std_series), block sums
           from the snapshots; decision versions EXCLUDE bonds of every storage-capable pair of s (R1); the versions
           that include them, and exp-012c's profile-based O1/O3 (100 τ units, incl.), are descriptive. O2 = bond-
           weighted mean size of molecules whose centroid is far (exp012c.o2_snapshot), block mean. Difference of
           differences d_i = [D9 − D0] − [E9 − E0]; Δ = mean d / |mean D0|; A2.2 z. Effect iff |Δ| ≥ 0.02 (R1) and
           |z| ≥ 3.8; chemistry s organises iff any of O1, O2, O3 has an effect.
  row 1    any run's ledger does not close (progress ledger_error 0, ledger.csv ok, nominal closure Σ H = Δ(Σ B +
           Σ e E*, E* at the engine's f32) within 1e-3 kT); the smoke's G1 = 0 / lock-off nesting is not bit-identical; or in E9 or E0 of any
           chemistry the primary-pair near − far stock (per block, A2.2 z) has |z| > 3 AND |mean near − far| × the
           mean near-zone scarce-atom count of E0 ≥ 5 bonds (A2.4, F3).
  rows     n = number of storing main chemistries. n ≥ 3: row 2 if ≥ 1 storing chemistry organises, else row 3;
           n = 2: row 4 (run ext; then 12 chemistries: ≥ 6 → rows 2/3, ≤ 2 → row 5, else "stays mixed" with the
           storing fraction and its Clopper–Pearson 95% CI); n ≤ 1: row 5.
  R3 power `analyze --pilot`: SE of d (A2.2 SE, uncorrected alongside) for 1003 and 1007 and the minimum detectable
           Δ = 3.5 × SE (and with the t critical value at df = n_eff − 1), per atom and in bonds.

Resolved ambiguities (decided before any run; the lead may overrule):
  A1  Screen fractions are the drawn Dirichlet fractions of the chemistry (the table property); counts/N give the
      same 26 seeds (selftest).
  A2  G1 = 0 arms use the lock flag ON with physics_overrides G1 = 0 (arm A), which is what the smoke nesting
      tests against the lock-off twin. The lock-off twin is built for the smoke only.
  A3  Far/near: bonds by canonical midpoint, atoms by own position (exp-012e). "Near" for the row 1 gradient is
      everything not far (d < ℓ_S, vent interior included), as exp-012e.
  A4  Row 1 gradient: E9 and E0 separately, primary pair, near − far stock per block, one-sample A2.2 z; any
      firing (A2.4) in any analysed chemistry gives row 1 (no multiplicity correction, as exp-012e). F3: both E arms
      use E0's near-zone scarce count for the 5-bond floor; the descriptive D arms use D0's.
  A5  R2: "the same floor" is the full-window floor: last-500 Δ_s ≥ 0.05 × mean D0 stock over 15 blocks and
      last-500 Δ_s × n_sc ≥ 10 bonds, with the full-window n_sc.
  A6  O1/O3 decision versions need per-pair bond ends, which the radial profile does not carry, so they are
      computed from the late-window snapshots (10 per block); f0 = D0's far type fractions over the same snapshots.
  A7  Row 2 needs an organisation effect in a STORING chemistry. If ≥ 3 store and only non-storing chemistries show
      an effect, no row matches literally; the tool records row 3 with a flag naming them.
  A8  Row 4 extension, "Bonferroni recomputed over 12": the implied family-wise α of the preregistered thresholds is
      kept and divided over the new number of tests: α_s = 6·P(Z > 3.5) one-sided → z = Φ⁻¹(1 − α_s/12) = 3.68;
      α_o = 18·P(|Z| > 3.8) two-sided → z = Φ⁻¹(1 − α_o/72) = 3.97 (reproduces 3.5 and 3.8 at 6 chemistries).
      The extension's 12-chemistry storage calls use z ≥ 3.68 for all 12 (the first six included).
  A9  "Stays mixed": the storing fraction k/12 with the Clopper–Pearson 95% CI.
  A10 Pilot stop rule counts far coupled primary-pair Forms in D9 over the whole run (0–3000 τ, xpair, far bins:
      bin centre d ≥ ℓ_S); the late-window count is reported alongside.
  A11 Coupled attribution (descriptive): gross coupled primary-pair Forms in far bins per far scarce atom per τ
      (atom-time from the profile), late window, 100 τ-unit bootstrap; births = coupled + plain Forms + Swap-gained.
  A12 Catalyst census: at far primary-pair bonds in every late snapshot, Λ = Σ λ over atoms within r_cat of the
      midpoint (participants excluded; §6.3, chemistry's λ table) and n = number of atoms with λ > 0 there.
  A13 Smoke R4 "suppressed": all-zone plain primary-pair Forms in 20 τ, D9/D0 < 0.1 with D0 > 0 (e^−ΔG reported).
  A14 Counts per snapshot (n_sc, near counts, bond means) are means over the 150 block snapshots (t = 1500 is in no
      block). The 1e-3 floor is gone (A2.3).
  A15 Nominal closure books E* at the engine's f32 value (exact to ~1e-12 in the smoke; with f64 E* it is off by
      n_excited(final) × (E*_f64 − E*_f32) ≈ 4e-6 kT at 60 excited atoms, bounded, reported as abs_diff_f64_Estar).
  A16 The engine's ΔG (config.json, final_state) can differ from the export's by 1 ULP (2.8e-17 seen; serde_json's
      default float parser). check_config accepts ≤ 1e-12 and identity after the f32 cast the kernels use.
  A17 A zero-variance block series (all blocks identical, e.g. no bonds at all) is untestable: z = 0, flagged
      zero_variance (it never stores, never organises, never fires row 1).
  A18 F2 rho_clipped flags the 0.98 upper clip. The lower clip at 0 (negative ρ̂, about half of white-noise series
      at n = 15) is recorded as rho_clipped_low, not flagged: it only stops n_eff exceeding n. Note: with the mean
      removed, the lag-1 ρ̂ of 15 values cannot exceed cos(π/8) = 0.924, so the 0.98 clip never binds on the
      15-block decision series (only on longer ones); the n_eff floor binds for ρ̂ > 13/17 = 0.765 (df = 1).
  A21 Calibration (selftest, Monte Carlo of a 15-block AR(1) null): the correction cuts but does not remove the
      excess false-positive rate, because ρ̂ is biased low at n = 15. P(z ≥ 3.5), nominal 2.3e-4: ρ = 0.5
      uncorrected 0.015 / corrected 0.005; ρ = 0.7 0.056 / 0.015; ρ = 0.9 0.21 / 0.040. Implemented as
      preregistered; reported to the lead.
  A19 The AR(1) correction does not neutralise a frozen numerator over a white-noise denominator (k frozen bonds /
      a fluctuating scarce count has ρ̂ ≈ 0 and a huge z); the bond floors (10 storage, 5 gradient) are the guard
      there (selftest).
  A20 F4 uses the whole-run far coupled Forms count (as the A10 stop rule) and the mean far primary bonds in D9 over
      the block snapshots; a chemistry without a histogram gets null_mode "unknown_no_histogram".
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import dataclasses
import hashlib
import json
import math
import os
import pathlib
import shutil
import statistics
import subprocess
import sys
import tempfile
import threading
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exp010b as X  # noqa: E402  (bins, run_done, now_iso, git_commit)
import exp012b as Y  # noqa: E402  (geometry, boot_weights, nominal_energy)
import exp012c as E  # noqa: E402  (z_equiv, zone_bins, std_series, o2_snapshot, load_run)
import exp012e as Z  # noqa: E402  (TP, Hist, RunCtx, continuation/tracking/survival, one_sample, s_stat, …)

REPO, BIN, RUNS = X.REPO, X.BIN, X.RUNS
EXP_DIR = REPO / "lab" / "experiments" / "exp-013-storage-trackB"
EXPORTS = RUNS / "exp-013-exports"
LOG_ROOT = RUNS / "exp-013-logs"
STATUS = RUNS / "exp-013-runner.json"
SMOKE_DIR = RUNS / "exp-013-smoke"
SIDECAR = "exp013-run.json"
os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())

# ============================================================================ preregistered constants (one block)
# README "Storage-capable pairs", "Chemistries", "Outcome → action", "Setup", "Pilot", amendments R1–R5. Edit here.
SCREEN_SEEDS = tuple(range(1001, 1121))                  # A2.1: exp-003's 120 chemistry seeds (1001–1120)
SCREEN_EXPECTED = (1003, 1007, 1011, 1016, 1029, 1034, 1037, 1041, 1043, 1044, 1055, 1060, 1062, 1071, 1073, 1085,
                   1086, 1089, 1092, 1094, 1095, 1099, 1101, 1102, 1103, 1115)   # A2.1: 26 of 120
TWO_PAIR_EXPECTED = (1007, 1016, 1029)                  # main-set chemistries with two pairs (A2.1 list; derived)
DG_MIN = 6.0                                            # ΔG_ab ≥ 6 (⅔·G1)
B_MIN = 1.5                                             # B_ab ≥ 1.5
FRAC_MIN = 0.08                                         # min(f_a, f_b) ≥ 0.08
MAIN = (1003, 1007, 1011, 1016, 1029, 1034)             # A2.1: first six qualifying seeds in seed order
PILOT = (1003, 1007)                                    # A2.1: part of the main set
EXTENSION = (1037, 1041, 1043, 1044, 1055, 1060)        # A2.1: row 4 only
SETS = {"pilot": PILOT, "main": tuple(c for c in MAIN if c not in PILOT), "ext": EXTENSION}
ARMS = ("D9", "E9", "D0", "E0")
ARM_G1 = {"D9": 9.0, "E9": 9.0, "D0": 0.0, "E0": 0.0}
ARM_DRIVE = {"D9": "D", "E9": "E", "D0": "D", "E0": "E"}
T_V = {"D": 3.0, "E": 1.0}
G1 = 9.0                                                # §9; the *9 arms use it, the *0 arms override G1 = 0
LOCK_ARM = "A"
G_X = 10.0                                              # ADR-0022 A1, set explicitly
ESTAR_RANGE = (3.0, 7.0)                                # §3.6 prior
KAPPA0 = 3.0
R_CAT = Z.R_CAT
START_STEP = 700_000                                    # exp-003 final state (700 τ)
RUN_TAU = 3000                                          # 3000 τ past the start (total age 3700 τ)
LATE = (1500.0, 3000.0)                                 # late window (τ past the start), 15 blocks of 100 τ
BLOCK_TAU = 100.0
SNAP_TAU = 10.0                                         # snapshots every 10 τ; late window kept (151)
LAST_TAU = 500.0                                        # R2: blocks 11–15
S_SPAN = 100.0                                          # S(100), non-overlapping windows (exp-012e R1)
HIST_EVERY = 25_000                                     # 25 τ histogram blocks, with xpair
PROFILE_EVERY = 1_000                                   # profile with exc every τ
N_OBS = 1_000
REL_FLOOR = 0.05                                        # storage floor, relative to mean D0 stock
BOND_FLOOR = 10.0                                       # A2.3/F3: Δ_s × mean far scarce atoms (D0) ≥ 10 bonds
GRAD_BOND_FLOOR = 5.0                                   # A2.4/F3: |near − far| × near scarce atoms (E0) ≥ 5 bonds
RHO_CLIP = (0.0, 0.98)                                  # A2.2/F1: lag-1 autocorrelation clip
NEFF_MIN = 2.0                                          # A2.2: n_eff floor
Z_STORE = 3.5                                           # one-sided, Bonferroni over 6 chemistries
N_STORE_TESTS = 6
ORG_DELTA = 0.02                                        # R1 (was 0.05)
ORG_Z = 3.8                                             # two-sided, Bonferroni over 6 × 3
N_ORG_TESTS = 18
ORG_METRICS = ("O1", "O2", "O3")
CHECK_Z = 3.0                                           # row 1: E-arm near − far gradient |z| > 3 (A2.2 z)
ROW_STORE_MIN, ROW_MIXED, ROW_NONE_MAX = 3, 2, 1        # of 6
EXT_STORE_MIN, EXT_NONE_MAX = 6, 2                      # of 12
MDD_Z = 3.5                                             # R3: minimum detectable Δ = 3.5 × SE
N_BOOT = 10_000
BOOT_SEED = 13013
ELL_S = X.ELL_S                                         # 4.7 σ
R_E = X.R_E                                             # 9.6 σ
CLOSURE_TOL = 1e-3                                      # nominal closure, kT (exp-012b)
MAX_JOBS = 4
SMOKE_CHEM = 1003                                       # pilot chemistry with an exp-003 start state
SMOKE_TAU = 20
SMOKE_HIST_EVERY = 5_000
SMOKE_SNAP_EVERY = 1_000
SUPPRESS_MAX = 0.1                                      # A13
POLL_S = 20.0
PHYS_EXPECTED = {"k_att": 100.0, "dt": 0.001, "G0": 4.0, "G0s": 3.0, "kappa0": KAPPA0, "r_cat": R_CAT}

ACTIONS = {
    1: "Check fails: stop and debug. Nothing is interpreted.",
    2: "Storage carries over and organises: record 'drawn chemistry stores, and storage organises the bulk'. Next: "
       "build the condensate detector; unpark exp-011a; preregister an organisation study on v0.4.",
    3: "Storage without organisation: record 'storage carries over; organisation does not follow at N = 10⁴, "
       "3000 τ'. Next: STRATEGY turns to the §3.5 prior review and to exp-011b (time-varying drive), each with its "
       "own value-of-information check.",
    4: "Mixed (exactly 2 of 6 store): run the extension set (six more, same design) and apply rows 2, 3 and 5 to the "
       "12 chemistries with thresholds ≥ 6 and ≤ 2 of 12, Bonferroni recomputed over 12.",
    5: "Storage does not carry over: record 'Track A storage does not carry over to drawn chemistry'. Diagnose from "
       "the descriptive data. Next: a design question with its own ADR, not more runs.",
}
MIXED_ACTION = ("Stays mixed after the extension: record the storing fraction with its CI as the result, and compare "
                "storers and non-storers descriptively.")


def z_store_thr(n_chem):
    """A8: one-sided z keeping the implied family-wise α of 3.5 over 6 chemistries."""
    nd = statistics.NormalDist()
    a = N_STORE_TESTS * (1.0 - nd.cdf(Z_STORE))
    return nd.inv_cdf(1.0 - a / n_chem)


def z_org_thr(n_chem):
    """A8: two-sided z keeping the implied family-wise α of 3.8 over 6 × 3 tests."""
    nd = statistics.NormalDist()
    a = N_ORG_TESTS * 2.0 * (1.0 - nd.cdf(ORG_Z))
    return nd.inv_cdf(1.0 - a / (len(ORG_METRICS) * n_chem) / 2.0)


TP_MAIN = Z.TP(late=LATE, block=BLOCK_TAU, coarse=SNAP_TAU, s_span=S_SPAN, last_part=LAST_TAU)
TP_SMOKE = Z.TP(late=(0.0, float(SMOKE_TAU)), block=5.0, coarse=1.0, s_span=5.0, last_part=10.0,
                fine=(0.0, float(SMOKE_TAU)))


def tstep(t):
    return int(round(t * 1000))


def sha(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


# ============================================================================ screen (tables only)
def chem_tables(seed):
    """The seed's v0.4 tables from the oracle's own draws (§3.5, §3.6 group 4, §3.1 group 5, §3.7 at G1 = 9)."""
    sys.path.insert(0, str(REPO / "oracle"))
    from ark_oracle.chemistry import Chemistry, round_counts
    from ark_oracle.config import DEFAULT_PHYSICS as P
    assert P.G1 == G1 and P.n_cat == 8 and (P.Estar_lo, P.Estar_hi) == ESTAR_RANGE
    c = Chemistry.from_seed(int(seed), P)
    return {"seed": int(seed), "K": int(c.K), "valence": [int(v) for v in c.valence],
            "fractions": [float(f) for f in c.fractions], "counts": [int(x) for x in round_counts(c.fractions, 10_000)],
            "B": np.asarray(c.B, float), "lam": np.asarray(c.lam, float),
            "Estar": [float(x) for x in c.excitation_energies(P)], "chi": [float(x) for x in c.kinetic_angles()],
            "dG": np.asarray(c.lock_table(P), float)}


def storage_pairs(t, frac_key="fractions"):
    """README screen rule over pairs a ≤ b (homo-pairs included)."""
    K = t["K"]
    f = np.asarray(t[frac_key], float)
    if frac_key == "counts":
        f = f / f.sum()
    Es = t["Estar"]
    out = []
    for a in range(K):
        for b in range(a, K):
            dG, B = float(t["dG"][a, b]), float(t["B"][a, b])
            if dG >= DG_MIN and B >= B_MIN and max(Es[a], Es[b]) >= B and min(f[a], f[b]) >= FRAC_MIN:
                out.append({"a": a, "b": b, "dG": dG, "B": B, "Estar_max": max(Es[a], Es[b]),
                            "f_min": float(min(f[a], f[b]))})
    return out


def order_pairs(pairs):
    """Primary first: largest B, ties lower a, then lower b; the rest in the same order."""
    return sorted(pairs, key=lambda p: (-p["B"], p["a"], p["b"]))


def scarce_type(a, b, fractions):
    """R5: the pair type with the smaller global fraction; ties to the lower index; a homo-pair gives a."""
    if a == b:
        return a
    fa, fb = fractions[a], fractions[b]
    if fa < fb:
        return a
    if fb < fa:
        return b
    return min(a, b)


_INFO = {}


def chem_info(seed):
    """Pairs (primary first), scarce types and the tables of one chemistry (cached)."""
    if seed not in _INFO:
        t = chem_tables(seed)
        prs = order_pairs(storage_pairs(t))
        for p in prs:
            p["scarce"] = scarce_type(p["a"], p["b"], t["fractions"])
        _INFO[seed] = {**t, "pairs": prs}
    return _INFO[seed]


def ci_light(seed):
    """The picklable part used by the run summaries."""
    t = chem_info(seed)
    return {"seed": seed, "K": t["K"], "pairs": [(p["a"], p["b"]) for p in t["pairs"]],
            "scarce": [p["scarce"] for p in t["pairs"]], "fractions": t["fractions"], "valence": t["valence"]}


def run_screen(seeds=SCREEN_SEEDS):
    rows = []
    for s in seeds:
        t = chem_tables(s)
        prs = order_pairs(storage_pairs(t))
        prc = storage_pairs(t, "counts")
        if prs:
            for p in prs:
                p["scarce"] = scarce_type(p["a"], p["b"], t["fractions"])
            rows.append({"seed": s, "K": t["K"], "fractions": t["fractions"], "valence": t["valence"],
                         "Estar": t["Estar"], "pairs": prs, "primary": [prs[0]["a"], prs[0]["b"]],
                         "scarce_type": prs[0]["scarce"], "same_with_counts": len(prc) == len(prs)})
        elif prc:
            rows.append({"seed": s, "pairs": [], "counts_only": prc})
    return rows


def exp003_has(chem):
    return all((RUNS / f"exp-003-c{chem}-{dv}" / "final_state" / "meta.json").exists() for dv in ("D", "E"))


def cmd_screen():
    t0 = time.time()
    rows = run_screen()
    q = [r["seed"] for r in rows if r["pairs"]]
    exp3 = sorted({int(p.name.split("-c")[1].split("-")[0]) for p in RUNS.glob("exp-003-c*-D")})
    doc = {"id": "exp-013", "created": X.now_iso(), "git_commit": X.git_commit(),
           "rule": {"dG_min": DG_MIN, "B_min": B_MIN, "Estar_max_ge_B": True, "frac_min": FRAC_MIN, "G1": G1,
                    "pairs": "a ≤ b, homo-pairs included; fractions = the drawn §3.5 Dirichlet fractions"},
           "seeds_screened": [SCREEN_SEEDS[0], SCREEN_SEEDS[-1]], "n_screened": len(SCREEN_SEEDS),
           "n_qualifying": len(q), "qualifying": q, "matches_README": q == list(SCREEN_EXPECTED),
           "fraction": len(q) / len(SCREEN_SEEDS),
           "main": [s for s in q[:6]], "extension": q[6:12],
           "main_matches_README": q[:6] == list(MAIN) and q[6:12] == list(EXTENSION),
           "two_pair_chemistries_in_main": [r["seed"] for r in rows if r["pairs"] and len(r["pairs"]) > 1
                                            and r["seed"] in MAIN],
           "exp003_start_states": {"chemistry_seeds_present": [exp3[0], exp3[-1]] if exp3 else None,
                                   "n": len(exp3),
                                   "missing_for": [s for s in MAIN + EXTENSION if not exp003_has(s)]},
           "same_set_with_counts_over_N": all(r.get("same_with_counts", True) for r in rows if r["pairs"])
                                          and not any(r.get("counts_only") for r in rows),
           "chemistries": rows}
    if exp3:
        in3 = [s for s in q if exp003_has(s)]
        doc["exp003_start_states"]["qualifying_with_start_state"] = in3
        doc["exp003_start_states"]["n_qualifying_with_start_state"] = len(in3)
    EXP_DIR.mkdir(parents=True, exist_ok=True)
    (EXP_DIR / "screen.json").write_text(json.dumps(doc, indent=1, default=float))
    print(f"screen {SCREEN_SEEDS[0]}–{SCREEN_SEEDS[-1]}: {len(q)} of {len(SCREEN_SEEDS)} qualify "
          f"({100 * len(q) / len(SCREEN_SEEDS):.1f}%), README list {'reproduced' if doc['matches_README'] else 'NOT reproduced'}")
    print("qualifying:", ", ".join(map(str, q)))
    for r in rows:
        if r["pairs"] and r["seed"] in MAIN + EXTENSION:
            print(f"  {r['seed']}: " + "; ".join(f"({p['a']},{p['b']}) B {p['B']:.3f} ΔG {p['dG']:.2f} "
                                                 f"E*max {p['Estar_max']:.2f} fmin {p['f_min']:.3f} scarce {p['scarce']}"
                                                 for p in r["pairs"]) + "   [primary first]")
    miss = doc["exp003_start_states"]["missing_for"]
    if miss:
        print(f"WARNING: no exp-003 start state for {miss} (exp-003 chemistry seeds are "
              f"{doc['exp003_start_states']['chemistry_seeds_present']}); those chemistries cannot be built.")
    print(f"wrote {EXP_DIR / 'screen.json'} ({time.time() - t0:.1f}s)")
    return doc


# ============================================================================ exports
def src_state(chem, drive):
    return RUNS / f"exp-003-c{chem}-{drive}" / "final_state"


def export_dir(arm, chem):
    return EXPORTS / f"{arm}-c{chem}"


def spec_label(lock, arm=LOCK_ARM):
    """The oracle's run label (spec v0.4 'Run label'): v0.4 for lock-on arm A where the oracle says so."""
    sys.path.insert(0, str(REPO / "oracle"))
    import ark_oracle.config as oc
    if hasattr(oc, "spec_version_for"):
        return oc.spec_version_for(True, bool(lock), arm)
    return oc.SPEC_VERSION_KINETIC_LOCK if lock else oc.SPEC_VERSION_EXCITATION


def lock_formula(chi, g1):
    """§3.7 recomputed here: G1·max(0, cos(χa + χb))^8."""
    c = np.asarray(chi, float)
    return float(g1) * np.maximum(0.0, np.cos(c[:, None] + c[None, :])) ** 8


def build_export(arm, chem, out, lock=True):
    """README "Setup": the exp-003 final state with the excitation law (E* drawn, e = 0, G_x = 10) and the kinetic
    lock (arm A; G1 = 9, or the override G1 = 0) switched on; lock=False builds the smoke's v0.3 lock-off twin."""
    import ark_export as ax
    from ark_oracle.chemistry import Chemistry
    from ark_oracle.config import DEFAULT_PHYSICS
    from ark_oracle.simulation import Simulation
    drive, g1 = ARM_DRIVE[arm], ARM_G1[arm]
    src = src_state(chem, drive)
    if not (src / "meta.json").exists():
        raise FileNotFoundError(f"no exp-003 start state {src}")
    meta = json.loads((src / "meta.json").read_text())
    assert meta["step"] == START_STEP and meta["run_seed"] == 1 and meta["chem_seed"] == chem, meta["step"]
    assert meta["chemistry"].get("track") == "B" and meta["spec_version"] == "v0.2.3"
    assert all(v["T"] == T_V[drive] and v["R"] == X.R_V for v in meta["vents_cfg"]) and len(meta["vents_cfg"]) == 4
    over = {"G_x": G_X}
    if lock and g1 != G1:
        over["G1"] = float(g1)
    cfg = ax.make_config(meta["n"], meta["l"], meta["chem_seed"], meta["run_seed"], meta["vents_cfg"],
                         integrator=meta["integrator"], dt=meta["physics"]["dt"], chemistry=meta["chemistry_cfg"],
                         overrides=over, law_excitation=True, law_kinetic_lock=lock,
                         kinetic_lock_arm=LOCK_ARM)
    sim = Simulation(cfg)
    ph = sim.phys
    assert ph.G_x == G_X and (ph.Estar_lo, ph.Estar_hi) == ESTAR_RANGE and abs(sim.p_x - 0.1) < 1e-15
    for k, v in PHYS_EXPECTED.items():
        assert getattr(ph, k) == v, (k, getattr(ph, k))
    assert np.allclose(sim.Btab, meta["b"], rtol=0, atol=1e-12) and np.allclose(sim.eps, meta["eps"], rtol=0, atol=1e-12)
    assert np.allclose(sim.lam, meta["lam"], rtol=0, atol=1e-12)
    assert [int(v) for v in sim.valence] == meta["valence"]
    types = np.fromfile(src / "types.i32", "<i4")
    assert np.array_equal(types, sim.types), "type layout differs from the oracle's INIT draw"
    es = [float(x) for x in sim.Estar]
    assert es == [float(x) for x in Chemistry.draw_excitation(chem, sim.chem.K, ph)]
    assert all(ESTAR_RANGE[0] <= x <= ESTAR_RANGE[1] for x in es), es
    m = dict(meta)
    m["spec_version"] = spec_label(lock)
    m["Estar"] = es
    m["law_excitation"] = True
    m["n_excited"] = 0
    m["physics"] = {**meta["physics"], "G_x": G_X, "Estar_lo": ESTAR_RANGE[0], "Estar_hi": ESTAR_RANGE[1]}
    m["physics_overrides"] = {**meta.get("physics_overrides", {}), **over}
    if lock:
        assert sim.law_lock and sim.lock_arm == LOCK_ARM and ph.G1 == g1
        chi = [float(x) for x in sim.chi]
        assert chi == [float(x) for x in Chemistry.draw_kinetic_angles(chem, sim.chem.K)]
        dG = np.asarray(sim.dG, float)
        # R4: the exported table is the oracle's own, = Chemistry.lock_table() at this G1, = the §3.7 formula
        assert np.array_equal(dG, Chemistry.from_seed(chem, ph).lock_table(ph))
        assert np.array_equal(dG, lock_formula(chi, g1)) or np.abs(dG - lock_formula(chi, g1)).max() <= 1e-12
        if g1 == G1:
            assert np.array_equal(dG, Chemistry.from_seed(chem, DEFAULT_PHYSICS).lock_table(DEFAULT_PHYSICS))
        else:
            assert not np.any(dG)
        m["physics"]["G1"] = float(g1)
        m["law_kinetic_lock"] = True
        m["kinetic_lock_arm"] = LOCK_ARM
        m["chi"] = chi
        m["dG"] = dG.tolist()
    else:
        assert not sim.law_lock
    m.update({"experiment": "exp-013", "condition": arm if lock else f"{arm} lock-off twin (smoke)",
              "source_state": str(src), "track": "B (drawn; E* CHEM group 4, χ CHEM group 5)"})
    changed = sorted(k for k in set(m) | set(meta) if m.get(k) != meta.get(k))
    allowed = {"spec_version", "Estar", "law_excitation", "n_excited", "physics", "physics_overrides", "experiment",
               "condition", "source_state", "track", "law_kinetic_lock", "kinetic_lock_arm", "chi", "dG"}
    assert set(changed) <= allowed, changed
    pch = sorted(k for k in set(m["physics"]) | set(meta["physics"]) if m["physics"].get(k) != meta["physics"].get(k))
    assert set(pch) == ({"G_x", "Estar_lo", "Estar_hi"} | ({"G1"} if lock else set())), pch
    tmp = pathlib.Path(str(out) + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    for f in ("pos.f64", "types.i32", "bonds.i32", "events.json"):
        shutil.copyfile(src / f, tmp / f)
    np.zeros(meta["n"], np.int8).tofile(tmp / "e.i8")
    (tmp / "meta.json").write_text(json.dumps(m, indent=1))
    out = pathlib.Path(out)
    shutil.rmtree(out, ignore_errors=True)
    tmp.rename(out)
    return {"arm": arm, "chem": chem, "dir": str(out), "lock": lock, "G1": g1 if lock else None,
            "spec_version": m["spec_version"], "Estar": es,
            "same_bytes_as_source": all(sha(out / f) == sha(src / f) for f in ("pos.f64", "types.i32", "bonds.i32",
                                                                                 "events.json"))}


def all_chems():
    return tuple(MAIN) + tuple(EXTENSION)


def cmd_build(force=False):
    os.environ.setdefault("NUMBA_NUM_THREADS", "4")
    EXPORTS.mkdir(parents=True, exist_ok=True)
    rep, missing = [], []
    for chem in all_chems():
        if not exp003_has(chem):
            missing.append(chem)
            print(json.dumps({"chem": chem, "error": f"no exp-003 start state ({src_state(chem, 'D')})"}), flush=True)
            continue
        for arm in ARMS:
            d = export_dir(arm, chem)
            if (d / "meta.json").exists() and not force:
                r = {"arm": arm, "chem": chem, "dir": str(d), "existing": True}
            else:
                t0 = time.time()
                r = build_export(arm, chem, d)
                r["seconds"] = round(time.time() - t0, 1)
            rep.append(r)
            print(json.dumps(r), flush=True)
    (EXPORTS / "build.json").write_text(json.dumps({"built": X.now_iso(), "git_commit": X.git_commit(),
                                                    "exports": rep, "missing_start_state": missing}, indent=1))
    if missing:
        print(f"MISSING start states for {missing}: those chemistries were not built", flush=True)
    return not missing


def check_export(arm, chem):
    """Selftest: one export against the README and the oracle (tables, flags, ΔG = lock_table, byte copies)."""
    d = export_dir(arm, chem)
    if not (d / "meta.json").exists():
        return None
    from ark_oracle.chemistry import Chemistry
    from ark_oracle.config import DEFAULT_PHYSICS
    errs = []
    m = json.loads((d / "meta.json").read_text())
    src = src_state(chem, ARM_DRIVE[arm])
    for f in ("pos.f64", "types.i32", "bonds.i32", "events.json"):
        if sha(d / f) != sha(src / f):
            errs.append(f"{f} is not a byte copy of {src}")
    e = np.fromfile(d / "e.i8", "i1")
    if len(e) != m["n"] or np.any(e != 0):
        errs.append("e.i8 not all ground")
    t = chem_info(chem)
    if m.get("Estar") != t["Estar"]:
        errs.append("Estar ≠ CHEM group-4 draw")
    if m.get("chi") != t["chi"]:
        errs.append("chi ≠ CHEM group-5 draw")
    dG = np.array(m.get("dG"), float)
    want = t["dG"] if ARM_G1[arm] == G1 else np.zeros_like(t["dG"])
    if not np.array_equal(dG, want):
        errs.append("dG ≠ Chemistry.lock_table() (G1 9) / zeros (G1 0)")
    if ARM_G1[arm] == G1 and not np.array_equal(dG, Chemistry.from_seed(chem, DEFAULT_PHYSICS).lock_table(DEFAULT_PHYSICS)):
        errs.append("dG ≠ oracle lock_table")
    if not (m.get("law_kinetic_lock") is True and m.get("kinetic_lock_arm") == LOCK_ARM and m.get("law_excitation")):
        errs.append("law flags")
    po = m.get("physics_overrides") or {}
    if po.get("G_x") != G_X or (ARM_G1[arm] == 0.0) != ("G1" in po) or (ARM_G1[arm] == 0.0 and po["G1"] != 0.0):
        errs.append(f"overrides {po}")
    if m["physics"].get("G1") != ARM_G1[arm] or m["physics"].get("G_x") != G_X:
        errs.append("physics G1 / G_x")
    # the exp-003 meta tables (used by the engine) and today's oracle draw agree to ≤ 4.4e-16 (ULPs; exp012c's 1e-12)
    if not np.allclose(m["b"], t["B"], rtol=0, atol=1e-12) or not np.allclose(m["lam"], t["lam"], rtol=0, atol=1e-12):
        errs.append("B / lam ≠ the oracle's tables")
    if m["valence"] != t["valence"] or m["type_counts"] != t["counts"]:
        errs.append("valence / counts")
    if m["spec_version"] != spec_label(True):
        errs.append(f"spec {m['spec_version']}")
    if {v["T"] for v in m["vents_cfg"]} != {T_V[ARM_DRIVE[arm]]} or m["step"] != START_STEP or m["run_seed"] != 1:
        errs.append("vents / step / seed")
    return errs


# ============================================================================ runs
def run_id(arm, chem):
    return f"exp-013-c{chem}-{arm}"


def plan(which):
    if which not in SETS:
        raise SystemExit(f"unknown set {which}")
    return [{"id": run_id(arm, chem), "arm": arm, "chem": chem, "set": which, "start_step": START_STEP,
             "steps": tstep(RUN_TAU), "state": str(export_dir(arm, chem))} for chem in SETS[which] for arm in ARMS]


def all_runs():
    return {(r["chem"], r["arm"]): r for w in SETS for r in plan(w)}


def keep_steps(tp=TP_MAIN, start=START_STEP):
    return {start + tstep(t) for t in tp.coarse_times()}


def engine_cmd(r, out=None, run_id_=None, steps=None, hist_every=None, snap_every=None):
    return [str(BIN), "run", "--state", r["state"], "--steps", str(steps or r["steps"]), "--n-obs", str(N_OBS),
            "--run-id", run_id_ or r["id"], "--experiment", "exp-013", "--out", str(out or RUNS),
            "--rxn-hist-width", str(X.HIST_W), "--rxn-hist-bins", str(X.HIST_BINS),
            "--hist-every", str(hist_every or HIST_EVERY), "--profile-every", str(PROFILE_EVERY),
            "--snapshot-every", str(snap_every or tstep(SNAP_TAU))]


def read_sidecar(rdir):
    try:
        return json.loads((pathlib.Path(rdir) / SIDECAR).read_text())
    except Exception:
        return None


def kept_complete(rdir):
    sd = pathlib.Path(rdir) / "snapshots"
    return all((sd / f"pos_{s}.f32").exists() and (sd / f"bonds_{s}.i32").exists() for s in keep_steps())


def is_done(r, root=None):
    rdir = (root or RUNS) / r["id"]
    sc = read_sidecar(rdir)
    if sc is None:
        return False
    return (X.run_done(rdir, r["start_step"] + r["steps"]) and kept_complete(rdir)
            and all(sc.get(k) == r[k] for k in ("arm", "chem", "start_step", "steps")))


def in_progress_elsewhere(r, stale_s=600):
    p = RUNS / r["id"] / "progress.json"
    if not p.exists():
        return False
    try:
        pr = json.loads(p.read_text())
    except Exception:
        return False
    return pr.get("status") != "done" and time.time() - p.stat().st_mtime < stale_s


def accepted_labels():
    return {spec_label(True), "v0.4-draft", "v0.4"}


def check_config(r, rdir, lock_arm=LOCK_ARM):
    """The engine used the export's laws, arm, ΔG (source export, = the §3.7 table at the arm's G1), E*, vents.
    lock_arm: the ADR-0023 arm the run must have used (exp-013: A; exp-015 also checks F)."""
    cfg = json.loads((pathlib.Path(rdir) / "config.json").read_text())
    em = json.loads((pathlib.Path(r["state"]) / "meta.json").read_text())
    ex = cfg.get("excitation") or {}
    kl = cfg.get("kinetic_lock") or {}
    errs = []
    # E*: same 1-ULP serde_json parse tolerance as ΔG below (seen: c1007, 4.4e-16); the kernels use the f32 cast.
    ea, eb = np.array(ex.get("Estar", []), float), np.array(em["Estar"], float)
    estar_ok = ea.shape == eb.shape and (ea.size == 0 or np.abs(ea - eb).max() <= 1e-12) \
        and np.array_equal(ea.astype(np.float32), eb.astype(np.float32))
    if not ex.get("on") or ex.get("G_x") != G_X or not estar_ok \
            or abs(float(ex.get("p_x_effective", -1)) - 0.1) > 1e-12:
        errs.append(f"excitation {ex}")
    if not cfg.get("law_kinetic_lock") or kl.get("arm") != lock_arm or float(kl.get("G1", -1)) != ARM_G1[r["arm"]]:
        errs.append(f"lock {cfg.get('law_kinetic_lock')} arm {kl.get('arm')} G1 {kl.get('G1')}")
    # The engine parses JSON floats without correct rounding (serde_json default): its ΔG may differ from the
    # export's by 1 ULP (seen: 2.8e-17). Accept ≤ 1e-12 (the engine's own §3.7 tolerance) and identity after the f32
    # cast the kernels use.
    if kl.get("dG") is None or kl.get("dG_source") != "export":
        errs.append(f"dG {kl.get('dG_source')}")
    else:
        a, b = np.array(kl["dG"], float), np.array(em["dG"], float)
        if a.shape != b.shape or np.abs(a - b).max() > 1e-12 or not np.array_equal(a.astype(np.float32),
                                                                                  b.astype(np.float32)):
            errs.append(f"dG differs from the export's (max {np.abs(a - b).max() if a.shape == b.shape else 'shape'})")
    if cfg.get("spec_version") not in accepted_labels():
        errs.append(f"spec {cfg.get('spec_version')}")
    if {float(v["T"]) for v in cfg["vents"]} != {T_V[ARM_DRIVE[r["arm"]]]} or len(cfg["vents"]) != 4:
        errs.append(f"vents {cfg['vents']}")
    if list(cfg.get("type_counts") or []) != em["type_counts"]:
        errs.append("type_counts")
    if (cfg.get("chemistry") or {}).get("seed") != r["chem"]:
        errs.append("chemistry seed")
    return errs


def run_jobs(runs, jobs, log, which):
    """Resumable runner (exp012e.run_jobs, adapted): done runs are skipped, runs in progress in another runner are
    skipped, an incomplete run directory is deleted and restarted from its start state; snapshots outside the keep
    set are pruned while the run goes."""
    jobs = max(1, min(int(jobs), MAX_JOBS))
    LOG_ROOT.mkdir(parents=True, exist_ok=True)
    todo = [r for r in runs if not is_done(r)]
    busy = [r["id"] for r in todo if in_progress_elsewhere(r)]
    if busy:
        log(f"skipping runs in progress elsewhere: {busy}")
    queue = [r for r in todo if r["id"] not in busy]
    st = {"done": len(runs) - len(todo), "failed": [], "running": [], "skipped_busy": busy}
    lock = threading.Lock()
    keep = keep_steps()

    def status():
        STATUS.write_text(json.dumps({"experiment": "exp-013", "set": which, "updated": X.now_iso(), "jobs": jobs,
                                      "total": len(runs), **st}, indent=1))

    def finish(r, rdir):
        errs = check_config(r, rdir)
        if errs:
            log(f"{r['id']}: config.json does not match the export ({'; '.join(errs)}); not marked done")
            return
        n = Z.prune_snapshots(rdir, keep)
        (rdir / SIDECAR).write_text(json.dumps({
            **{k: r[k] for k in ("arm", "chem", "set", "start_step", "steps", "state")},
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


def cmd_run(which, jobs):
    if not BIN.exists():
        raise SystemExit(f"{BIN} missing: cargo build --release")
    runs = plan(which)
    for r in runs:
        if not (pathlib.Path(r["state"]) / "meta.json").exists():
            raise SystemExit(f"start state missing: {r['state']} (run `build` first)")
    log = Z.Logger(RUNS / f"exp-013-{which}.stdout")
    log(f"[{X.now_iso()}] exp-013 run --set {which} --jobs {min(jobs, MAX_JOBS)}: {len(runs)} runs, git "
        f"{X.git_commit()}")
    return run_jobs(runs, jobs, log, which)


def cmd_status():
    for which in SETS:
        for r in plan(which):
            p = RUNS / r["id"] / "progress.json"
            s = "missing"
            if p.exists():
                try:
                    pr = json.loads(p.read_text())
                    s = f"{pr.get('status')} step {pr.get('step')}/{pr.get('total_steps')} {pr.get('steps_per_sec')} steps/s"
                except Exception:
                    s = "progress.json unreadable"
            print(f"{which:6s} {r['id']:24s} {'DONE' if is_done(r) else '    '} {s}")
    if STATUS.exists():
        print(STATUS.read_text())


# ============================================================================ snapshot statistics
def lam_at(mid, i, j, pos, types, lam, L, rcat=R_CAT, chunk=512):
    """A12: §6.3 Λ about each midpoint (atoms c ∉ {i, j}, |x_c − m| < r_cat strict, minimum image) and n = the
    number of atoms there with λ_{t_c}(t_i, t_j) > 0."""
    n = np.zeros(len(mid), np.int64)
    Lam = np.zeros(len(mid))
    if len(mid) == 0:
        return n, Lam
    ti, tj = types[i], types[j]
    rel = np.where((lam[:, ti, tj] != 0).any(1))[0]
    cand = np.where(np.isin(types, rel))[0]
    if len(cand) == 0:
        return n, Lam
    pc, tc = pos[cand], types[cand]
    for s in range(0, len(mid), chunk):
        m = mid[s:s + chunk]
        dx = Z.mi(pc[None, :, 0] - m[:, None, 0], L)
        dy = Z.mi(pc[None, :, 1] - m[:, None, 1], L)
        inside = (dx * dx + dy * dy < rcat * rcat) & (cand[None, :] != i[s:s + chunk, None]) & \
                 (cand[None, :] != j[s:s + chunk, None])
        lv = lam[tc[None, :], ti[s:s + chunk, None], tj[s:s + chunk, None]]
        Lam[s:s + chunk] = np.where(inside, lv, 0.0).sum(1)
        n[s:s + chunk] = (inside & (lv > 0)).sum(1)
    return n, Lam


def snap_stats(pos, bonds, types, L, vc, ci, Bt, valence, census=True):
    """One snapshot: per tracked pair far / near bonds; the primary pair's sorted keys (i·N + j, i < j), far flags,
    n and Λ (far bonds only; 0 for near); per type far / near atoms, far bond ends and Σ B over them (all bonds, and
    without the storage-capable pairs), atoms at full valence (far, all); the radial counts of primary-pair bonds
    (midpoint) and scarce atoms (position) in the 0.4 σ histogram bins; O2 (far molecules)."""
    N, K = len(types), ci["K"]
    ii, kk = np.nonzero(bonds >= 0)
    jj = bonds[ii, kk].astype(np.int64)
    m = ii < jj
    i, j = ii[m].astype(np.int64), jj[m]
    ti, tj = types[i], types[j]
    lo, hi = np.minimum(ti, tj), np.maximum(ti, tj)
    pidx = lo * K + hi
    mid = Z.midpoints(pos, i, j, L) if len(i) else np.zeros((0, 2))
    d = Z.vent_d(mid, L, vc) if len(i) else np.zeros(0)
    farb = Z.is_far(d)
    da = Z.vent_d(pos, L, vc)
    fara = Z.is_far(da)
    out = {"nt_far": np.bincount(types[fara], minlength=K), "nt_near": np.bincount(types[~fara], minlength=K)}
    pk = np.array([a * K + b for a, b in ci["pairs"]], np.int64)
    out["pair_far"] = np.array([int(((pidx == k) & farb).sum()) for k in pk])
    out["pair_near"] = np.array([int(((pidx == k) & ~farb).sum()) for k in pk])
    sel = pidx == pk[0]
    keys = i[sel] * N + j[sel]
    o = np.argsort(keys)
    pi, pj, pf = i[sel][o], j[sel][o], farb[sel][o]
    nn = np.zeros(len(pi), np.int64)
    lm = np.zeros(len(pi))
    if census and pf.any():
        nf, lf = lam_at(mid[sel][o][pf], pi[pf], pj[pf], pos, types, ci["_lam"], L)
        nn[pf], lm[pf] = nf, lf
    out["series"] = {"keys": keys[o], "far": pf, "n": nn, "lam": lm}
    stor = np.isin(pidx, pk)
    Bb = Bt[ti, tj]
    deg_in = np.bincount(i, minlength=N) + np.bincount(j, minlength=N)
    deg_ex = np.bincount(i[~stor], minlength=N) + np.bincount(j[~stor], minlength=N)
    eb_in = np.bincount(i, Bb, minlength=N) + np.bincount(j, Bb, minlength=N)
    eb_ex = np.bincount(i[~stor], Bb[~stor], minlength=N) + np.bincount(j[~stor], Bb[~stor], minlength=N)
    tf = types[fara]
    out["ends_in"] = np.bincount(tf, deg_in[fara], minlength=K)
    out["ends_ex"] = np.bincount(tf, deg_ex[fara], minlength=K)
    out["eb_in"] = np.bincount(tf, eb_in[fara], minlength=K)
    out["eb_ex"] = np.bincount(tf, eb_ex[fara], minlength=K)
    full = deg_in == np.asarray(valence)[types]
    out["sat_far"] = np.bincount(types[fara & full], minlength=K)
    out["sat_all"] = np.bincount(types[full], minlength=K)
    edges = X.bin_edges()
    sc = ci["scarce"][0]
    out["prof_bonds"] = np.histogram(d[sel] + R_E, edges)[0]
    out["prof_scarce"] = np.histogram(da[types == sc] + R_E, edges)[0]
    o2 = E.o2_snapshot(pos, bonds, L, vc)["far"]
    out["o2_bw"], out["o2_aw"] = o2["bond_weighted"], o2["atom_weighted"]
    return out


def hist_summary(rdir, ci, tp, start_tau):
    """From rxn_hist.jsonl (25 τ blocks): per tracked pair and late-window unit (block_tau) far coupled Forms /
    Breaks, plain Forms / Breaks, Swap gained / lost, far scarce atom-time; whole-run far coupled Forms; excited
    fraction per type in the core and the far zone; exp-012c's profile O1/O3 sums (far, per unit and type)."""
    h = Z.Hist(rdir)
    K = ci["K"]
    if h.K != K:
        raise ValueError(f"{rdir}: histogram K {h.K} ≠ {K}")
    geo = Y.geometry()
    far = E.zone_bins(geo)["far"]
    core = geo["core"]
    a, b = start_tau + tp.late[0], start_tau + tp.late[1]
    idx = h.sel(a, b)
    uid = np.floor((h.t0[idx] - a) / tp.block + 1e-9).astype(int)
    nb = tp.nblocks()
    if len(idx) == 0 or uid.max() != nb - 1 or abs(h.tau[idx].sum() - (b - a)) > 1e-6:
        raise ValueError(f"{rdir}: histogram does not cover the late window")
    out = {"units": [], "far_cf_total": [], "far_cf_late": [], "far_cf_by_500": []}
    for p, (pa, pb) in enumerate(ci["pairs"]):
        k = pa * K + pb
        sc = ci["scarce"][p]
        U = {f: np.zeros(nb) for f in ("cf", "cb", "pf", "pb", "sl", "sg", "xt")}
        for u in range(nb):
            q = idx[uid == u]
            U["cf"][u] = h.xp[q, 0, k][:, far].sum()
            U["cb"][u] = h.xp[q, 1, k][:, far].sum()
            for f, kind in (("pf", 0), ("pb", 1), ("sl", 2), ("sg", 3)):
                U[f][u] = h.pair[q, kind, k][:, far].sum()
            U["xt"][u] = (h.At[q, sc][:, far] * h.tau[q, None]).sum()
        out["units"].append(U)
        out["far_cf_total"].append(int(h.xp[:, 0, k][:, far].sum()))
        out["far_cf_late"].append(int(U["cf"].sum()))
        out["far_cf_by_500"].append([int(h.xp[h.sel(start_tau + s, start_tau + s + 500), 0, k][:, far].sum())
                                     for s in range(0, int(round(h.t0[-1] + h.tau[-1] - start_tau)), 500)])
        out.setdefault("all_cf_total", []).append(int(h.xp[:, 0, k].sum()))
        out.setdefault("plain_form_total", []).append(int(h.pair[:, 0, k].sum()))
        out.setdefault("far_plain_form_total", []).append(int(h.pair[:, 0, k][:, far].sum()))
    w = h.tau[idx, None]
    wa = h.tau[:, None]
    exf = lambda kk, ww, bins: ((h.exc[kk][:, :, bins].sum(2) * ww).sum(0), (h.At[kk][:, :, bins].sum(2) * ww).sum(0))
    out["exc"] = {}
    for zname, bins in (("core", core), ("far", far)):
        for wname, kk, ww in (("late", idx, w), ("all", np.arange(len(h.tau)), wa)):
            ex, at = exf(kk, ww, bins)
            out["exc"][f"{zname}_{wname}"] = np.where(at > 0, ex / np.where(at > 0, at, 1), np.nan)
    pat, pdg, peb = (np.zeros((nb, K)) for _ in range(3))
    for u in range(nb):
        q = idx[uid == u]
        ww = h.tau[q, None]
        pat[u] = (h.At[q][:, :, far].sum(2) * ww).sum(0)
        pdg[u] = (h.deg[q][:, :, far].sum(2) * ww).sum(0)
        peb[u] = (h.ebond[q][:, :, far].sum(2) * ww).sum(0)
    out["prof_at"], out["prof_dg"], out["prof_eb"] = pat, pdg, peb
    return out


def ledger_check(rdir, state_dir):
    """Row 1 (Track B): progress ledger_error 0, every ledger.csv row ok, and the nominal closure Σ H (plain Σ B +
    coupled-move B part from xpair + Σ E*·Δe, exp012c.load_run) = Δ(Σ_bonds B + Σ e·E*) start → final."""
    rdir = pathlib.Path(rdir)
    out = {}
    try:
        pr = json.loads((rdir / "progress.json").read_text())
        out["progress_ledger_error_0"] = pr.get("status") == "done" and (pr.get("latest") or {}).get("ledger_error") == 0.0
        rows = list(csv.DictReader(open(rdir / "ledger.csv")))
        out["ledger_csv_rows"] = len(rows)
        out["ledger_csv_all_ok"] = bool(rows) and all(r["ledger_ok"] == "1" and r["atoms_ok"] == "1"
                                                      and r["bonds_ok"] == "1" and float(r["ledger_error"]) == 0.0
                                                      for r in rows)
    except Exception as e:
        out["error"] = repr(e)
        out["ok"] = False
        return out
    try:
        R = E.load_run(rdir)
        meta = json.loads((rdir / "final_state" / "meta.json").read_text())
        # the engine books E* in f32 (§10.4): with f32 E* the closure is exact to ~1e-12; with f64 E* it is off by
        # n_excited(final) × (E*_f64 − E*_f32), bounded and reported
        Es = [float(x) for x in np.asarray(meta["Estar"], float).astype(np.float32)]
        dn = Y.nominal_energy(rdir / "final_state", meta["b"], Es) - Y.nominal_energy(state_dir, meta["b"], Es)
        d64 = Y.nominal_energy(rdir / "final_state", meta["b"], meta["Estar"]) - \
            Y.nominal_energy(state_dir, meta["b"], meta["Estar"])
        tot = float(R.H.sum())
        out["nominal_closure"] = {"sum_H_kT": tot, "nominal_change_kT_f32_Estar": dn, "abs_diff": abs(tot - dn),
                                  "abs_diff_f64_Estar": abs(tot - d64)}
        out["nominal_closure_ok"] = abs(tot - dn) < CLOSURE_TOL
    except Exception as e:
        out["nominal_closure"] = f"error: {e}"
        out["nominal_closure_ok"] = False
    out["ok"] = bool(out["progress_ledger_error_0"] and out["ledger_csv_all_ok"] and out["nominal_closure_ok"])
    return out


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
    rows = []
    errs = []
    for k, t in enumerate(times):
        pos, bonds = ctx.load(start + tstep(t))
        if k in (0, len(times) - 1):
            errs += Z.snapshot_errors(pos, bonds, ctx.types, np.array(valence), ctx.L)
        rows.append(snap_stats(pos, bonds, ctx.types, ctx.L, ctx.vc, ci, ctx.Bt, valence,
                               census=job.get("census", True)))
    S = {"id": pathlib.Path(rdir).name, "t": np.array(times, float), "snapshot_errors": errs,
         "counts": np.bincount(ctx.types, minlength=ci["K"])}
    for f in ("pair_far", "pair_near", "nt_far", "nt_near", "ends_in", "ends_ex", "eb_in", "eb_ex", "sat_far",
              "sat_all", "o2_bw", "o2_aw"):
        S[f] = np.array([r[f] for r in rows], float)
    S["prof_bonds"] = np.sum([r["prof_bonds"] for r in rows], 0)
    S["prof_scarce"] = np.sum([r["prof_scarce"] for r in rows], 0)
    S["series"] = [{**r["series"], "t": float(t)} for r, t in zip(rows, times)]
    S["hist"] = hist_summary(rdir, ci, tp, start / 1000.0)
    S["ledger"] = ledger_check(rdir, state)
    try:
        S["steps_per_sec"] = json.loads((pathlib.Path(rdir) / "progress.json").read_text()).get("steps_per_sec")
        S["engine_median_steps_per_sec"] = Z.engine_sps(rdir)
    except Exception:
        S["steps_per_sec"] = None
    return S


# ============================================================================ statistics
def block_index(times, tp):
    """exp-012e's end-labelled blocks: snapshot t belongs to block i iff t ∈ (late0 + i·block, late0 + (i+1)·block]."""
    b = np.ceil((np.asarray(times, float) - tp.late[0]) / tp.block - 1e-9).astype(int) - 1
    return np.where((b >= 0) & (b < tp.nblocks()), b, -1)


def block_mean(times, vals, tp):
    b = block_index(times, tp)
    vals = np.asarray(vals, float)
    out = []
    for u in range(tp.nblocks()):
        m = b == u
        if not m.any():
            raise ValueError("a block without snapshots")
        out.append(np.nanmean(vals[m], 0))
    return np.array(out)


def block_sum(times, vals, tp):
    b = block_index(times, tp)
    vals = np.asarray(vals, float)
    return np.array([vals[b == u].sum(0) for u in range(tp.nblocks())])


def ratio(num, den):
    num, den = np.asarray(num, float), np.asarray(den, float)
    return np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)


def stock_snap(S, p, ci, zone="far"):
    sc = ci["scarce"][p]
    return ratio(S[f"pair_{zone}"][:, p], S[f"nt_{zone}"][:, sc])


def ar1_sample(d):
    """A2.2 + A3 F1/F2: one-sample t of a block series with an AR(1) effective sample size.
    ρ̂ = Σ(d_i − m)(d_{i+1} − m) / Σ(d_i − m)² (the usual lag-1 autocorrelation), clipped to RHO_CLIP = [0, 0.98];
    n_eff = n(1 − ρ̂)/(1 + ρ̂), floored at NEFF_MIN = 2; SE = sd/√n_eff; df = n_eff − 1 (non-integer is fine for the
    incomplete-beta t cdf); t → z (exp012c.z_equiv). Decision fields: se, t, df, z. The uncorrected values (n_eff = n)
    are kept alongside (*_uncorrected). Flags (F2): rho_clipped = the 0.98 upper clip binds (A18: the lower clip at 0,
    which only stops negative ρ̂ from raising n_eff above n, is recorded as rho_clipped_low, not flagged);
    neff_floored = the n_eff ≥ 2 floor binds. A17: a zero-variance series (every block identical, e.g. no bonds at
    all) has no ρ̂ and no error estimate; it is untestable: degenerate_zero_variance = True (flagged), n_eff = 2,
    t = z = 0 (so it never passes a z test and never fires the row 1 check)."""
    d = np.asarray(d, float)
    u = Z.one_sample(d)
    n = len(d)
    out = {"mean": u["mean"], "sd": u["sd"], "n": n, "se_uncorrected": u["se"], "t_uncorrected": u["t"],
           "df_uncorrected": u["df"], "z_uncorrected": u["z"], "degenerate_zero_variance": False}
    if n < 2:
        out.update(rho_hat_raw=None, rho_hat=None, rho_clipped=False, rho_clipped_low=False, n_eff_raw=float(n),
                   n_eff=float(n), neff_floored=False, se=0.0, t=0.0, df=0.0, z=0.0)
        return out
    c = d - u["mean"]
    den = float((c * c).sum())
    if den <= 0.0 or u["sd"] == 0.0:
        raw = None
        rho = RHO_CLIP[1]
        out["degenerate_zero_variance"] = True
    else:
        raw = float((c[:-1] * c[1:]).sum() / den)
        rho = min(max(raw, RHO_CLIP[0]), RHO_CLIP[1])
    neff_raw = n * (1.0 - rho) / (1.0 + rho)
    neff = max(neff_raw, NEFF_MIN)
    se = u["sd"] / math.sqrt(neff)
    if out["degenerate_zero_variance"]:
        t = z = 0.0
    else:
        m = u["mean"]
        t = m / se if se > 0 else (0.0 if m == 0 else math.copysign(math.inf, m))
        z = float(E.z_equiv(t, neff - 1.0))
    dg = out["degenerate_zero_variance"]
    out.update(rho_hat_raw=raw, rho_hat=None if dg else rho, rho_clipped=bool(not dg and raw > RHO_CLIP[1]),
               rho_clipped_low=bool(not dg and raw < RHO_CLIP[0]), n_eff_raw=None if dg else neff_raw,
               n_eff=neff, neff_floored=bool(not dg and neff_raw < NEFF_MIN), se=se, t=float(t), df=neff - 1.0, z=z)
    return out


def ar1_flags(r):
    return {k: r.get(k) for k in ("rho_hat_raw", "rho_hat", "n_eff", "rho_clipped", "neff_floored", "rho_clipped_low",
                                  "degenerate_zero_variance", "z", "z_uncorrected")}


def t_for_z(z, df):
    """The |t| at df whose two-sided equivalent z (exp012c.z_equiv) is z (bisection on log t)."""
    lo, hi = 1e-6, 1e12
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if E.z_equiv(mid, df) < z:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def bmask(S, tp):
    """Snapshots inside the late-window blocks (t = 1500 itself belongs to no block)."""
    return block_index(S["t"], tp) >= 0


def mean_count(S, key, t_, tp):
    """Mean count per snapshot of type t_ (nt_far / nt_near) over the block snapshots."""
    return float(np.asarray(S[key], float)[bmask(S, tp), t_].mean())


def storage_stat(D9, E9, D0, E0, tp, z_thr, nsc):
    """Δ_s from block arrays (README; R2 last-500 part; A2.2 AR(1) z; A2.3/F3 floor: Δ_s ≥ 0.05 × mean D0 stock AND
    Δ_s × nsc ≥ 10 bonds, nsc = mean far scarce-atom count per snapshot in D0; the R2 last-500 check uses the same
    floor)."""
    D9, E9, D0, E0 = (np.asarray(x, float) for x in (D9, E9, D0, E0))
    dd = (D9 - E9) - (D0 - E0)
    r = ar1_sample(dd)
    base = float(D0.mean())
    nsc = float(nsc)
    rel = REL_FLOOR * base
    bond_pa = BOND_FLOOR / nsc if nsc > 0 else math.inf
    floor = max(rel, bond_pa)

    def floor_ok(x):
        return bool(x >= rel and nsc > 0 and x * nsc >= BOND_FLOOR)
    nl = int(round(tp.last_part / tp.block))
    rl = ar1_sample(dd[-nl:])
    means = {"D9": float(D9.mean()), "E9": float(E9.mean()), "D0": base, "E0": float(E0.mean())}
    r.update({"delta": r["mean"], "X9": float((D9 - E9).mean()), "X0": float((D0 - E0).mean()),
              "stock_means": means, "stock_means_in_bonds": {a: v * nsc for a, v in means.items()},
              "base_D0": base, "far_scarce_atoms_D0_mean": nsc,
              "rel_floor": rel, "bond_floor_bonds": BOND_FLOOR, "bond_floor_per_atom": bond_pa, "floor": floor,
              "delta_in_bonds": r["mean"] * nsc, "rel_floor_in_bonds": rel * nsc, "floor_in_bonds": floor * nsc,
              "z_threshold": z_thr, "pass_rel_floor": bool(r["mean"] >= rel),
              "pass_bond_floor": bool(nsc > 0 and r["mean"] * nsc >= BOND_FLOOR), "pass_floor": floor_ok(r["mean"]),
              "pass_z": bool(r["z"] >= z_thr), "pass_z_uncorrected": bool(r["z_uncorrected"] >= z_thr),
              "last500": {"delta": rl["mean"], "delta_in_bonds": rl["mean"] * nsc, "n_blocks": rl["n"],
                          "z_descriptive": rl["z"], "z_uncorrected_descriptive": rl["z_uncorrected"],
                          "rho_hat": rl["rho_hat"], "n_eff": rl["n_eff"], "pass_floor": floor_ok(rl["mean"])},
              "min_detectable_delta": MDD_Z * r["se"], "min_detectable_delta_uncorrected": MDD_Z * r["se_uncorrected"],
              "min_detectable_delta_tcrit": t_for_z(z_thr, r["df"]) * r["se"] if r["df"] > 0 else None,
              "blocks_dd": dd.tolist()})
    r["pass_full"] = bool(r["pass_floor"] and r["pass_z"])
    r["stores"] = bool(r["pass_full"] and r["last500"]["pass_floor"])
    return r


def drift_stat(E9, tp, nsc=None):
    """R2: E9 time course (per atom, and in bonds with the D0 far scarce count)."""
    E9 = np.asarray(E9, float)
    nl = int(round(tp.last_part / tp.block))
    m = float(E9.mean())
    first, last = float(E9[:nl].mean()), float(E9[-nl:].mean())
    out = {"time_course": E9.tolist(), "first_500": first, "last_500": last, "mean": m,
           "drift_rel": (last - first) / abs(m) if m else None}
    if nsc is not None:
        out["drift_in_bonds"] = (last - first) * float(nsc)
    return out


def gradient_stat(S, ci, tp, n_near):
    """A4 + A2.4/F3: near − far primary-pair stock per block, A2.2 z; fails iff |z| > 3 AND |mean near − far| ×
    n_near ≥ 5 bonds, n_near = mean near-zone scarce-atom count per snapshot in E0 (the E arms; for the descriptive D
    arms, D0)."""
    g = stock_snap(S, 0, ci, "near") - stock_snap(S, 0, ci, "far")
    r = ar1_sample(block_mean(S["t"], g, tp))
    n_near = float(n_near)
    r["near_scarce_atoms_ref_mean"] = n_near
    r["gradient_in_bonds"] = r["mean"] * n_near
    r["bond_floor_bonds"] = GRAD_BOND_FLOOR
    r["pass_z"] = bool(abs(r["z"]) > CHECK_Z)
    r["pass_bonds"] = bool(abs(r["gradient_in_bonds"]) >= GRAD_BOND_FLOOR)
    r["fail"] = bool(r["pass_z"] and r["pass_bonds"])
    r["fail_uncorrected_literal"] = bool(abs(r["z_uncorrected"]) > CHECK_Z)
    # diagnostics (not decision inputs)
    b = bmask(S, tp)
    r["near_bonds_mean"] = float(S["pair_near"][b, 0].mean())
    r["far_bonds_mean"] = float(S["pair_far"][b, 0].mean())
    r["near_bonds_range"] = [int(S["pair_near"][b, 0].min()), int(S["pair_near"][b, 0].max())]
    r["far_bonds_range"] = [int(S["pair_far"][b, 0].min()), int(S["pair_far"][b, 0].max())]
    r["near_scarce_atoms_mean_own_arm"] = float(S["nt_near"][b, ci["scarce"][0]].mean())
    return r


def org_stat(s4, z_thr):
    """Difference of differences [D9 − D0] − [E9 − E0] of per-block metric values; Δ relative to |mean D0|; A2.2 z."""
    D9, E9, D0, E0 = (np.asarray(s4[a], float) for a in ARMS)
    dd = (D9 - D0) - (E9 - E0)
    r = ar1_sample(dd)
    base = float(D0.mean())
    delta = r["mean"] / abs(base) if base else float("nan")
    r.update({"delta": delta, "base_D0": base, "means": {a: float(np.mean(s4[a])) for a in ARMS},
              "z_threshold": z_thr, "delta_threshold": ORG_DELTA,
              "effect": bool(np.isfinite(delta) and abs(delta) >= ORG_DELTA and abs(r["z"]) >= z_thr),
              "effect_uncorrected": bool(np.isfinite(delta) and abs(delta) >= ORG_DELTA
                                         and abs(r["z_uncorrected"]) >= z_thr)})
    return r


def null_mode(stores, far_cf_D9, d9_far_bonds_mean):
    """A3 F4: why a chemistry does not store. (i) zero far coupled primary-pair Forms in D9 (whole run, as A10);
    (ii) Forms > 0 but mean far D9 stock < 10 bonds; (iii) stock ≥ 10 bonds but the floor or the z test fails."""
    if stores:
        return None
    if far_cf_D9 is None:
        return "unknown_no_histogram"
    if far_cf_D9 == 0:
        return "i_no_mechanism"
    if d9_far_bonds_mean < BOND_FLOOR:
        return "ii_sparse"
    return "iii_undetected"


def std_blocks(at, x, f0):
    s, nmiss = E.std_series(np.asarray(at, float), np.asarray(x, float), np.asarray(f0, float))
    return s, nmiss


def organisation(runs, ci, tp, z_thr):
    """O1, O3 (snapshots; decision versions without the storage-capable pairs, R1; incl. versions descriptive),
    O2 (far molecules, snapshots), and exp-012c's profile-based O1/O3 (incl., descriptive)."""
    at = {a: block_sum(runs[a]["t"], runs[a]["nt_far"], tp) for a in ARMS}
    f0 = at["D0"].sum(0) / at["D0"].sum()
    out = {"f0_D0_far_type_fractions": f0.tolist(),
           "far_type_fractions": {a: (at[a].sum(0) / at[a].sum()).tolist() for a in ARMS}}
    for name, key in (("O1", "ends_ex"), ("O3", "eb_ex"), ("O1_incl", "ends_in"), ("O3_incl", "eb_in")):
        s4, miss = {}, {}
        for a in ARMS:
            s4[a], miss[a] = std_blocks(at[a], block_sum(runs[a]["t"], runs[a][key], tp), f0)
        r = org_stat(s4, z_thr)
        r["missing_type_blocks"] = miss
        r["blocks"] = {a: np.asarray(s4[a]).tolist() for a in ARMS}
        raw = {a: ratio(block_sum(runs[a]["t"], runs[a][key], tp).sum(1), 2 * at[a].sum(1)) for a in ARMS}
        r["raw"] = org_stat(raw, z_thr)
        out[name] = r
    o2 = {a: block_mean(runs[a]["t"], runs[a]["o2_bw"], tp) for a in ARMS}
    out["O2"] = org_stat(o2, z_thr)
    out["O2"]["atom_weighted"] = org_stat({a: block_mean(runs[a]["t"], runs[a]["o2_aw"], tp) for a in ARMS}, z_thr)
    if all(runs[a].get("hist") for a in ARMS):
        pat = {a: runs[a]["hist"]["prof_at"] for a in ARMS}
        pf0 = pat["D0"].sum(0) / pat["D0"].sum()
        for name, key in (("O1_profile_incl", "prof_dg"), ("O3_profile_incl", "prof_eb")):
            s4 = {a: std_blocks(pat[a], runs[a]["hist"][key], pf0)[0] for a in ARMS}
            out[name] = org_stat(s4, z_thr)
    out["effect_metrics"] = [m for m in ORG_METRICS if out[m]["effect"]]
    out["effect"] = bool(out["effect_metrics"])
    return out


def coupled_stat(units, seed=BOOT_SEED, nboot=N_BOOT):
    """A11: far coupled Forms per far scarce atom per τ; coupled share of far births; unit bootstrap."""
    cfu, cbu, xt = (np.asarray(units[k], float) for k in ("cf", "cb", "xt"))
    births = cfu + np.asarray(units["pf"], float) + np.asarray(units["sg"], float)
    if xt.sum() <= 0:
        return {"flux": None, "ci95": None}
    W = Y.boot_weights(np.random.Generator(np.random.PCG64(seed)), len(xt), nboot)
    with np.errstate(invalid="ignore", divide="ignore"):
        fb = (W @ cfu) / (W @ xt)
    fb = fb[np.isfinite(fb)]
    return {"flux": float(cfu.sum() / xt.sum()), "ci95": [float(v) for v in np.quantile(fb, [0.025, 0.975])],
            "net_flux": float((cfu - cbu).sum() / xt.sum()), "coupled_forms": int(cfu.sum()),
            "coupled_breaks": int(cbu.sum()), "plain_forms": int(np.sum(units["pf"])),
            "plain_breaks": int(np.sum(units["pb"])), "swap_gained": int(np.sum(units["sg"])),
            "swap_lost": int(np.sum(units["sl"])),
            "coupled_share_of_births": float(cfu.sum() / births.sum()) if births.sum() else None,
            "far_scarce_atom_time": float(xt.sum()), "units": len(xt)}


def census_stat(series, kappa0=KAPPA0):
    lam = np.concatenate([s["lam"][s["far"]] for s in series]) if series else np.zeros(0)
    n = np.concatenate([s["n"][s["far"]] for s in series]) if series else np.zeros(0, np.int64)
    if len(lam) == 0:
        return {"n_instances": 0}
    edges = [0.0, 1e-12, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0, np.inf]
    h = np.histogram(lam, edges)[0]
    return {"n_instances": int(len(lam)), "Lam_mean": float(lam.mean()),
            "Lam_quantiles_50_90_99": [float(v) for v in np.quantile(lam, [0.5, 0.9, 0.99])],
            "P_Lam_ge_2k0": float((lam >= 2 * kappa0 - 1e-12).mean()), "P_Lam_ge_G0": float((lam >= 4.0 - 1e-12).mean()),
            "P_Lam_0": float((lam <= 0).mean()), "Lam_hist_edges": [str(e) for e in edges], "Lam_hist": h.tolist(),
            "n_contrib_hist": np.bincount(n).tolist(), "n_contrib_mean": float(n.mean())}


def binom_cdf(k, n, p):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(0, k + 1))


def clopper_pearson(k, n, alpha=0.05):
    def bis(f, target, increasing):
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            v = f(mid)
            if (v < target) == increasing:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    lo = 0.0 if k == 0 else bis(lambda p: 1.0 - binom_cdf(k - 1, n, p), alpha / 2, True)
    hi = 1.0 if k == n else bis(lambda p: binom_cdf(k, n, p), alpha / 2, False)
    return [lo, hi]


def analyse_chem(chem, ci, runs, tp, z_s, z_o):
    """Per chemistry, from the four arms' run summaries."""
    out = {"chem": chem, "pairs": [list(p) for p in ci["pairs"]], "primary": list(ci["pairs"][0]),
           "scarce": ci["scarce"], "z_store_threshold": z_s, "z_org_threshold": z_o}
    blk = {}
    pair_res = []
    for p in range(len(ci["pairs"])):
        sc = ci["scarce"][p]
        nsc = mean_count(runs["D0"], "nt_far", sc, tp)          # F3 / R5: mean far scarce atoms per snapshot, D0
        b = {a: block_mean(runs[a]["t"], stock_snap(runs[a], p, ci), tp) for a in ARMS}
        blk[p] = b
        r = storage_stat(b["D9"], b["E9"], b["D0"], b["E0"], tp, z_s, nsc)
        r["pair"] = list(ci["pairs"][p])
        r["scarce_type"] = sc
        r["role"] = "primary" if p == 0 else "secondary (descriptive)"
        r["far_pair_bonds_mean"] = {a: float(np.asarray(runs[a]["pair_far"], float)[bmask(runs[a], tp), p].mean())
                                    for a in ARMS}
        r["far_scarce_atoms_mean"] = {a: mean_count(runs[a], "nt_far", sc, tp) for a in ARMS}
        r["blocks"] = {a: b[a].tolist() for a in ARMS}
        pair_res.append(r)
    out["storage"] = pair_res[0]
    out["secondary"] = pair_res[1:]
    out["stores"] = pair_res[0]["stores"]
    out["E9_drift"] = drift_stat(blk[0]["E9"], tp, pair_res[0]["far_scarce_atoms_D0_mean"])
    sc0 = ci["scarce"][0]
    n_near_E0 = mean_count(runs["E0"], "nt_near", sc0, tp)       # F3: near-zone scarce atoms of E0
    n_near_D0 = mean_count(runs["D0"], "nt_near", sc0, tp)
    out["gradient_E"] = {a: gradient_stat(runs[a], ci, tp, n_near_E0) for a in ("E9", "E0")}
    out["gradient_D_descriptive"] = {a: gradient_stat(runs[a], ci, tp, n_near_D0) for a in ("D9", "D0")}
    out["organisation"] = organisation(runs, ci, tp, z_o)
    out["organises"] = out["organisation"]["effect"]
    # F4: null mode of a non-storing chemistry
    h9 = runs["D9"].get("hist")
    far_cf = int(h9["far_cf_total"][0]) if h9 else None
    out["null_mode"] = null_mode(out["stores"], far_cf, pair_res[0]["far_pair_bonds_mean"]["D9"])
    out["null_mode_inputs"] = {"far_coupled_primary_forms_D9_whole_run": far_cf,
                               "far_primary_bonds_D9_mean": pair_res[0]["far_pair_bonds_mean"]["D9"],
                               "bond_floor": BOND_FLOOR}
    # F2: flags of every decision z (corrected and uncorrected z side by side)
    fl = {"storage": ar1_flags(pair_res[0])}
    fl.update({m: ar1_flags(out["organisation"][m]) for m in ORG_METRICS})
    fl.update({f"gradient_{a}": ar1_flags(out["gradient_E"][a]) for a in ("E9", "E0")})
    out["ar1_flags"] = fl
    out["rho_clipped"] = [k for k, v in fl.items() if v["rho_clipped"]]
    out["neff_floored"] = [k for k, v in fl.items() if v["neff_floored"]]
    out["zero_variance"] = [k for k, v in fl.items() if v["degenerate_zero_variance"]]
    out["ledger"] = {a: runs[a]["ledger"] for a in ARMS}
    out["ledger_ok"] = all(runs[a]["ledger"]["ok"] for a in ARMS)
    out["snapshot_errors"] = {a: runs[a]["snapshot_errors"] for a in ARMS if runs[a]["snapshot_errors"]}
    # descriptive
    d = {}
    d["S100"] = {}
    for a in ("D9", "D0"):
        ser = runs[a]["series"]
        rows = Z.survival_windows(ser, tp, Z.tracking(ser))
        st = Z.s_stat(rows, seed=BOOT_SEED, nboot=N_BOOT)
        st.pop("pass", None)
        d["S100"][a] = st
    d["coupled"] = {}
    for a in ARMS:
        if runs[a].get("hist"):
            hs = runs[a]["hist"]
            d["coupled"][a] = coupled_stat(hs["units"][0])
            d["coupled"][a]["far_coupled_forms_whole_run"] = hs["far_cf_total"][0]
    sel_types = sorted({t for pr in ci["pairs"] for t in pr})
    d["excited_fraction"] = {a: {z: {str(t): float(runs[a]["hist"]["exc"][z][t]) for t in sel_types}
                                 for z in ("core_late", "far_late", "core_all", "far_all")}
                             for a in ARMS if runs[a].get("hist")}
    d["census"] = {a: census_stat(runs[a]["series"]) for a in ARMS}
    d["valence_saturation"] = {}
    for a in ARMS:
        S = runs[a]
        d["valence_saturation"][a] = {str(t): {"far": float(S["sat_far"][:, t].sum() / max(S["nt_far"][:, t].sum(), 1)),
                                               "all": float(S["sat_all"][:, t].sum() / (S["counts"][t] * len(S["t"])))
                                               if S["counts"][t] else None, "valence": ci["valence"][t]}
                                      for t in sel_types}
    geo = Y.geometry()
    d["stock_profile"] = {"d": geo["d"].tolist(),
                          **{a: ratio(runs[a]["prof_bonds"], runs[a]["prof_scarce"]).tolist() for a in ARMS}}
    d["far_type_fractions"] = out["organisation"]["far_type_fractions"]
    d["global_fractions"] = ci["fractions"]
    d["steps_per_sec"] = {a: runs[a].get("steps_per_sec") for a in ARMS}
    out["descriptive"] = d
    return out


def decide_main(check_ok, stores, org):
    """README rows 1–5 on the main set; A7 for the non-storing organisation case."""
    n = sum(bool(v) for v in stores.values())
    storing = [c for c in stores if stores[c]]
    org_st = [c for c in storing if org.get(c)]
    org_other = [c for c in org if org[c] and not stores.get(c)]
    res = {"n_store": n, "storing": storing, "organising_storing": org_st, "organising_non_storing": org_other}
    if not check_ok:
        row = 1
    elif n >= ROW_STORE_MIN:
        row = 2 if org_st else 3
        if row == 3 and org_other:
            res["flag_A7"] = (f"organisation effect only in non-storing chemistries {org_other}: no README row "
                              "matches literally; recorded as row 3 (A7)")
    elif n == ROW_MIXED:
        row = 4
    else:
        row = 5
    res.update({"row": row, "action": ACTIONS[row]})
    return res


def decide_ext(check_ok, stores, org):
    """Row 4 follow-up on 12 chemistries: ≥ 6 → rows 2 / 3, ≤ 2 → row 5, otherwise stays mixed (A9)."""
    n, N = sum(bool(v) for v in stores.values()), len(stores)
    storing = [c for c in stores if stores[c]]
    org_st = [c for c in storing if org.get(c)]
    res = {"n_store": n, "n_chem": N, "storing": storing, "organising_storing": org_st,
           "storing_fraction": n / N if N else None, "storing_fraction_ci95_clopper_pearson": clopper_pearson(n, N)}
    if not check_ok:
        res.update(row=1, action=ACTIONS[1])
    elif n >= EXT_STORE_MIN:
        r = 2 if org_st else 3
        res.update(row=r, action=ACTIONS[r])
    elif n <= EXT_NONE_MAX:
        res.update(row=5, action=ACTIONS[5])
    else:
        res.update(row="4 (stays mixed)", action=MIXED_ACTION)
    return res


def smoke_nesting_flag(root=None):
    p = (root or SMOKE_DIR) / "smoke.json"
    if not p.exists():
        return None
    try:
        return bool(json.loads(p.read_text())["nesting"]["identical"])
    except Exception:
        return None


# ============================================================================ analyze
def chem_jobs(chem, root, tp=TP_MAIN, start=START_STEP, census=True):
    ci = ci_light(chem)
    jobs = []
    for arm in ARMS:
        r = all_runs()[(chem, arm)]
        jobs.append({"rdir": str(root / r["id"]), "state": r["state"], "ci": ci, "tp": tp, "start_step": start,
                     "census": census, "arm": arm, "chem": chem})
    return ci, jobs


def load_chems(chems, root, jobs_n):
    """Summaries of the chemistries whose four runs are done; the rest are reported missing."""
    root = pathlib.Path(root)
    have, missing, todo = {}, {}, []
    cis = {}
    for c in chems:
        miss = [all_runs()[(c, a)]["id"] for a in ARMS if not is_done(all_runs()[(c, a)], root)]
        if miss:
            missing[c] = miss
            continue
        cis[c], js = chem_jobs(c, root)
        todo += js
    res = {}
    if todo:
        pool = None
        if jobs_n > 1:
            import exp013 as _mod      # the worker by module name (robust under the spawn start method)
            try:
                pool = cf.ProcessPoolExecutor(max_workers=min(jobs_n, len(todo)))
            except (OSError, PermissionError) as e:     # e.g. no POSIX semaphores in a sandbox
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


def strip(x):
    return Z.strip_private(x)


def chem_summary(pc):
    """One line per chemistry: decision values with corrected and uncorrected z side by side (F1), flags (F2),
    null mode (F4), stocks and floors in bonds (A2.3)."""
    st = pc["storage"]
    org = pc["organisation"]
    return {"pair": pc["primary"], "scarce_type": pc["scarce"][0], "stores": pc["stores"], "null_mode": pc["null_mode"],
            "delta": st["delta"], "delta_in_bonds": st["delta_in_bonds"], "z": st["z"],
            "z_uncorrected": st["z_uncorrected"], "rho_hat": st["rho_hat"], "n_eff": st["n_eff"],
            "floor": st["floor"], "floor_in_bonds": st["floor_in_bonds"], "pass_rel_floor": st["pass_rel_floor"],
            "pass_bond_floor": st["pass_bond_floor"], "pass_z": st["pass_z"],
            "last500": st["last500"]["delta"], "last500_in_bonds": st["last500"]["delta_in_bonds"],
            "last500_pass_floor": st["last500"]["pass_floor"],
            "far_primary_bonds_mean": st["far_pair_bonds_mean"], "far_scarce_atoms_D0": st["far_scarce_atoms_D0_mean"],
            "E9_drift_rel": pc["E9_drift"]["drift_rel"], "E9_drift_in_bonds": pc["E9_drift"].get("drift_in_bonds"),
            "org_effects": org["effect_metrics"],
            "org": {m: {"delta": org[m]["delta"], "z": org[m]["z"], "z_uncorrected": org[m]["z_uncorrected"],
                        "n_eff": org[m]["n_eff"]} for m in ORG_METRICS},
            "gradient_E": {a: {"z": g["z"], "z_uncorrected": g["z_uncorrected"], "in_bonds": g["gradient_in_bonds"],
                               "fail": g["fail"]} for a, g in pc["gradient_E"].items()},
            "rho_clipped": pc["rho_clipped"], "neff_floored": pc["neff_floored"], "zero_variance": pc["zero_variance"]}


def cmd_analyze(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    t0 = time.time()
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    zs6, zo6 = z_store_thr(len(MAIN)), z_org_thr(len(MAIN))
    zs12, zo12 = z_store_thr(len(MAIN) + len(EXTENSION)), z_org_thr(len(MAIN) + len(EXTENSION))
    doc = {"id": "exp-013", "analysis_git_commit": X.git_commit(), "created": X.now_iso(),
           "constants": {"REL_FLOOR": REL_FLOOR, "BOND_FLOOR": BOND_FLOOR, "GRAD_BOND_FLOOR": GRAD_BOND_FLOOR,
                         "RHO_CLIP": list(RHO_CLIP), "NEFF_MIN": NEFF_MIN, "Z_STORE_6": zs6, "Z_ORG_6": zo6,
                         "Z_STORE_12": zs12, "Z_ORG_12": zo12, "ORG_DELTA": ORG_DELTA, "CHECK_Z": CHECK_Z,
                         "N_BOOT": N_BOOT, "BOOT_SEED": BOOT_SEED, "ELL_S": ELL_S, "R_E": R_E,
                         "time_plan": dataclasses.asdict(tp)}}
    have, missing = load_chems(MAIN, root, jobs)
    doc["main_missing"] = {str(c): v for c, v in missing.items()}
    per = {c: analyse_chem(c, ci, runs, tp, zs6, zo6) for c, (ci, runs) in have.items()}
    nest = smoke_nesting_flag()
    ledger_ok = all(r["ledger_ok"] for r in per.values())
    grad = {f"{c}/{a}": per[c]["gradient_E"][a] for c in per for a in per[c]["gradient_E"]}
    grad_ok = not any(v["fail"] for v in grad.values())
    snap_ok = not any(per[c]["snapshot_errors"] for c in per)
    check_ok = bool(ledger_ok and grad_ok and nest is True and snap_ok)
    doc["row1_checks"] = {"ledger_all_runs_ok": ledger_ok, "E_gradient_ok": grad_ok, "E_gradient": grad,
                          "nesting_smoke_identical": nest, "nesting_smoke_file": str(SMOKE_DIR / "smoke.json"),
                          "snapshot_checks_ok": snap_ok, "pass": check_ok}
    main_complete = not missing
    doc["per_chemistry"] = {str(c): per[c] for c in per}
    doc["summary"] = {str(c): chem_summary(per[c]) for c in per}
    if not main_complete:
        doc["decision"] = {"row": None, "why": f"main set incomplete: missing {sorted(missing)}",
                           "row1_would_fail": not check_ok}
    else:
        dm = decide_main(check_ok, {c: per[c]["stores"] for c in MAIN}, {c: per[c]["organises"] for c in MAIN})
        doc["decision"] = dm
        if dm["row"] == 4:
            hx, mx = load_chems(EXTENSION, root, jobs)
            doc["extension_missing"] = {str(c): v for c, v in mx.items()}
            if mx:
                doc["decision"]["next"] = "run --set ext, then analyze again"
            else:
                per12 = {c: analyse_chem(c, ci, runs, tp, zs12, zo12) for c, (ci, runs) in {**have, **hx}.items()}
                l12 = all(r["ledger_ok"] for r in per12.values())
                g12 = not any(v["fail"] for r in per12.values() for v in r["gradient_E"].values())
                s12 = not any(r["snapshot_errors"] for r in per12.values())
                ck12 = bool(l12 and g12 and nest is True and s12)
                doc["extension"] = {"per_chemistry": {str(c): per12[c] for c in per12},
                                    "summary": {str(c): chem_summary(per12[c]) for c in per12},
                                    "row1_checks": {"ledger_all_runs_ok": l12, "E_gradient_ok": g12, "pass": ck12},
                                    "decision": decide_ext(ck12, {c: per12[c]["stores"] for c in per12},
                                                           {c: per12[c]["organises"] for c in per12})}
                st = {c for c in per12 if per12[c]["stores"]}
                doc["extension"]["storers_vs_non_storers"] = {
                    "storers": sorted(st), "non_storers": sorted(set(per12) - st)}
    doc["seconds"] = round(time.time() - t0, 1)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(strip(doc), indent=1, default=float))
    try:
        plots(per, out_dir / "media", tp)
    except Exception as e:  # not a decision input
        print(f"plots failed: {e}")
    print(json.dumps(strip({k: doc.get(k) for k in ("decision", "row1_checks", "summary", "main_missing")}),
                     indent=1, default=float)[:8000])
    return doc


def cmd_analyze_pilot(out_dir=None, root=None, jobs=4, tp=TP_MAIN):
    """README "Pilot" (+ R3): ledger checks; far coupled primary-pair Forms in D9; excited fraction of the pair types
    in the core; steps/s; block SE of Δ_s and the minimum detectable Δ at z = 3.5 (not Δ itself); stop rule."""
    out_dir = pathlib.Path(out_dir or EXP_DIR)
    root = pathlib.Path(root or RUNS)
    have, missing = load_chems(PILOT, root, jobs)
    doc = {"id": "exp-013", "analysis": "pilot (README 'Pilot and stopping rule', amendment R3)",
           "created": X.now_iso(), "analysis_git_commit": X.git_commit(), "missing": {str(c): v for c, v in missing.items()},
           "per_chemistry": {}}
    zero = []
    for c, (ci, runs) in have.items():
        h9 = runs["D9"]["hist"]
        sel_types = sorted({t for pr in ci["pairs"] for t in pr})
        b = {a: block_mean(runs[a]["t"], stock_snap(runs[a], 0, ci), tp) for a in ARMS}
        nsc = mean_count(runs["D0"], "nt_far", ci["scarce"][0], tp)
        r3 = storage_stat(b["D9"], b["E9"], b["D0"], b["E0"], tp, Z_STORE, nsc)
        doc["per_chemistry"][str(c)] = {
            "primary_pair": list(ci["pairs"][0]), "scarce_type": ci["scarce"][0],
            "ledger": {a: runs[a]["ledger"] for a in ARMS}, "ledger_ok": all(runs[a]["ledger"]["ok"] for a in ARMS),
            "far_coupled_primary_forms_D9": {"whole_run": h9["far_cf_total"][0], "late_window": h9["far_cf_late"][0],
                                             "by_500tau": h9["far_cf_by_500"][0]},
            "excited_fraction_core": {a: {str(t): float(runs[a]["hist"]["exc"]["core_all"][t]) for t in sel_types}
                                      for a in ARMS},
            "excited_fraction_core_late": {a: {str(t): float(runs[a]["hist"]["exc"]["core_late"][t])
                                               for t in sel_types} for a in ARMS},
            "steps_per_sec": {a: runs[a].get("steps_per_sec") for a in ARMS},
            "R3_power": {"block_SE_of_delta": r3["se"], "block_SE_uncorrected": r3["se_uncorrected"],
                         "rho_hat": r3["rho_hat"], "n_eff": r3["n_eff"], "n_blocks": r3["n"],
                         "rho_clipped": r3["rho_clipped"], "neff_floored": r3["neff_floored"],
                         "min_detectable_delta_z3.5": r3["min_detectable_delta"],
                         "min_detectable_delta_z3.5_uncorrected": r3["min_detectable_delta_uncorrected"],
                         "min_detectable_delta_tcrit": r3["min_detectable_delta_tcrit"],
                         "min_detectable_delta_in_bonds": r3["min_detectable_delta"] * nsc,
                         "far_scarce_atoms_D0_mean": nsc, "floor": r3["floor"], "floor_in_bonds": r3["floor_in_bonds"],
                         "mdd_exceeds_floor": bool(r3["min_detectable_delta"] > r3["floor"]),
                         "far_primary_bonds_mean": {a: float(np.asarray(runs[a]["pair_far"], float)[
                             bmask(runs[a], tp), 0].mean()) for a in ARMS},
                         "note": "Δ_s itself is not computed or reported in the pilot (SE and ρ̂ only)"}}
        if h9["far_cf_total"][0] == 0:
            zero.append(c)
    doc["stop"] = bool(len(have) == len(PILOT) and len(zero) == len(PILOT))
    doc["stop_rule"] = ("far coupled primary-pair Forms in D9 are 0 in both pilot chemistries → stop, record row 5 for "
                        "the pilot chemistries as a diagnosed finding, diagnose before the main budget (A10: whole run)")
    doc["verdict"] = ("incomplete pilot" if missing else
                      ("STOP" if doc["stop"] else "continue: run the remaining four chemistries unchanged"))
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "pilot-diagnostics.json").write_text(json.dumps(strip(doc), indent=1, default=float))
    print(json.dumps(strip(doc), indent=1, default=float)[:6000])
    return doc


# ============================================================================ plots
def plots(per, media, tp):
    if not per:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    media.mkdir(parents=True, exist_ok=True)
    col = {"D9": "tab:red", "E9": "tab:blue", "D0": "0.3", "E0": "0.65"}
    ls = {"D9": "-", "E9": "-", "D0": "--", "E0": "--"}
    cs = sorted(per)
    n = len(cs)
    fig, axs = plt.subplots(2, max(1, (n + 1) // 2), figsize=(4.2 * max(1, (n + 1) // 2), 7), squeeze=False)
    for ax, c in zip(axs.flat, cs):
        sp = per[c]["descriptive"]["stock_profile"]
        for a in ARMS:
            ax.plot(sp["d"], sp[a], ls[a], color=col[a], lw=1, label=a)
        ax.axvline(ELL_S, color="0.5", lw=0.5, ls=":")
        ax.set_title(f"c{c} pair {tuple(per[c]['primary'])}: bonds per scarce atom", fontsize=8)
        ax.set_xlabel("d = r − r_e (σ)", fontsize=8)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(media / "stock_profile.png", dpi=110)
    plt.close(fig)
    fig, axs = plt.subplots(2, max(1, (n + 1) // 2), figsize=(4.2 * max(1, (n + 1) // 2), 7), squeeze=False)
    xs = [tp.late[0] + tp.block * (i + 0.5) for i in range(tp.nblocks())]
    for ax, c in zip(axs.flat, cs):
        bl = per[c]["storage"]["blocks"]
        for a in ARMS:
            ax.plot(xs, bl[a], ls[a], marker=".", color=col[a], lw=1, label=a)
        s = per[c]["storage"]
        ax.set_title(f"c{c}: far stock; Δ {s['delta']:.4f} z {s['z']:.1f} floor {s['floor']:.4f}", fontsize=8)
        ax.set_xlabel("τ past the start", fontsize=8)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(media / "stock_blocks.png", dpi=110)
    plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    x = np.arange(n)
    dl = [per[c]["storage"]["delta"] for c in cs]
    se = [per[c]["storage"]["se"] for c in cs]
    fl = [per[c]["storage"]["floor"] for c in cs]
    axs[0].errorbar(x, dl, yerr=[3.5 * s for s in se], fmt="o", color="k", label="Δ_s ± 3.5 SE")
    axs[0].scatter(x, fl, marker="_", s=300, color="tab:red", label="floor")
    axs[0].axhline(0, color="0.6", lw=0.5)
    axs[0].set_xticks(x, [str(c) for c in cs])
    axs[0].set_title("storage excess Δ_s (difference of differences)", fontsize=9)
    axs[0].legend(fontsize=7)
    for k, m in enumerate(ORG_METRICS):
        axs[1].scatter(x + (k - 1) * 0.2, [per[c]["organisation"][m]["delta"] for c in cs], label=m)
    axs[1].axhline(ORG_DELTA, color="0.5", lw=0.5, ls="--")
    axs[1].axhline(-ORG_DELTA, color="0.5", lw=0.5, ls="--")
    axs[1].set_xticks(x, [str(c) for c in cs])
    axs[1].set_title("organisation Δ (relative to D0; O1/O3 without storage pairs)", fontsize=9)
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(media / "excess_and_organisation.png", dpi=110)
    plt.close(fig)


# ============================================================================ smoke (GPU)
def run_engine(r, out, rid, steps, extra=()):
    shutil.rmtree(out / rid, ignore_errors=True)
    cmd = engine_cmd(r, out=out, run_id_=rid, steps=steps, hist_every=SMOKE_HIST_EVERY,
                     snap_every=SMOKE_SNAP_EVERY) + list(extra)
    t0 = time.time()
    with open(out / f"{rid}.log", "w") as lf:
        rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
    if rc:
        raise SystemExit(f"engine failed ({rid}), see {out / (rid + '.log')}")
    return time.time() - t0


def cmd_smoke():
    """README preconditions + R4, for chemistry SMOKE_CHEM:
    (a) nesting: lock on, G1 = 0, arm A (the D0 export) ≡ lock off (v0.3 twin), 20 τ: final pos, bonds, e, every
        snapshot, events and rxn_hist bit for bit;
    (b) R4 table: the D9 export's ΔG equals the oracle's Chemistry.lock_table() at G1 = 9 exactly, and the engine
        used it (config dG source "export");
    (c) throughput: 4 concurrent 20 τ jobs (D9, E9, E0, and a second D9: determinism under concurrency);
    (d) the 20 τ D9 run's ledger closes; R4: plain primary-pair Forms D9/D0 < 0.1 (A13);
    (e) continuation: D9 10 + 10 τ ≡ 20 τ (pos, bonds, e);
    (f) the analysis pipeline on the smoke runs with a scaled time plan (format check only)."""
    from ark_oracle.chemistry import Chemistry
    from ark_oracle.config import DEFAULT_PHYSICS
    SMOKE_DIR.mkdir(parents=True, exist_ok=True)
    out = SMOKE_DIR
    chem = SMOKE_CHEM
    steps = tstep(SMOKE_TAU)
    for arm in ARMS:
        if not (export_dir(arm, chem) / "meta.json").exists():
            raise SystemExit("exports missing: run `build` first")
    off_dir = out / "exports" / f"v03-D-c{chem}"
    build_export("D0", chem, off_dir, lock=False)
    rep = {"chem": chem, "steps": steps, "tau": SMOKE_TAU, "checks": {}, "git_commit": X.git_commit(),
           "engine_binary_mtime": time.ctime(BIN.stat().st_mtime)}
    ck = rep["checks"]
    ck["lock-off twin start bytes = D0 export (pos, types, bonds, e, events)"] = all(
        sha(off_dir / f) == sha(export_dir("D0", chem) / f) for f in ("pos.f64", "types.i32", "bonds.i32", "e.i8",
                                                                       "events.json"))
    mk = lambda arm: {"state": str(export_dir(arm, chem))}
    # (a)
    w_off = run_engine({"state": str(off_dir)}, out, "nest-lock-off", steps)
    w_on = run_engine(mk("D0"), out, "D0", steps)
    h_off, h_on = Z.final_hashes(out / "nest-lock-off"), Z.final_hashes(out / "D0")
    c_off = json.loads((out / "nest-lock-off" / "config.json").read_text())
    c_on = json.loads((out / "D0" / "config.json").read_text())
    hist_same = (out / "nest-lock-off" / "rxn_hist.jsonl").read_bytes() == (out / "D0" / "rxn_hist.jsonl").read_bytes()
    rep["nesting"] = {"lock_off": h_off, "lock_on_G1_0_A": h_on, "rxn_hist_identical": hist_same,
                      "law_flags": [c_off.get("law_kinetic_lock"), c_on.get("law_kinetic_lock")],
                      "G1": [None, (c_on.get("kinetic_lock") or {}).get("G1")],
                      "spec": [c_off.get("spec_version"), c_on.get("spec_version")],
                      "identical": bool(h_off == h_on and hist_same and c_off.get("law_kinetic_lock") is False
                                        and c_on.get("law_kinetic_lock") is True
                                        and float((c_on.get("kinetic_lock") or {}).get("G1", -1)) == 0.0),
                      "wall_s": [round(w_off, 1), round(w_on, 1)]}
    ck["(a) lock on, G1 = 0, arm A ≡ lock off, 20 τ (pos, bonds, e, every snapshot, events, rxn_hist)"] = \
        rep["nesting"]["identical"]
    # (b)
    m9 = json.loads((export_dir("D9", chem) / "meta.json").read_text())
    lt = Chemistry.from_seed(chem, DEFAULT_PHYSICS).lock_table(DEFAULT_PHYSICS)
    ck["(b) R4: D9 export ΔG == oracle Chemistry.lock_table() (G1 = 9), exactly"] = bool(
        np.array_equal(np.array(m9["dG"], float), lt))
    ck["(b) D0 export ΔG all zero, G1 override 0"] = bool(
        not np.any(json.loads((export_dir("D0", chem) / "meta.json").read_text())["dG"]))
    ci = ci_light(chem)
    pa, pb = ci["pairs"][0]
    rep["primary_pair"] = [pa, pb]
    rep["primary_dG"] = float(lt[pa, pb])
    # (c)
    batch = [("D9", "D9"), ("E9", "E9"), ("E0", "E0"), ("D9", "D9-dup")]
    t0 = time.time()
    procs = []
    for arm, rid in batch:
        shutil.rmtree(out / rid, ignore_errors=True)
        lf = open(out / f"{rid}.log", "w")
        procs.append((arm, rid, subprocess.Popen(engine_cmd(mk(arm), out=out, run_id_=rid, steps=steps,
                                                            hist_every=SMOKE_HIST_EVERY, snap_every=SMOKE_SNAP_EVERY),
                                                 stdout=lf, stderr=subprocess.STDOUT), lf))
    for arm, rid, p, lf in procs:
        p.wait()
        lf.close()
        if p.returncode:
            raise SystemExit(f"engine failed ({rid})")
    wall4 = time.time() - t0
    per = {rid: {"engine_median_steps_per_s": Z.engine_sps(out / rid),
                 "progress_steps_per_s": json.loads((out / rid / "progress.json").read_text()).get("steps_per_sec")}
           for _, rid, _, _ in procs}
    agg = sum(v["engine_median_steps_per_s"] for v in per.values())
    per_job = agg / len(per)
    n_main = len(MAIN) * len(ARMS)
    rep["throughput"] = {"jobs": len(per), "per_job": per, "aggregate_engine_steps_per_s": round(agg, 1),
                         "aggregate_wall_steps_per_s": round(len(per) * steps / wall4, 1), "wall_s": round(wall4, 1),
                         "single_job_steps_per_s": Z.engine_sps(out / "D0"),
                         "projected_hours_main_24_runs": round(n_main * tstep(RUN_TAU) / agg / 3600, 2),
                         "projected_hours_main_rounds": round(math.ceil(n_main / 4) * tstep(RUN_TAU) / per_job / 3600, 2),
                         "projected_hours_pilot_8_runs": round(2 * tstep(RUN_TAU) / per_job / 3600, 2)}
    hd9, hdup = Z.final_hashes(out / "D9"), Z.final_hashes(out / "D9-dup")
    ck["(c) two concurrent D9 runs are bit-identical"] = bool(hd9 == hdup)
    # (d)
    r9 = {"arm": "D9", "chem": chem, "state": str(export_dir("D9", chem))}
    lc = ledger_check(out / "D9", str(export_dir("D9", chem)))
    rep["locked_run"] = {"ledger": lc, "config_errors": check_config(r9, out / "D9"),
                         "engine_dG_minus_export_max_abs": float(np.abs(np.array(json.loads(
                             (out / "D9" / "config.json").read_text())["kinetic_lock"]["dG"], float)
                             - np.array(m9["dG"], float)).max()),
                         "kinetic_lock_block": {k: json.loads((out / "D9" / "config.json").read_text())["kinetic_lock"].get(k)
                                                for k in ("G1", "arm", "dG_source", "kappa0_cap")}}
    ck["(d) D9 20 τ: ledger closes (ledger_error 0, ledger.csv ok, nominal closure)"] = lc["ok"]
    ck["(d) D9 config: lock arm A, G1 9, ΔG source export = the export's table, laws on"] = not rep["locked_run"]["config_errors"]
    for arm in ("E9", "E0", "D0"):
        ck[f"(d) {arm} 20 τ: ledger closes"] = ledger_check(out / arm, str(export_dir(arm, chem)))["ok"]
    ck["(d) D0 config: G1 0 from the override"] = not check_config({"arm": "D0", "chem": chem,
                                                                  "state": str(export_dir("D0", chem))}, out / "D0")
    h0, h9 = Z.Hist(out / "D0"), Z.Hist(out / "D9")
    k = pa * ci["K"] + pb
    f0, f9 = int(h0.pair[:, 0, k].sum()), int(h9.pair[:, 0, k].sum())
    rep["locked_run"]["plain_primary_forms"] = {"D0": f0, "D9": f9, "ratio": f9 / f0 if f0 else None,
                                                "e^-dG": math.exp(-rep["primary_dG"]), "criterion": f"< {SUPPRESS_MAX}"}
    rep["locked_run"]["coupled_primary_forms"] = {"D0": int(h0.xp[:, 0, k].sum()), "D9": int(h9.xp[:, 0, k].sum())}
    rep["locked_run"]["plain_forms_all_pairs"] = {"D0": int(h0.pair[:, 0].sum()), "D9": int(h9.pair[:, 0].sum())}
    ck["(d) R4: plain primary-pair Forms suppressed in D9 against D0 (ratio < 0.1, D0 > 0)"] = bool(
        f0 > 0 and f9 / f0 < SUPPRESS_MAX)
    # (e)
    half = steps // 2
    run_engine(mk("D9"), out, "cont-a", half)
    run_engine({"state": str(out / "cont-a" / "final_state")}, out, "cont-b", steps - half)
    hb = Z.final_hashes(out / "cont-b")
    rep["continuation"] = {"bit_identical_final_state": all(hd9[x] == hb[x] for x in ("pos", "bonds", "e"))}
    ck["(e) continuation 10 + 10 τ ≡ 20 τ (pos, bonds, e)"] = rep["continuation"]["bit_identical_final_state"]
    # (f)
    try:
        runs = {}
        for arm in ARMS:
            runs[arm] = summarise_run({"rdir": str(out / arm), "state": str(export_dir(arm, chem)), "ci": ci,
                                       "tp": TP_SMOKE, "start_step": START_STEP, "census": True})
        res = analyse_chem(chem, ci, runs, TP_SMOKE, z_store_thr(6), z_org_thr(6))
        rep["pipeline"] = {"ok": True, **strip({"storage": {k: res["storage"][k] for k in
                                                            ("delta", "z", "z_uncorrected", "rho_hat", "n_eff",
                                                             "floor", "floor_in_bonds", "delta_in_bonds", "n", "df",
                                                             "stock_means", "far_pair_bonds_mean")},
                                                "null_mode": res["null_mode"], "neff_floored": res["neff_floored"],
                                                "gradient_E": {a: {k: g[k] for k in ("z", "z_uncorrected",
                                                                                     "gradient_in_bonds", "fail")}
                                                               for a, g in res["gradient_E"].items()},
                                                "S100": res["descriptive"]["S100"],
                                                "census_D9": res["descriptive"]["census"]["D9"],
                                                "coupled_D9": res["descriptive"]["coupled"].get("D9"),
                                                "org_effects": res["organisation"]["effect_metrics"],
                                                "O_deltas": {m: res["organisation"][m]["delta"] for m in ORG_METRICS},
                                                "snapshot_errors": res["snapshot_errors"]})}
    except Exception as e:
        import traceback
        rep["pipeline"] = {"ok": False, "error": repr(e), "trace": traceback.format_exc()}
    ck["(f) analysis pipeline runs on real engine output (scaled plan)"] = rep["pipeline"]["ok"]
    rep["pass"] = all(ck.values())
    (out / "smoke.json").write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps(rep, indent=1, default=float))
    return rep["pass"]


# ============================================================================ selftest (CPU, synthetic)
def synth_runs(rng, tp, ci, stock, nsc=1000.0, noise=0.002, o_shift=None, trend=None):
    """Synthetic run summaries for the four arms: stock[arm] = mean far primary-pair bonds per far scarce atom."""
    K = ci["K"]
    times = np.array(tp.coarse_times())
    M = len(times)
    runs = {}
    for a in ARMS:
        nt = np.full((M, K), nsc)
        pf = np.zeros((M, len(ci["pairs"])))
        tr = (trend or {}).get(a)
        pf[:, 0] = np.maximum(0, stock[a] + (tr(times) if tr else 0.0) + noise * rng.standard_normal(M)) * nsc
        if len(ci["pairs"]) > 1:
            pf[:, 1] = 0.01 * nsc
        sh = (o_shift or {}).get(a, 0.0)
        runs[a] = {"t": times, "pair_far": pf, "pair_near": pf.copy(), "nt_far": nt, "nt_near": nt.copy(),
                   "ends_in": nt * (1.0 + sh) + 0.001 * rng.standard_normal((M, K)),
                   "ends_ex": nt * (1.0 + sh) + 0.001 * rng.standard_normal((M, K)),
                   "eb_in": nt * 2.0 * (1 + sh), "eb_ex": nt * 2.0 * (1 + sh) + 0.001 * rng.standard_normal((M, K)),
                   "sat_far": nt * 0.5, "sat_all": nt * 0.5, "counts": np.full(K, 2000),
                   "o2_bw": 3.0 + 0.01 * rng.standard_normal(M), "o2_aw": 2.0 + 0.01 * rng.standard_normal(M),
                   "prof_bonds": np.ones(141), "prof_scarce": np.ones(141) * 10,
                   "series": [{"t": float(t), "keys": np.arange(5, dtype=np.int64), "far": np.ones(5, bool),
                               "n": np.zeros(5, np.int64), "lam": np.zeros(5)} for t in times],
                   "ledger": {"ok": True}, "snapshot_errors": [], "hist": None, "steps_per_sec": 1.0}
    return runs


def cmd_selftest():
    t0 = time.time()
    res = []

    def check(name, cond, info=""):
        res.append((name, bool(cond), info))
        print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)

    tp = TP_MAIN
    # --- screen and pairs
    rows = run_screen()
    q = [r["seed"] for r in rows if r["pairs"]]
    check("screen 1001–1120 (A2.1): 26 qualify, exactly the A2.1 list", q == list(SCREEN_EXPECTED) and len(q) == 26,
          f"{len(q)}: {q}")
    check("screen: main = first six, extension = next six (A2.1)", q[:6] == list(MAIN) and q[6:12] == list(EXTENSION))
    two = [r["seed"] for r in rows if len(r["pairs"]) > 1 and r["seed"] in MAIN]
    check("screen: two-pair main chemistries 1007, 1016, 1029", tuple(two) == TWO_PAIR_EXPECTED, str(two))
    check("screen: the same set with counts/N instead of drawn fractions (A1)",
          all(r.get("same_with_counts", True) for r in rows) and not any(r.get("counts_only") for r in rows))
    prim = {r["seed"]: tuple(r["primary"]) for r in rows if r["pairs"]}
    check("primary pairs: 1003 (4,5), 1007 (0,1), 1011 (1,1), 1016 (0,5), 1029 (2,6), 1034 (6,6)",
          [prim[c] for c in MAIN] == [(4, 5), (0, 1), (1, 1), (0, 5), (2, 6), (6, 6)], str([prim[c] for c in MAIN]))
    check("order_pairs: largest B, ties lower a then lower b", [(p["a"], p["b"]) for p in order_pairs(
        [{"a": 1, "b": 2, "B": 2.0}, {"a": 0, "b": 3, "B": 2.0}, {"a": 0, "b": 1, "B": 3.0}, {"a": 0, "b": 2, "B": 2.0}])]
          == [(0, 1), (0, 2), (0, 3), (1, 2)])
    check("scarce type: smaller fraction; tie → lower index; homo-pair → a",
          scarce_type(0, 2, [0.3, 0.1, 0.2]) == 2 and scarce_type(1, 2, [0.1, 0.2, 0.2]) == 1
          and scarce_type(2, 1, [0.1, 0.2, 0.2]) == 1 and scarce_type(3, 3, [0.1] * 4) == 3)
    sc_main = {c: chem_info(c)["pairs"][0]["scarce"] for c in MAIN}
    check("scarce types of the main primaries: 1003→5, 1007→0, 1011→1, 1016→5, 1029→2, 1034→6",
          [sc_main[c] for c in MAIN] == [5, 0, 1, 5, 2, 6], str(sc_main))
    check("every main and extension chemistry has an exp-003 start state (A2.1)",
          all(exp003_has(c) for c in MAIN + EXTENSION), str([c for c in MAIN + EXTENSION if not exp003_has(c)]))
    # screen rule edges
    tt = {"K": 2, "fractions": [0.5, 0.5], "Estar": [3.0, 4.0], "dG": np.array([[0, 6.0], [6.0, 0]]),
          "B": np.array([[0, 4.0], [4.0, 0]])}
    check("screen rule: ΔG = 6, B = 4 = E*max, f = 0.5 qualifies; E*max < B fails; ΔG 5.99 fails; f 0.079 fails",
          len(storage_pairs(tt)) == 1 and not storage_pairs({**tt, "Estar": [3.0, 3.99]})
          and not storage_pairs({**tt, "dG": np.array([[0, 5.99], [5.99, 0]])})
          and not storage_pairs({**tt, "fractions": [0.921, 0.079]}))
    # §3.7 tables
    ok = True
    for c in MAIN + EXTENSION:
        t = chem_info(c)
        ok &= np.allclose(t["dG"], lock_formula(t["chi"], G1), rtol=0, atol=1e-12) and np.array_equal(t["dG"], t["dG"].T)
    check("§3.7: oracle lock_table = G1·max(0, cos(χa+χb))^8 (≤ 1e-12), symmetric, for the 12 chemistries", ok)
    # --- z thresholds
    check("A8: Bonferroni thresholds reproduce 3.5 / 3.8 at 6 chemistries",
          abs(z_store_thr(6) - 3.5) < 1e-9 and abs(z_org_thr(6) - 3.8) < 1e-9)
    check("A8: 12-chemistry thresholds 3.68 / 3.97", abs(z_store_thr(12) - 3.68) < 0.01 and abs(z_org_thr(12) - 3.97) < 0.01,
          f"{z_store_thr(12):.3f} {z_org_thr(12):.3f}")
    zc = E.z_equiv(2.1447866879169273, 14)
    check("t → z: t(14) = 2.1448 (p = 0.05) → z = 1.960", abs(zc - 1.959964) < 2e-4, f"{zc:.5f}")
    zt = E.z_equiv(4.0, 14)
    check("t(14) = 4 → z below 4 (heavier tail)", 3.0 < zt < 4.0, f"{zt:.3f}")
    # --- time plan, blocks, keep set
    check("late window: 151 snapshots, 15 blocks, non-overlapping S windows 1500..2900",
          len(tp.coarse_times()) == 151 and tp.nblocks() == 15 and tp.window_starts() == [1500.0 + 100 * k for k in range(15)])
    bi = block_index(tp.coarse_times(), tp)
    check("blocks: t = 1500 excluded, 10 snapshots per block, (1500, 1600] → 0, 3000 → 14",
          bi[0] == -1 and all((bi == u).sum() == 10 for u in range(15)) and bi[1] == 0 and bi[10] == 0
          and bi[11] == 1 and bi[-1] == 14)
    ks = keep_steps()
    check("keep set: 151 absolute steps 2 200 000 … 3 700 000 every 10 000",
          len(ks) == 151 and min(ks) == 2_200_000 and max(ks) == 3_700_000 and all((s - 2_200_000) % 10_000 == 0 for s in ks))
    check("smoke plan: 21 snapshots, 4 blocks, last part = 2 blocks",
          len(TP_SMOKE.coarse_times()) == 21 and TP_SMOKE.nblocks() == 4 and int(round(TP_SMOKE.last_part / TP_SMOKE.block)) == 2)
    tmpd = pathlib.Path(tempfile.mkdtemp())
    (tmpd / "snapshots").mkdir()
    for st in (2_190_000, 2_200_000, 2_205_000, 3_700_000, 3_710_000):
        (tmpd / "snapshots" / f"pos_{st}.f32").write_bytes(b"x")
    Z.prune_snapshots(tmpd, ks)
    left = sorted(int(f.stem.split("_")[1]) for f in (tmpd / "snapshots").iterdir())
    shutil.rmtree(tmpd)
    check("prune keeps only the keep set", left == [2_200_000, 3_700_000], str(left))
    # --- run plan
    pp, pm, pe = plan("pilot"), plan("main"), plan("ext")
    check("plan: pilot 8 (1003, 1007), main 16 (1011, 1016, 1029, 1034; pilot not rerun), ext 24 (1037 … 1060)",
          len(pp) == 8 and len(pm) == 16 and len(pe) == 24 and {r["chem"] for r in pm} == {1011, 1016, 1029, 1034}
          and {r["chem"] for r in pp} == {1003, 1007} and {r["chem"] for r in pe} == {1037, 1041, 1043, 1044, 1055, 1060})
    check("plan: every run 3 M steps from step 700 000, ids exp-013-c<s>-<arm>",
          all(r["start_step"] == 700_000 and r["steps"] == 3_000_000 for r in pp + pm + pe)
          and pp[0]["id"] == "exp-013-c1003-D9" and pp[0]["state"].endswith("exp-013-exports/D9-c1003"))
    cmd = engine_cmd(pp[0])
    check("engine command: hist 25 τ, 0.4 σ × 141 bins, profile 1 τ, snapshots 10 τ",
          cmd[cmd.index("--hist-every") + 1] == "25000" and cmd[cmd.index("--rxn-hist-width") + 1] == "0.4"
          and cmd[cmd.index("--rxn-hist-bins") + 1] == "141" and cmd[cmd.index("--profile-every") + 1] == "1000"
          and cmd[cmd.index("--snapshot-every") + 1] == "10000")
    # --- AR(1) effective sample size (A2.2, A3 F1/F2)
    ar = np.zeros(20_000)
    e_ = np.random.Generator(np.random.PCG64(41)).standard_normal(20_000)
    for i in range(1, 20_000):
        ar[i] = 0.6 * ar[i - 1] + e_[i]
    r = ar1_sample(ar)
    check("AR(1) ρ = 0.6 (n = 20 000): ρ̂ within 0.02; n_eff = n(1 − ρ̂)/(1 + ρ̂); SE = sd/√n_eff; df = n_eff − 1",
          abs(r["rho_hat"] - 0.6) < 0.02 and abs(r["n_eff"] - 20_000 * (1 - r["rho_hat"]) / (1 + r["rho_hat"])) < 1e-6
          and abs(r["se"] - r["sd"] / math.sqrt(r["n_eff"])) < 1e-15 and abs(r["df"] - (r["n_eff"] - 1)) < 1e-12
          and not r["rho_clipped"] and not r["neff_floored"], f"ρ̂ {r['rho_hat']:.4f} n_eff {r['n_eff']:.0f}")
    rg = np.random.Generator(np.random.PCG64(42))
    fp_c = fp_u = 0
    nrep = 3000
    for _ in range(nrep):
        x = np.zeros(15)
        x[0] = rg.standard_normal() / math.sqrt(1 - 0.7 ** 2)
        for i in range(1, 15):
            x[i] = 0.7 * x[i - 1] + rg.standard_normal()
        q_ = ar1_sample(x)
        fp_c += abs(q_["z"]) > 1.96
        fp_u += abs(q_["z_uncorrected"]) > 1.96
    check("AR(1) ρ = 0.7, 15 blocks, null: corrected |z| > 1.96 rate under half the uncorrected one (A21: still "
          "above 5%, ρ̂ is biased low at n = 15)", fp_u / nrep > 0.3 and fp_c < 0.5 * fp_u,
          f"uncorrected {fp_u / nrep:.3f}, corrected {fp_c / nrep:.3f}")
    ext_ = np.sin(2 * math.pi * (np.arange(15) + 1) / 16)       # extremal centred lag-1 vector for n = 15
    r = ar1_sample(0.01 + 0.002 * ext_)
    check("A18: at n = 15 the centred lag-1 ρ̂ cannot exceed cos(π/8) = 0.924 < 0.98 (upper clip unreachable); "
          "the n_eff floor binds there (n_eff 0.6 → 2, df 1)",
          abs(r["rho_hat_raw"] - math.cos(math.pi / 8)) < 1e-12 and not r["rho_clipped"] and r["neff_floored"]
          and r["n_eff"] == 2.0 and abs(r["df"] - 1.0) < 1e-15 and abs(r["se"] - r["sd"] / math.sqrt(2)) < 1e-15,
          f"ρ̂ raw {r['rho_hat_raw']:.5f} z {r['z']:.2f}")
    hs = 0.01 + 0.002 * np.sin(2 * math.pi * (np.arange(200) + 1) / 201)
    r = ar1_sample(hs)
    check("ρ clip (F1) mechanics on a long smooth series (n = 200): ρ̂ 0.9998 → 0.98, flagged rho_clipped; "
          "n_eff = 200 · 0.02/1.98 = 2.02 (not floored)",
          r["rho_hat_raw"] > 0.98 and r["rho_hat"] == 0.98 and r["rho_clipped"] and not r["neff_floored"]
          and abs(r["n_eff"] - 200 * 0.02 / 1.98) < 1e-12, f"ρ̂ raw {r['rho_hat_raw']:.5f}")
    alt = 0.01 + 0.001 * np.array([1.0, -1.0] * 7 + [0.0])
    r = ar1_sample(alt)
    check("ρ clip low: alternating series ρ̂ < 0 → 0 (rho_clipped_low, not flagged); n_eff = 15, z = uncorrected z",
          r["rho_hat_raw"] < 0 and r["rho_hat"] == 0.0 and r["rho_clipped_low"] and not r["rho_clipped"]
          and r["n_eff"] == 15 and abs(r["z"] - r["z_uncorrected"]) < 1e-12)
    ramp_ = 0.01 + 0.001 * np.arange(15) + 1e-4 * np.array([1.0, -1.0] * 7 + [0.0])
    r = ar1_sample(ramp_)
    check("n_eff floor (A2.2): ramp with 0.765 < ρ̂ < 0.98 → n_eff = 2, df = 1, flagged neff_floored only",
          13 / 17 < r["rho_hat_raw"] < 0.98 and r["n_eff"] == 2.0 and r["neff_floored"] and not r["rho_clipped"]
          and r["z"] < r["z_uncorrected"], f"ρ̂ {r['rho_hat_raw']:.3f} z {r['z']:.2f} vs {r['z_uncorrected']:.2f}")
    tz = t_for_z(3.5, 1.0)
    check("at the floor (df = 1) z ≥ 3.5 needs t ≈ 1.4e3 (A3 F2 note)", 1.3e3 < tz < 1.5e3 and
          abs(E.z_equiv(tz, 1.0) - 3.5) < 1e-6, f"t {tz:.0f}")
    r = ar1_sample(np.full(15, 0.005))
    check("frozen constant offset (A17): zero variance → untestable, z = 0, flagged zero_variance",
          r["degenerate_zero_variance"] and r["z"] == 0.0 and r["t"] == 0.0 and r["n_eff"] == 2.0
          and not r["rho_clipped"] and not r["neff_floored"])
    # --- storage statistic (nsc = mean far scarce atoms per snapshot in D0)
    nb = 15
    g = lambda m, sd, sh: m + sd * np.random.Generator(np.random.PCG64(sh)).standard_normal(nb)
    D9, E9, D0, E0 = g(0.10, 0.002, 1), g(0.0, 0.002, 2), g(0.02, 0.002, 3), g(0.02, 0.002, 4)
    r = storage_stat(D9, E9, D0, E0, tp, 3.5, 1000.0)
    dd = (D9 - E9) - (D0 - E0)
    check("Δ_s = mean of (D9 − E9) − (D0 − E0); df_uncorrected 14; stores",
          abs(r["delta"] - dd.mean()) < 1e-15 and r["df_uncorrected"] == 14 and r["stores"],
          f"Δ {r['delta']:.4f} z {r['z']:.1f} (uncorrected {r['z_uncorrected']:.1f}) ρ̂ {r['rho_hat']:.2f}")
    check("Δ_s: SE = sd/√n_eff, uncorrected sd/√15, min detectable Δ = 3.5 SE (both), in bonds",
          abs(r["se"] - dd.std(ddof=1) / math.sqrt(r["n_eff"])) < 1e-15
          and abs(r["se_uncorrected"] - dd.std(ddof=1) / math.sqrt(15)) < 1e-15
          and abs(r["min_detectable_delta"] - 3.5 * r["se"]) < 1e-15
          and abs(r["min_detectable_delta_uncorrected"] - 3.5 * r["se_uncorrected"]) < 1e-15
          and abs(r["delta_in_bonds"] - 1000 * r["delta"]) < 1e-9
          and abs(r["stock_means_in_bonds"]["D9"] - 1000 * r["stock_means"]["D9"]) < 1e-9)
    r = storage_stat(g(1.03, 1e-4, 5), g(0, 1e-4, 6), g(1.0, 1e-4, 7), g(0, 1e-4, 8), tp, 3.5, 1000.0)
    check("relative floor: Δ = 0.03 < 0.05 × 1.0 fails despite z ≫ 3.5 and 30 bonds", not r["stores"] and r["pass_z"]
          and r["pass_bond_floor"] and not r["pass_rel_floor"] and abs(r["floor"] - 0.05) < 1e-3)
    r = storage_stat(g(0.0099, 1e-6, 9), g(0, 1e-6, 10), g(0.0, 1e-6, 11), g(0, 1e-6, 12), tp, 3.5, 1000.0)
    check("bond floor (A2.3): Δ × 1000 atoms = 9.9 bonds fails (relative floor ≈ 0 passes)",
          not r["stores"] and r["pass_rel_floor"] and not r["pass_bond_floor"] and r["pass_z"]
          and abs(r["floor_in_bonds"] - 10.0) < 1e-6, f"{r['delta_in_bonds']:.2f} bonds")
    r = storage_stat(g(0.0101, 1e-6, 9), g(0, 1e-6, 10), g(0.0, 1e-6, 11), g(0, 1e-6, 12), tp, 3.5, 1000.0)
    check("bond floor: 10.1 bonds passes", r["stores"], f"{r['delta_in_bonds']:.2f} bonds")
    r = storage_stat(g(0.0101, 1e-6, 9), g(0, 1e-6, 10), g(0.0, 1e-6, 11), g(0, 1e-6, 12), tp, 3.5, 0.0)
    check("bond floor: no far scarce atoms in D0 → never stores", not r["stores"] and r["floor"] == math.inf)
    nsc_b = 1000.0 + 15.0 * np.random.Generator(np.random.PCG64(43)).standard_normal(15)
    r = storage_stat(3.0 / nsc_b, np.zeros(15), np.zeros(15), np.zeros(15), tp, 3.5, float(nsc_b.mean()))
    check("frozen numerator (A19): 3 frozen far bonds over a fluctuating scarce count → z huge even corrected, "
          "but 3 bonds < 10 → not stores", r["z"] > 3.5 and not r["stores"] and not r["pass_bond_floor"]
          and abs(r["delta_in_bonds"] - 3.0) < 0.01, f"z {r['z']:.1f}, ρ̂ {r['rho_hat']}")
    r = storage_stat(g(0.11, 0.2, 13), g(0, 0.2, 14), g(0, 0.2, 15), g(0, 0.2, 16), tp, 3.5, 1000.0)
    check("z < 3.5 fails although Δ is above both floors", not r["stores"] and r["pass_floor"] and not r["pass_z"],
          f"z {r['z']:.2f}")
    ramp = np.concatenate([np.full(10, 0.2), np.full(5, 0.005)])
    r = storage_stat(ramp + g(0, 1e-4, 17), g(0, 1e-4, 18), g(0.02, 1e-4, 19), g(0.02, 1e-4, 20), tp, 0.0, 1000.0)
    check("R2 (z threshold 0 here): full window passes, last-500 Δ = 5 bonds below the bond floor → not stores",
          r["pass_full"] and not r["stores"] and r["last500"]["n_blocks"] == 5,
          f"last500 {r['last500']['delta_in_bonds']:.2f} bonds")
    ramp = np.concatenate([np.full(10, 0.2), 0.0105 + g(0, 1e-4, 21)[:5]])
    r = storage_stat(ramp, np.zeros(15), np.full(15, 0.0), np.zeros(15), tp, 0.0, 1000.0)
    check("R2: last-500 needs only the floor (10.5 bonds), no z", r["stores"] and r["last500"]["pass_floor"],
          f"{r['last500']['delta_in_bonds']:.2f} bonds, z_last {r['last500']['z_descriptive']:.2f}")
    r = storage_stat(ramp, np.zeros(15), np.full(15, 0.0), np.zeros(15), tp, 3.5, 1000.0)
    check("A2.2: the same 10-then-5 step series fails z ≥ 3.5 corrected (ρ̂ high) though uncorrected z passes",
          not r["pass_z"] and r["pass_z_uncorrected"] and r["neff_floored"],
          f"z {r['z']:.2f} vs {r['z_uncorrected']:.2f}, ρ̂ {r['rho_hat']:.2f}")
    r = storage_stat(np.full(15, -0.1) + g(0, 1e-3, 22), np.zeros(15), np.zeros(15), np.zeros(15), tp, 3.5, 1000.0)
    check("negative Δ never stores (one-sided)", not r["stores"] and r["z"] < 0)
    dr = drift_stat(np.concatenate([np.full(5, 1.0), np.full(5, 1.1), np.full(5, 1.2)]), tp, 100.0)
    check("E9 drift = (last 500 − first 500) / mean = 0.2/1.1; in bonds 0.2 × 100",
          abs(dr["drift_rel"] - 0.2 / 1.1) < 1e-12 and abs(dr["drift_in_bonds"] - 20.0) < 1e-9)
    # --- organisation
    s4 = {"D9": np.full(15, 1.03), "D0": np.full(15, 1.0), "E9": np.full(15, 1.0), "E0": np.full(15, 1.0)}
    s4 = {a: v + 1e-3 * np.random.Generator(np.random.PCG64(30 + k)).standard_normal(15) for k, (a, v) in enumerate(s4.items())}
    r = org_stat(s4, 3.8)
    check("org: Δ = ((D9 − D0) − (E9 − E0)) / |D0| ≈ 0.03 → effect", abs(r["delta"] - 0.03) < 0.003 and r["effect"],
          f"Δ {r['delta']:.4f} z {r['z']:.1f}")
    s4n = {**s4, "D9": s4["D9"] - 0.06}
    check("org: two-sided (Δ ≈ −0.03 is an effect)", org_stat(s4n, 3.8)["effect"] and org_stat(s4n, 3.8)["delta"] < 0)
    s4s = {a: (v - 1.0) * 0.5 + 1.0 for a, v in s4.items()}
    s4s["D9"] = s4s["D9"] - 0.012
    r = org_stat(s4s, 3.8)
    check("org: |Δ| < 0.02 (R1 floor) fails despite large z", not r["effect"] and abs(r["z"]) > 3.8, f"Δ {r['delta']:.4f}")
    nz = {a: np.full(15, 1.0) for a in ARMS}
    nz["D9"] = nz["D9"] + 0.03 + 0.06 * np.array([1.0, -1.0] * 7 + [0.0])
    r = org_stat(nz, 3.8)
    check("org: |Δ| ≥ 0.02 but |z| < 3.8 fails", not r["effect"] and abs(r["delta"]) >= 0.02, f"z {r['z']:.2f}")
    at = np.array([[100.0, 300.0]] * 15)
    x = np.array([[100.0, 900.0]] * 15)
    s, _ = std_blocks(at, x, np.array([0.5, 0.5]))
    check("standardisation: X_t = ends / (2 atoms), Σ f0_t X_t (0.5·0.5 + 0.5·1.5 = 1.0)", np.allclose(s, 1.0))
    # --- snapshot statistics on a hand configuration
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
    for row in bo:
        row[:] = np.concatenate([np.sort(row[row >= 0]), row[row < 0]])
    lam = np.zeros((3, 3, 3))
    lam[2, 0, 1] = lam[2, 1, 0] = 3.0
    lam[1, 0, 1] = lam[1, 1, 0] = 0.5
    Bt = np.array([[1.0, 3.0, 2.0], [3.0, 2.5, 0.5], [2.0, 0.5, 1.0]])
    cih = {"K": 3, "pairs": [(0, 1), (1, 1)], "scarce": [0, 1], "_lam": lam}
    s = snap_stats(P, bo, types, L, vc, cih, Bt, [2, 1, 1])
    farb = s["series"]["far"]
    check("snap: primary (0,1) bonds: keys [1, 21], far [True, False]; homo pair (1,1) far 1",
          list(s["series"]["keys"]) == [0 * 9 + 1, 2 * 9 + 3] and list(farb) == [True, False]
          and list(s["pair_far"]) == [1, 1] and list(s["pair_near"]) == [1, 0], str(s["series"]["keys"]))
    check("snap: census at the far (0,1) bond: type-2 atoms at 1.0 and 0.8 (λ 3) → n = 2, Λ = 6; near bond 0",
          list(s["series"]["n"]) == [2, 0] and abs(s["series"]["lam"][0] - 6.0) < 1e-12 and s["series"]["lam"][1] == 0,
          f"{s['series']['n']} {s['series']['lam']}")
    check("snap: far / near atoms per type", list(s["nt_far"]) == [2, 3, 2] and list(s["nt_near"]) == [1, 1, 0],
          f"{s['nt_far']} {s['nt_near']}")
    check("snap: far bond ends incl. = [3, 3, 2]; excl. storage pairs (0,1), (1,1) = [2, 0, 2]",
          list(s["ends_in"]) == [3, 3, 2] and list(s["ends_ex"]) == [2, 0, 2], f"{s['ends_in']} {s['ends_ex']}")
    check("snap: far Σ B over ends incl. = [3+2+2, 3+2.5+2.5, 2+2]; excl. = [4, 0, 4]",
          np.allclose(s["eb_in"], [7.0, 8.0, 4.0]) and np.allclose(s["eb_ex"], [4.0, 0.0, 4.0]), f"{s['eb_in']} {s['eb_ex']}")
    check("snap: full valence (valence 2, 1, 1): far [1, 3, 2]", list(s["sat_far"]) == [1, 3, 2], str(s["sat_far"]))
    try:
        import exp012d as Dd
        rp = np.random.Generator(np.random.PCG64(11))
        Lb = 30.0
        ty = rp.integers(0, 3, 600)
        Pr = rp.uniform(0, Lb, (600, 2))
        lamr = rp.uniform(0, 1, (3, 3, 3)) * (rp.uniform(0, 1, (3, 3, 3)) > 0.5)
        lamr = 0.5 * (lamr + lamr.transpose(0, 2, 1))
        i = np.where(ty == 0)[0][:60]
        j = np.where(ty == 1)[0][:60]
        lo_, hi_ = np.minimum(i, j), np.maximum(i, j)
        mid = Z.midpoints(Pr, lo_, hi_, Lb)
        n2, L2 = lam_at(mid, lo_, hi_, Pr, ty, lamr, Lb)
        Lbrute = Dd.brute_lambda(np.stack([lo_, hi_], 1), Pr, ty, lamr, Lb, R_CAT)
        check("Λ (A12) = exp012d.brute_lambda on random configurations", np.allclose(L2, Lbrute, atol=1e-12),
              f"max |ΔΛ| {np.abs(L2 - Lbrute).max():.2e}")
    except ImportError as e:
        check("exp012d importable for the brute-force Λ comparison", False, str(e))
    Sg = {"t": np.array(tp.coarse_times()), "pair_near": np.zeros((151, 1)), "pair_far": np.ones((151, 1)),
          "nt_near": np.full((151, 1), 100.0), "nt_far": 928.0 + np.tile([0.0, 1.0, -1.0, 2.0], 38)[:151, None]}
    gr = gradient_stat(Sg, {"scarce": [0]}, tp, 100.0)
    check("gradient (A2.4): one frozen far bond, none near → |z| > 3 but 0.1 bond < 5 → does not fire",
          not gr["fail"] and gr["pass_z"] and gr["fail_uncorrected_literal"] and gr["far_bonds_range"] == [1, 1]
          and abs(gr["gradient_in_bonds"] + 100 / 928.5) < 1e-3,
          f"z {gr['z']:.1f} (uncorrected {gr['z_uncorrected']:.1f}), {gr['gradient_in_bonds']:.3f} bonds")
    rq = np.random.Generator(np.random.PCG64(44))
    Sg2 = {**Sg, "pair_near": rq.poisson(10.0, (151, 1)).astype(float)}
    gr = gradient_stat(Sg2, {"scarce": [0]}, tp, 100.0)
    check("gradient: ~10 near bonds per 100 near atoms vs 1 far per 928 → |z| > 3 and ≈ 9.9 bonds → fires",
          gr["fail"] and gr["pass_bonds"], f"z {gr['z']:.1f}, {gr['gradient_in_bonds']:.2f} bonds")
    Sg3 = {**Sg, "pair_near": rq.poisson(14.0, (151, 1)).astype(float)}
    Sg3["pair_near"][:76] = 0.0
    gr3 = gradient_stat(Sg3, {"scarce": [0]}, tp, 100.0)
    check("gradient: ≥ 5 bonds but a step (first half 0, second half ~14 near bonds) → corrected |z| ≤ 3 → no fire",
          not gr3["fail"] and gr3["pass_bonds"] and abs(gr3["z"]) <= 3 and gr3["neff_floored"],
          f"z {gr3['z']:.2f} (uncorrected {gr3['z_uncorrected']:.1f}), {gr3['gradient_in_bonds']:.2f} bonds")
    check("gradient uses the reference (E0) near count, not the arm's own",
          abs(gradient_stat(Sg2, {"scarce": [0]}, tp, 50.0)["gradient_in_bonds"] - gr["gradient_in_bonds"] / 2) < 1e-9)
    # --- census, coupled, CP, rows
    ser = [{"t": 0.0, "keys": np.arange(4), "far": np.array([1, 1, 1, 0], bool), "n": np.array([0, 1, 2, 5]),
            "lam": np.array([0.0, 3.0, 6.0, 9.0])}]
    c = census_stat(ser)
    check("census: far only; P(Λ ≥ 2κ0) = 1/3; P(Λ = 0) = 1/3", c["n_instances"] == 3 and
          abs(c["P_Lam_ge_2k0"] - 1 / 3) < 1e-12 and abs(c["P_Lam_0"] - 1 / 3) < 1e-12)
    u = {"cf": np.full(15, 2.0), "cb": np.full(15, 1.0), "pf": np.full(15, 1.0), "pb": np.zeros(15),
         "sg": np.full(15, 1.0), "sl": np.zeros(15), "xt": np.full(15, 100.0)}
    c = coupled_stat(u, nboot=500)
    check("coupled: flux = Σcf/Σxt = 0.02, share = 2/4, CI collapses on constant units",
          abs(c["flux"] - 0.02) < 1e-15 and abs(c["coupled_share_of_births"] - 0.5) < 1e-15
          and abs(c["ci95"][0] - 0.02) < 1e-12 and abs(c["ci95"][1] - 0.02) < 1e-12)
    cp = clopper_pearson(3, 12)
    check("Clopper–Pearson 3/12 = [0.0549, 0.5719]; 0/6 upper 0.4593; 6/6 lower 0.5407",
          abs(cp[0] - 0.0549) < 1e-3 and abs(cp[1] - 0.5719) < 1e-3 and abs(clopper_pearson(0, 6)[1] - 0.4593) < 1e-3
          and abs(clopper_pearson(6, 6)[0] - 0.5407) < 1e-3, str(cp))
    st6 = lambda k: {c: i < k for i, c in enumerate(MAIN)}
    no = {c: False for c in MAIN}
    check("row 1 wins over everything", decide_main(False, st6(6), {**no, MAIN[0]: True})["row"] == 1)
    check("row 2: ≥ 3 store and a storing chemistry organises", decide_main(True, st6(3), {**no, MAIN[0]: True})["row"] == 2)
    check("row 3: ≥ 3 store, no organisation", decide_main(True, st6(4), no)["row"] == 3)
    d7 = decide_main(True, st6(3), {**no, MAIN[4]: True})
    check("row 3 + A7 flag: organisation only in a non-storing chemistry", d7["row"] == 3 and "flag_A7" in d7)
    check("row 4: exactly 2 store", decide_main(True, st6(2), {**no, MAIN[0]: True})["row"] == 4)
    check("row 5: ≤ 1 store", decide_main(True, st6(1), no)["row"] == 5 and decide_main(True, st6(0), no)["row"] == 5)
    st12 = lambda k: {c: i < k for i, c in enumerate(MAIN + EXTENSION)}
    no12 = {c: False for c in MAIN + EXTENSION}
    check("extension: ≥ 6 of 12 → row 2/3; ≤ 2 → row 5; 3–5 stays mixed with a CI",
          decide_ext(True, st12(6), {**no12, MAIN[0]: True})["row"] == 2 and decide_ext(True, st12(7), no12)["row"] == 3
          and decide_ext(True, st12(2), no12)["row"] == 5 and decide_ext(True, st12(4), no12)["row"] == "4 (stays mixed)"
          and decide_ext(False, st12(7), no12)["row"] == 1
          and np.allclose(decide_ext(True, st12(3), no12)["storing_fraction_ci95_clopper_pearson"], cp))
    # --- analyse_chem end to end on synthetic run summaries
    cis = {"K": 3, "pairs": [(0, 1), (1, 2)], "scarce": [0, 1], "fractions": [0.2, 0.3, 0.5], "valence": [1, 2, 2]}
    rng = np.random.Generator(np.random.PCG64(77))
    runs = synth_runs(rng, tp, cis, {"D9": 0.10, "E9": 0.02, "D0": 0.03, "E0": 0.02}, noise=0.001)
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("analyse_chem (synthetic): Δ ≈ 0.07, stores; secondary pair Δ ≈ 0, descriptive",
          abs(out["storage"]["delta"] - 0.07) < 0.002 and out["stores"] and abs(out["secondary"][0]["delta"]) < 1e-12
          and out["secondary"][0]["role"].startswith("secondary"), f"{out['storage']['delta']:.4f}")
    check("analyse_chem: n_sc = 1000 (D0 block snapshots); floor = max(0.05 × D0 stock, 10/1000); Δ ≈ 70 bonds; "
          "stocks in bonds; null mode None when storing",
          abs(out["storage"]["far_scarce_atoms_D0_mean"] - 1000) < 1e-9
          and abs(out["storage"]["floor"] - max(0.05 * out["storage"]["base_D0"], 0.01)) < 1e-12
          and abs(out["storage"]["delta_in_bonds"] - 70) < 2 and abs(out["storage"]["far_pair_bonds_mean"]["D9"] - 100) < 1
          and out["null_mode"] is None, f"{out['storage']['delta_in_bonds']:.1f} bonds")
    check("analyse_chem: no organisation effect on null synthetic data; E gradient ok (zero variance → untestable)",
          not out["organises"] and not out["gradient_E"]["E9"]["fail"]
          and "gradient_E9" in out["zero_variance"], str(out["organisation"]["effect_metrics"]))
    want_k = {"storage", "O1", "O2", "O3", "gradient_E9", "gradient_E0"}
    check("F2: ar1 flags for every decision z (storage, O1–O3, both E gradients) with z and z_uncorrected",
          set(out["ar1_flags"]) == want_k and all({"rho_clipped", "neff_floored", "z", "z_uncorrected"} <= set(v)
                                                    for v in out["ar1_flags"].values()))
    sm = chem_summary(out)
    check("summary: corrected and uncorrected z side by side, null mode, flags, bonds",
          {"z", "z_uncorrected", "null_mode", "rho_clipped", "neff_floored", "delta_in_bonds", "floor_in_bonds"} <= set(sm)
          and all("z_uncorrected" in v for v in sm["org"].values()))
    trend = {"D9": lambda t: 0.04 * (t - 1500.0) / 1500.0}
    runs = synth_runs(rng, tp, cis, {"D9": 0.10, "E9": 0.02, "D0": 0.03, "E0": 0.02}, noise=0.0005, trend=trend)
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("F2: a linear trend in the D9 stock (ρ̂ ≈ 0.8) → storage z flagged neff_floored (and n_eff = 2)",
          "storage" in out["neff_floored"] and out["storage"]["n_eff"] == 2.0
          and out["ar1_flags"]["storage"]["neff_floored"],
          f"ρ̂ raw {out['storage']['rho_hat_raw']:.3f} z {out['storage']['z']:.1f} vs {out['storage']['z_uncorrected']:.1f}"
          f"; clipped {out['rho_clipped']}")
    runs = synth_runs(rng, tp, cis, {"D9": 0.03, "E9": 0.02, "D0": 0.03, "E0": 0.02}, noise=0.001,
                      o_shift={"D9": 0.05})
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("analyse_chem: O1 shift of 5% in D9 → O1 and O3 effects, no storage; null mode unknown without a histogram",
          "O1" in out["organisation"]["effect_metrics"] and "O3" in out["organisation"]["effect_metrics"]
          and not out["stores"] and out["null_mode"] == "unknown_no_histogram", str(out["organisation"]["effect_metrics"]))
    check("F4 null modes: storing → None; 0 far coupled Forms → i; Forms > 0, < 10 bonds → ii; ≥ 10 bonds → iii",
          null_mode(True, 0, 0.0) is None and null_mode(False, 0, 50.0) == "i_no_mechanism"
          and null_mode(False, 3, 9.9) == "ii_sparse" and null_mode(False, 3, 10.0) == "iii_undetected"
          and null_mode(False, None, 10.0) == "unknown_no_histogram")
    runs = synth_runs(rng, tp, cis, {"D9": 0.005, "E9": 0.0, "D0": 0.0, "E0": 0.0}, noise=0.0)
    runs["D9"]["hist"] = {"far_cf_total": [4, 0], "units": [u, u],
                          "exc": {z_: np.zeros(cis["K"]) for z_ in ("core_late", "far_late", "core_all", "far_all")}}
    out = analyse_chem(MAIN[0], cis, runs, tp, 3.5, 3.8)
    check("F4 end to end: 5 frozen far bonds in D9, 4 far coupled Forms → not stores, null mode ii_sparse",
          not out["stores"] and out["null_mode"] == "ii_sparse"
          and abs(out["null_mode_inputs"]["far_primary_bonds_D9_mean"] - 5.0) < 1e-9, str(out["null_mode"]))
    # --- S(100) via exp-012e on a synthetic stationary stock
    rows = []
    for sd in (1, 2):
        sr = Z.synth_series(np.random.Generator(np.random.PCG64(100 + sd)), tp, 300, 1 / 430.0,
                            start_keys=sd * 10 ** 7)
        rows += Z.survival_windows(sr, tp)
    st = Z.s_stat(rows, seed=BOOT_SEED, nboot=2000)
    want = math.exp(-100 / 430.0)
    check("S(100) synthetic exponential (exp-012e estimator, 10 τ continuity)", abs(st["S"] - want) < 0.03,
          f"S {st['S']:.3f} vs {want:.3f}")
    # --- ledger closure on a synthetic state pair
    tmpd = pathlib.Path(tempfile.mkdtemp())
    for name, bonds_, e_ in (("a", [[1, -1, -1, -1], [0, -1, -1, -1], [-1] * 4], [0, 0, 0]),
                             ("b", [[-1] * 4, [2, -1, -1, -1], [1, -1, -1, -1]], [1, 0, 0])):
        (tmpd / name).mkdir()
        np.array([0, 1, 2], "<i4").tofile(tmpd / name / "types.i32")
        np.array(bonds_, "<i4").tofile(tmpd / name / "bonds.i32")
        np.array(e_, "i1").tofile(tmpd / name / "e.i8")
    Bh = [[0, 2.5, 0], [2.5, 0, -1.25], [0, -1.25, 0]]
    dn = Y.nominal_energy(tmpd / "b", Bh, [4.25, 5, 6]) - Y.nominal_energy(tmpd / "a", Bh, [4.25, 5, 6])
    shutil.rmtree(tmpd)
    check("nominal energy: Δ(Σ B + Σ e E*) hand case = −1.25 + 4.25 − 2.5 = 0.5", abs(dn - 0.5) < 1e-15, f"{dn}")
    check("pilot stop rule needs zero in both pilot chemistries (logic)", (lambda z: len(z) == len(PILOT))(list(PILOT))
          and not (lambda z: len(z) == len(PILOT))([PILOT[0]]))
    # --- exports (if built)
    for c in all_chems():
        for arm in ARMS:
            errs = check_export(arm, c)
            if errs is None:
                continue
            check(f"export {arm}-c{c}: byte copies, E*, χ, ΔG = lock_table / 0, flags, overrides", not errs,
                  "; ".join(errs))
        if all((export_dir(a, c) / "meta.json").exists() for a in ARMS):
            same = len({sha(export_dir(a, c) / "pos.f64") for a in ("D9", "D0")}) == 1 and \
                len({sha(export_dir(a, c) / "pos.f64") for a in ("E9", "E0")}) == 1
            check(f"exports c{c}: D9/D0 and E9/E0 share their start state", same)
    n_fail = sum(1 for _, ok, _ in res if not ok)
    print(f"selftest: {len(res) - n_fail}/{len(res)} passed in {time.time() - t0:.1f}s")
    return n_fail == 0


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("screen")
    p = sub.add_parser("build")
    p.add_argument("--force", action="store_true")
    sub.add_parser("selftest")
    sub.add_parser("smoke")
    p = sub.add_parser("run")
    p.add_argument("--set", required=True, choices=tuple(SETS))
    p.add_argument("--jobs", type=int, default=4)
    sub.add_parser("status")
    p = sub.add_parser("analyze")
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--out")
    p.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.cmd == "screen":
        d = cmd_screen()
        sys.exit(0 if d["matches_README"] else 1)
    elif a.cmd == "build":
        sys.exit(0 if cmd_build(a.force) else 1)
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
            cmd_analyze_pilot(a.out, jobs=a.jobs)
        else:
            cmd_analyze(a.out, jobs=a.jobs)


if __name__ == "__main__":
    main()
