"""Fixtures for the engine's ADR-0023 kinetic-lock tests (spec v0.4-draft, §3.7 / §6.3).

    oracle/.venv/bin/python engine/tools/make_lock_fixture.py --out engine/testdata [--only k_cmp]

Every fixture is an oracle Simulation with the kinetic-lock law on, exported by ark_export.export_meta
(meta.json carries law_kinetic_lock, kinetic_lock_arm, chi and the oracle's own ΔG table).

Rate motifs (Track A, designed; the oracle's M8 tests in oracle/tests/test_kinetic_lock.py, frozen
positions, no vents, T = T0 = 1). M copies of a motif on a square grid of spacing 7 (copies never
interact), offset by half a spacing so every coordinate is in [0, L):
  k_break_bare   M = 400 X–A pairs at r = r0 = 1, bonded (B = −1, ε = 0: ΔE_Break = +1), fully locked
                 (χ = ±0.5: ΔG = G1 = 3), G0 = 1: G‡ = 4. Break hazard per bonded pair per sweep
                 p_att·e^{−(1 + G‡)}, Form hazard per unbonded pair p_att·e^{−G‡} (p_att = 0.1).
  k_break_crowd  M = 200, the same pair plus two catalysts (λ = 2.5 each, Λ = 5 > κ0 = 3) at (0.5, ±1.6),
                 within r_cat of the midpoint, beyond r_react of X and A; G0 = 3: arm A G‡ = 1, arm F G‡ = 3.
                 Exported with arm A; the engine test also runs it with arm F.
  k_swap_locked  M = 300 lines a (type 0) – b (type 1) – c (type 2) at spacing 1, a–b bonded, valence 1,
                 B_ab = B_bc = −1, ε = 0 (ΔE = 0), no catalysts, p_att = 0.2, G0 = 2, G0s = 1, G1 = 3, χ =
                 (0.5, −0.5, 2.5): the a–b pair is locked (ΔG = 3), b–c is not. Swap hazard both ways
                 p_att·¼·e^{−(G0s + max(ΔG_ab, ΔG_bc))}.
  k_swap_crowd   M = 300, the same line (a–b locked, ΔG = 3) plus two catalysts (type 3, λ_3(0,1) = λ_3(1,2) =
                 2.5) at (1, ±1.7): within r_cat of both midpoints, beyond r_react of a, b and c, so
                 Λab = Λbc = 5 > κ0 = 3; G0 = G0s = 3: arm A G‡ = max(0, 3 + 3 − 5) = 1, arm F G‡ = 3 + 3 − 3 = 3.
                 Exported with arm A; the engine test also runs it with arm F.

Statistical comparison (engine port test (e)):
  k_cmp          Track B chemistry seed 6 (K = 4; pair (2, 3) has B = −3.75 and is the most locked, ΔG = G1),
                 N = 1000, T0 = 1 with one hot vent (centre, R = 10, T = 4), excitation law on (spec
                 constants) and the kinetic lock on with G1 = 3 (override, so locked pairs still react
                 within the window), arm A. State from PRE oracle steps with both laws on.
                 kref.json: for each configuration (arm A, G1 = 3), (arm F, G1 = 3) and (arm A, G1 = 0,
                 the v0.3 twin, a power check), the oracle (sequential order) runs SEEDS run seeds × STEPS
                 steps from this state and records per seed the mean bond count of every type pair and the
                 mean excited count per type (sampled every EVERY steps), the window's §6.2 and §6.7
                 totals, and the Form / Break counts of every type pair. Λ ≤ κ0 almost everywhere in this
                 chemistry, so arms A and F coincide here (a check in itself).
  k_cmp_crowd    The same protocol on a Track A (designed) chemistry where the arms differ: X (type 0, 30%),
                 A (type 1, 30%), C (type 2, 40%, a catalyst with λ_C(X, A) = κ0 = 3), X–A exergonic
                 (B = −2) and fully locked (χ = ±0.5, ΔG = G1 = 3), excitation on (E* = 4, 3, 5). About two
                 catalysts sit within r_cat of a midpoint, so Λ > κ0 is common: arm A lowers the X–A barrier
                 below G0, arm F does not.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ark_export as ax  # noqa: E402
from ark_oracle.config import RunConfig  # noqa: E402
from ark_oracle.simulation import Simulation  # noqa: E402

SPACING = 7.0
CMP_CHEM = 6
CMP_G1 = 3.0
CMP_N = 1000
CMP_PRE = 3000
SEEDS = list(range(1, 13))
STEPS = 3000
EVERY = 100
CONFIGS = [("A", CMP_G1), ("F", CMP_G1), ("A", 0.0)]
_LAM = np.zeros((3, 3, 3))
_LAM[2, 0, 1] = _LAM[2, 1, 0] = 3.0
_LAM[2, 1, 1] = 1.5
_LAM[2, 0, 0] = 0.5
CROWD_CHEM = {"designed": {"valence": [1, 2, 1], "fractions": [0.3, 0.3, 0.4],
                           "eps": [[0.2, 0.1, 0.0], [0.1, 0.3, 0.0], [0.0, 0.0, 0.0]],
                           "B": [[0.5, -2.0, 1.0], [-2.0, -1.0, 1.0], [1.0, 1.0, 0.0]],
                           "lam": _LAM.tolist(), "Estar": [4.0, 3.0, 5.0], "chi": [0.5, -0.5, 2.0],
                           "label": "ADR-0023 engine k_cmp_crowd (X, A, catalyst C)"}}


def replicas(local_pos, local_types, M, spacing=SPACING):
    """M translated copies of a motif (type-block order, as oracle tests/_replicas), offset by spacing/2.
    Returns positions, L and g[r, k] = global index of local atom k of copy r."""
    side = int(math.ceil(math.sqrt(M)))
    K = max(local_types) + 1
    n_t = [local_types.count(t) for t in range(K)]
    off = np.concatenate([[0], np.cumsum([M * n for n in n_t])])
    g = np.zeros((M, len(local_types)), dtype=np.int64)
    pos = np.zeros((M * len(local_types), 2))
    for r in range(M):
        ox, oy = (r % side) * spacing + 0.5 * spacing, (r // side) * spacing + 0.5 * spacing
        rank = [0] * K
        for k, (p, t) in enumerate(zip(local_pos, local_types)):
            gi = off[t] + r * n_t[t] + rank[t]
            rank[t] += 1
            g[r, k] = gi
            pos[gi] = (p[0] + ox, p[1] + oy)
    return pos, side * spacing, g


def write_export(out: pathlib.Path, sim: Simulation, chem_seed: int, vents, extra: dict):
    out.mkdir(parents=True, exist_ok=True)
    ax.write_bin(out / "pos.f64", sim.pos, "<f8")
    ax.write_bin(out / "types.i32", sim.types, "<i4")
    ax.write_bin(out / "bonds.i32", sim.bonds, "<i4")
    ax.write_excited(out, sim)
    meta = ax.export_meta(sim, chem_seed, vents, extra)
    ax.write_meta(out / "meta.json", meta)
    return meta


def motif(out: pathlib.Path, local_pos, local_types, M, chem_kw, bonded_pairs, arm="A", **phys):
    pos, L, g = replicas(local_pos, local_types, M)
    assert float(np.float32(L)) == L
    K = max(local_types) + 1
    counts = [M * local_types.count(t) for t in range(K)]
    chem = {"designed": dict(chem_kw, counts=counts, label=f"ADR-0023 engine rate motif {out.name}")}
    cfg = RunConfig(N=len(pos), L=L, run_seed=1, chemistry=chem, vents=[], physics_overrides=phys,
                    law_kinetic_lock=True, kinetic_lock_arm=arm)
    sim = Simulation(cfg)
    sim.pos[:] = ax.to_f32_positions(pos, L)
    for (ka, kb) in bonded_pairs:
        for i, j in zip(g[:, ka], g[:, kb]):
            for a, b in ((i, j), (j, i)):
                row = sorted([x for x in sim.bonds[a] if x >= 0] + [int(b)])
                sim.bonds[a, :len(row)] = row
    sim._refresh()
    sim.U0 = sim.recompute_U()
    meta = write_export(out, sim, 0, [], {"density": len(pos) / L ** 2, "pre_steps": 0, "has_forces": False,
                                          "traj": [], "motif_M": M, "motif_index": g.tolist()})
    print(f"wrote {out}: N={sim.N} L={L} K={K} dG={np.round(sim.dG, 4).tolist()} "
          f"bonds={int((sim.bonds >= 0).sum() // 2)} spec={meta['spec_version']}", flush=True)


def build_motifs(root: pathlib.Path, only):
    if "k_break_bare" in only:
        B = [[0.0, -1.0], [-1.0, 0.0]]
        motif(root / "k_break_bare", [[0.0, 0.0], [1.0, 0.0]], [0, 1], 400,
              dict(valence=[1, 1], eps=np.zeros((2, 2)).tolist(), B=B, lam=np.zeros((2, 2, 2)).tolist(),
                   chi=[0.5, -0.5]), [(0, 1)], G0=1.0, G1=3.0)
    if "k_break_crowd" in only:
        lam = np.zeros((3, 3, 3))
        lam[2, 0, 1] = lam[2, 1, 0] = 2.5
        B = np.zeros((3, 3))
        B[0, 1] = B[1, 0] = -1.0
        motif(root / "k_break_crowd", [[0.0, 0.0], [1.0, 0.0], [0.5, 1.6], [0.5, -1.6]], [0, 1, 2, 2], 200,
              dict(valence=[1, 1, 1], eps=np.zeros((3, 3)).tolist(), B=B.tolist(), lam=lam.tolist(),
                   chi=[0.5, -0.5, 2.0]), [(0, 1)], G0=3.0, G1=3.0)
    if "k_swap_locked" in only:
        B = np.zeros((3, 3))
        B[0, 1] = B[1, 0] = B[1, 2] = B[2, 1] = -1.0
        motif(root / "k_swap_locked", [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], [0, 1, 2], 300,
              dict(valence=[1, 1, 1], eps=np.zeros((3, 3)).tolist(), B=B.tolist(),
                   lam=np.zeros((3, 3, 3)).tolist(), chi=[0.5, -0.5, 2.5]), [(0, 1)],
              p_att=0.2, G0=2.0, G0s=1.0, G1=3.0)
    if "k_swap_crowd" in only:
        B = np.zeros((4, 4))
        B[0, 1] = B[1, 0] = B[1, 2] = B[2, 1] = -1.0
        lam = np.zeros((4, 4, 4))
        lam[3, 0, 1] = lam[3, 1, 0] = lam[3, 1, 2] = lam[3, 2, 1] = 2.5
        motif(root / "k_swap_crowd", [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [1.0, 1.7], [1.0, -1.7]], [0, 1, 2, 3, 3],
              300, dict(valence=[1, 1, 1, 1], eps=np.zeros((4, 4)).tolist(), B=B.tolist(), lam=lam.tolist(),
                        chi=[0.5, -0.5, 2.5, 2.0]), [(0, 1)], p_att=0.2, G0=3.0, G0s=3.0, G1=3.0)


def pair_bonds(sim) -> np.ndarray:
    """Bond count per unordered type pair, [K, K] with entries at (lo, hi)."""
    K = sim.chem.K
    out = np.zeros((K, K), dtype=np.int64)
    i, q = np.nonzero(sim.bonds >= 0)
    j = sim.bonds[i, q]
    keep = i < j
    ti, tj = sim.types[i[keep]], sim.types[j[keep]]
    np.add.at(out, (np.minimum(ti, tj), np.maximum(ti, tj)), 1)
    return out


def build_cmp(root: pathlib.Path, name="k_cmp", chemistry=None, threads=4):
    import numba
    numba.set_num_threads(threads)
    out = root / name
    L = ax.f32_box(CMP_N, 0.4)
    vents = [{"x": L / 2, "y": L / 2, "R": 10.0, "T": 4.0}]
    cfg = ax.make_config(CMP_N, L, CMP_CHEM, 1, vents, chemistry=chemistry, overrides={"G1": CMP_G1},
                         law_excitation=True, law_kinetic_lock=True, kinetic_lock_arm="A")
    sim = Simulation(cfg)
    t0 = time.time()
    sim.advance(CMP_PRE)
    sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
    sim._refresh()
    sim.U0 = sim.recompute_U()
    meta = write_export(out, sim, CMP_CHEM if chemistry is None else 0, vents, {"density": 0.4, "pre_steps": CMP_PRE, "has_forces": False,
                                                    "traj": [], "u_total_oracle": sim.recompute_U()})
    print(f"wrote {out}: N={sim.N} L={L} K={sim.chem.K} dG={np.round(sim.dG, 3).tolist()} "
          f"bonds={int((sim.bonds >= 0).sum() // 2)} excited={int(sim.e.sum())} spec={meta['spec_version']} "
          f"({time.time() - t0:.1f}s)", flush=True)
    K = sim.chem.K
    configs = []
    for arm, G1 in CONFIGS:
        runs = []
        for seed in SEEDS:
            t0 = time.time()
            s = ax.sim_from_export(out, p_att=None, run_seed=seed, kinetic_lock_arm=arm,
                                   overrides=None if G1 == CMP_G1 else {"G1": G1})
            assert s.law_lock and s.lock_arm == arm and s.phys.G1 == G1
            x0, r0 = s.xtotals.copy(), s.totals.copy()
            f0, b0 = s.form_cnt.sum(axis=2).copy(), s.break_cnt.sum(axis=2).copy()
            exc, pb = [], []
            for _ in range(STEPS // EVERY):
                s.advance(EVERY)
                exc.append(np.bincount(s.types[s.e != 0], minlength=K).tolist())
                pb.append(pair_bonds(s))
            led = abs(s.recompute_U() - (s.U0 + s.Q.sum() + s.R[0]))
            runs.append({"seed": seed, "excited_mean": np.mean(exc, axis=0).tolist(),
                         "pair_bonds_mean": np.mean(pb, axis=0).tolist(),
                         "form_pairs": (s.form_cnt.sum(axis=2) - f0).tolist(),
                         "break_pairs": (s.break_cnt.sum(axis=2) - b0).tolist(),
                         "xtotals": (s.xtotals - x0).tolist(), "totals": (s.totals - r0).tolist(),
                         "ledger_abs_err": float(led)})
            iu = np.unravel_index(np.argmax(np.triu(s.dG + 1e-9)), s.dG.shape)
            print(f"  oracle {name} arm {arm} G1 {G1} seed {seed}: totals {runs[-1]['totals'][1:4]} "
                  f"most-locked pair {tuple(int(x) for x in iu)} bonds {np.mean(pb, axis=0)[iu]:.1f} "
                  f"({time.time() - t0:.1f}s)", flush=True)
        configs.append({"arm": arm, "G1": G1, "runs": runs})
    ref = {"steps": STEPS, "every": EVERY, "seeds": SEEDS, "K": K, "dG": np.asarray(sim.dG).tolist(),
           "xtotals_names": ["attempts", "flip_prop", "coupled_prop", "invalid", "reject", "flip_up", "flip_down",
                             "xform", "xbreak"],
           "totals_names": ["attempts", "form", "break", "swap", "pair_prop", "swap_prop", "invalid", "reject"],
           "note": "oracle (sequential §6.2 / §6.7 order), run seeds overridden as in ark-engine --run-seed; "
                   "means over samples taken after every EVERY steps; form/break_pairs [lo][hi] summed over r bins",
           "configs": configs}
    (out / "kref.json").write_text(json.dumps(ref, indent=1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="k_break_bare,k_break_crowd,k_swap_locked,k_swap_crowd,k_cmp,k_cmp_crowd")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args(argv)
    root = pathlib.Path(a.out)
    only = a.only.split(",")
    build_motifs(root, only)
    if "k_cmp" in only:
        build_cmp(root, "k_cmp", None, a.threads)
    if "k_cmp_crowd" in only:
        build_cmp(root, "k_cmp_crowd", CROWD_CHEM, a.threads)


if __name__ == "__main__":
    sys.exit(main())
