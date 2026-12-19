"""Fixtures for the GPU detailed-balance test (validation (a) and (c), engine phase 2).

The oracle's test (oracle/tests/test_detailed_balance.py) freezes 5 atoms (4 of type 0
with valence 2, one of type 1 with valence 1; designed Track A traits so that ε, B and
catalysis λ are all non-trivial) and checks that reaction sweeps alone sample bond
states with Boltzmann weights exp(−E(S)/T).

Here the same cluster is tiled M×M times with spacing 4 in a box of side 4M. Clusters
do not interact (gaps ≥ 2.85 > r_c, r_cat), so each is an independent copy of the
oracle's system. With the engine's reaction grid (side 4 for L = 24) every cluster
straddles a cell corner, so its atoms lie in four different colour classes: the test
exercises proposals, Swaps and catalysis across colour boundaries.

    oracle/.venv/bin/python engine/tools/make_db_fixture.py --out engine/testdata

writes db_t1 (T = 1) and db_t25 (T = 2.5 everywhere via one large vent), each an
ark-export-v1 directory plus boltzmann.json: per cluster, the exact distribution over
valence-respecting bond sets, computed in float64 with the oracle's u_b / u_nb from the
(f32-exact) exported positions. Also db1_t1: the oracle's single cluster in L = 12.

p_att = 0.2, the §6.2 maximum (spec v0.2.3, ADR-0015; the engine refuses more, as the
oracle does). The tests take one sample every 5 sweeps, like the oracle's test.
"""
from __future__ import annotations

import argparse
import itertools
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ark_export as ax  # noqa: E402
from ark_oracle.config import RunConfig  # noqa: E402
from ark_oracle.energy import u_b, u_nb  # noqa: E402
from ark_oracle.simulation import Simulation  # noqa: E402

POS = [[3.0, 3.0], [4.0, 3.0], [4.1, 4.05], [2.95, 4.0], [3.55, 3.6]]   # oracle test cluster
CHEM_TRAITS = {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [0.8, 0.8]}
PHYS = {"p_att": 0.2, "G0": 1.5, "G0s": 1.0}   # p_att = 0.2: the §6.2 maximum (v0.2.3)


def build(M: int, L: float, Tv: float):
    chem = {"designed": {"valence": [2, 1], "counts": [4 * M * M, M * M], "traits": CHEM_TRAITS,
                         "label": "detailed-balance test (tiled)"}}
    vents = [] if Tv == 1.0 else [{"x": L / 2, "y": L / 2, "R": 50.0, "T": Tv}]
    cfg = RunConfig(N=5 * M * M, L=L, run_seed=1, chemistry=chem, vents=vents, physics_overrides=dict(PHYS))
    sim = Simulation(cfg)
    pos = np.zeros((5 * M * M, 2))
    clusters = []
    for cy in range(M):
        for cx in range(M):
            c = cy * M + cx
            off = np.array([4.0 * cx, 4.0 * cy])
            ids = [4 * c + q for q in range(4)] + [4 * M * M + c]
            for q, i in enumerate(ids):
                pos[i] = np.asarray(POS[q]) + off
            clusters.append(ids)
    pos = pos - L * np.floor(pos / L)
    sim.pos[:] = ax.to_f32_positions(pos, L)
    sim.bonds[:] = -1
    sim._refresh()
    sim.U0 = sim.recompute_U()
    return sim, cfg, chem, vents, clusters


def exact(sim, ids, T):
    """Boltzmann weights over every valence-respecting bond set of one cluster
    (oracle test _exact, restricted to the cluster's atoms)."""
    L = sim.L
    pairs = []
    for i, j in itertools.combinations(ids, 2):
        d = sim.pos[i] - sim.pos[j]
        d -= L * np.rint(d / L)
        r = float(np.hypot(*d))
        if r < sim.phys.r_react:
            pairs.append((i, j, r))
    P = sim.P
    out = []
    Z = 0.0
    for mask in range(1 << len(pairs)):
        deg = {i: 0 for i in ids}
        E = 0.0
        for k, (i, j, r) in enumerate(pairs):
            ti, tj = sim.types[i], sim.types[j]
            if mask >> k & 1:
                deg[i] += 1
                deg[j] += 1
                E += u_b(r, sim.Btab[ti, tj], P[2], P[3])[0]
            else:
                E += u_nb(r, sim.eps[ti, tj], P[0], P[1], P[13])[0]
        if all(deg[i] <= sim.valence[sim.types[i]] for i in ids):
            w = float(np.exp(-E / T))
            out.append({"bonds": [[int(i), int(j)] for k, (i, j, r) in enumerate(pairs) if mask >> k & 1], "w": w})
            Z += w
    for s in out:
        s["p"] = s.pop("w") / Z
    return out


def write(out: pathlib.Path, M: int, L: float, Tv: float):
    sim, cfg, chem, vents, clusters = build(M, L, Tv)
    out.mkdir(parents=True, exist_ok=True)
    ax.write_bin(out / "pos.f64", sim.pos, "<f8")
    ax.write_bin(out / "types.i32", sim.types, "<i4")
    ax.write_bin(out / "bonds.i32", sim.bonds, "<i4")
    meta = ax.export_meta(sim, 0, vents, {"density": sim.N / L ** 2, "pre_steps": 0, "has_forces": False,
                                          "traj": [], "physics_overrides": dict(PHYS)})
    meta["chemistry_cfg"] = chem
    meta["lam"] = sim.lam.tolist()
    ax.write_meta(out / "meta.json", meta)
    assert sim.lam.max() > 0
    ref = {"T": Tv, "clusters": [{"atoms": ids, "states": exact(sim, ids, Tv)} for ids in clusters]}
    (out / "boltzmann.json").write_text(json.dumps(ref))
    print(f"wrote {out}: N={sim.N} L={L} T={Tv}, {len(clusters)} clusters, "
          f"{len(ref['clusters'][0]['states'])} states each")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    root = pathlib.Path(a.out)
    write(root / "db_t1", 6, 24.0, 1.0)
    write(root / "db_t25", 6, 24.0, 2.5)
    write(root / "db1_t1", 1, 12.0, 1.0)


if __name__ == "__main__":
    sys.exit(main())
