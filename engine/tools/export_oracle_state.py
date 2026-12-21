"""Export an oracle chemistry + state for the GPU engine (phase 1, motion only).

    oracle/.venv/bin/python engine/tools/export_oracle_state.py \
        --N 4000 --chem-seed 1 --run-seed 1 --pre-steps 3000 \
        --out engine/testdata/n4000 [--vent c,c,12,3] [--traj 1,10,100] [--threads 4]

Steps:
  1. Build the oracle Simulation (chemistry from seed, §3.5; initial lattice).
     L is sqrt(N/density) rounded to f32 so both codes use the same box.
  2. Optionally run --pre-steps full oracle steps (motion + reactions) to obtain a
     bonded state; those bonds are then frozen for the engine (phase 1).
  3. Round positions to f32 (exactly representable values), recompute the oracle
     forces/energies there, and write the export (format in ark_export.py).
  4. Optionally (--traj) continue the oracle with p_att = 0 and save positions after
     the listed numbers of steps, for short-trajectory comparison.
  5. Write Philox vectors (philox.json) for the engine's bit-exactness test.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ark_export as ax  # noqa: E402
from ark_oracle.rng import Purpose, derive_key, normals2, philox_py, u24, u53  # noqa: E402
from ark_oracle.simulation import Simulation  # noqa: E402


def philox_vectors(move_key, step):
    seeds = [0, 1, 12345, (5 << 32) | 77, 2 ** 64 - 1]
    ctrs = [(0, 0, 0), (1, 2, 3), (0xFFFFFFFF, 7, 1), (123456, 999999, 0), (step, 17, 0)]
    out = {"kat": [], "normals": []}
    for s in seeds:
        for p in Purpose:
            k = derive_key(s, int(p))
            for c in ctrs:
                w = philox_py([c[0], c[1], c[2], 0], k)
                out["kat"].append({"seed": str(s), "purpose": int(p), "key": list(k), "ctr": list(c), "words": w,
                                   "u24": [float(u24(np.uint64(x))) for x in w],
                                   "u53": [float(u53(np.uint64(w[0]), np.uint64(w[1]))),
                                           float(u53(np.uint64(w[2]), np.uint64(w[3])))]})
    k0, k1 = move_key
    for st in (step, step + 1, 0, 0xFFFFFFFE):
        for i in list(range(8)) + [1000, 65535, 1 << 20]:
            z = normals2(np.uint64(k0), np.uint64(k1), np.uint64(st), np.uint64(i), np.uint64(0))
            out["normals"].append({"key": [int(k0), int(k1)], "ctr": [int(st), int(i), 0],
                                   "z": [float(z[0]), float(z[1])]})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--density", type=float, default=0.4)
    ap.add_argument("--chem-seed", type=int, default=1)
    ap.add_argument("--run-seed", type=int, default=1)
    ap.add_argument("--pre-steps", type=int, default=0, help="oracle steps with reactions before export")
    ap.add_argument("--vent", action="append", default=[], help="x,y,R,T (x or y = 'c' for box centre)")
    ap.add_argument("--integrator", default="lm", choices=["lm", "euler"])
    ap.add_argument("--traj", default="", help="comma list of step counts for p_att=0 oracle trajectories")
    ap.add_argument("--no-forces", action="store_true", help="skip oracle forces (large N)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--law-excitation", action="store_true",
                    help="ADR-0022 excitation law on (PROPOSED, spec v0.3-draft); pre-steps run with it")
    ap.add_argument("--law-kinetic-lock", action="store_true",
                    help="ADR-0023 kinetic-lock law on (PROPOSED, spec v0.4-draft); pre-steps run with it")
    ap.add_argument("--kinetic-lock-arm", choices=["A", "F"], default="A",
                    help="ADR-0023 §6.3 arm: A = Λ sum (default), F = each Λ capped at κ0")
    ap.add_argument("--law-light", action="store_true",
                    help="ADR-0024 light law on (PROPOSED, spec v0.5-draft; needs --law-excitation); pre-steps run with it")
    ap.add_argument("--override", action="append", default=[],
                    help="physics override key=value (tests and designed runs only; recorded), e.g. G_x=4")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    import numba
    numba.set_num_threads(a.threads)
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    L = ax.f32_box(a.N, a.density)
    vents = [ax.parse_vent(v, L) for v in a.vent]
    over = {k: float(v) for k, v in (o.split("=", 1) for o in a.override)}
    cfg = ax.make_config(a.N, L, a.chem_seed, a.run_seed, vents, integrator=a.integrator, overrides=over,
                         law_excitation=a.law_excitation, law_kinetic_lock=a.law_kinetic_lock,
                         kinetic_lock_arm=a.kinetic_lock_arm, law_light=a.law_light)
    t0 = time.time()
    sim = Simulation(cfg)
    print(f"oracle init N={sim.N} L={L} K={sim.chem.K} ({time.time() - t0:.1f}s)", flush=True)
    if a.pre_steps:
        t0 = time.time()
        sim.advance(a.pre_steps)
        print(f"pre-steps {a.pre_steps} with reactions: {int((sim.bonds >= 0).sum() // 2)} bonds "
              f"({time.time() - t0:.1f}s)", flush=True)
    sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
    extra = {"density": a.density, "pre_steps": a.pre_steps, "has_forces": not a.no_forces, "traj": []}
    if not a.no_forces:
        sim._refresh()
        extra["u_total"] = sim.recompute_U()
        extra["u_sum_e"] = float(sim.E.sum())
        ax.write_bin(out / "forces.f64", sim.F, "<f8")
        ax.write_bin(out / "energies.f64", sim.E, "<f8")
    ax.write_bin(out / "pos.f64", sim.pos, "<f8")
    ax.write_bin(out / "types.i32", sim.types, "<i4")
    ax.write_bin(out / "bonds.i32", sim.bonds, "<i4")
    ax.write_excited(out, sim)
    meta = ax.export_meta(sim, a.chem_seed, vents, extra)
    ax.write_meta(out / "meta.json", meta)
    (out / "philox.json").write_text(json.dumps(philox_vectors(meta["move_key"], meta["step"])))

    if a.traj:
        steps = sorted(int(s) for s in a.traj.split(","))
        s2 = ax.sim_from_export(out, p_att=0.0)
        done = 0
        recs = []
        for n in steps:
            s2.advance(n - done)
            done = n
            ax.write_bin(out / f"traj_{n}.f64", s2.pos, "<f8")
            recs.append({"steps": n, "U": s2.recompute_U(), "Q": s2.Q.tolist(), "R": float(s2.R[0]),
                         "S": float(s2.S[0]), "U0": s2.U0})
        meta["traj"] = recs
        ax.write_meta(out / "meta.json", meta)
    print(f"wrote {out}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
