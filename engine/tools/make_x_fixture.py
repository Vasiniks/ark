"""Fixtures for the engine's ADR-0022 excitation-law tests (spec v0.3-draft, §6.7).

    oracle/.venv/bin/python engine/tools/make_x_fixture.py --out engine/testdata

All three use the Track B chemistry seed 3 (K = 5, E*_t from the oracle's §3.6 CHEM group-4 draw,
3.1 to 5.1 kT0) with the law on and spec constants (G_x = 8, p_x = k_att·Δt = 0.1). Each state
comes from oracle pre-steps with the law on (motion, §6.2 reactions and §6.7 channel), so it has
bonds and a mixed excited state:

  x_dead   N = 4000, uniform T = 2.5 (one vent of radius 200 covers the box; a dead universe:
           no gradient). The excited fraction of type t must be 1/(1 + e^{E*_t/T}).
  x_decay  N = 4000, uniform T = T0 = 1 (no vents), and every atom excited (e = 1) at export:
           the flip-down rate per excited atom is k_att·½·e^{−G_x}.
  x_cmp    N = 1000, T0 = 1 with one hot vent (centre, R = 10, T = 4). The oracle (sequential §6.2
           and §6.7 order) runs SEEDS run seeds × STEPS steps from this state; xref.json holds,
           per seed, the mean excited count per type (sampled every EVERY steps) and the window's
           §6.7 and §6.2 event counts. The engine (coloured scheme) must agree statistically.
           With --only x_cmp_light (ADR-0024, spec v0.5-draft) the same reference is made from the same
           x_cmp state with the light law on (T_L = 3, the §9 default) and written to x_cmp/lref.json
           (plus each seed's light line Q_L); the state files are not rewritten.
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
from ark_oracle.simulation import Simulation  # noqa: E402

CHEM = 3
SEEDS = list(range(1, 13))
STEPS = 3000
EVERY = 100


def build(out: pathlib.Path, N: int, vents, pre: int, all_excited=False, threads=4):
    import numba
    numba.set_num_threads(threads)
    L = ax.f32_box(N, 0.4)
    vents = [dict(v, x=L / 2 if v["x"] == "c" else v["x"], y=L / 2 if v["y"] == "c" else v["y"]) for v in vents]
    cfg = ax.make_config(N, L, CHEM, 1, vents, law_excitation=True)
    sim = Simulation(cfg)
    t0 = time.time()
    sim.advance(pre)
    sim.pos[:] = ax.to_f32_positions(sim.pos, sim.L)
    if all_excited:
        sim.e[:] = 1
    sim._refresh()
    sim.U0 = sim.recompute_U()
    out.mkdir(parents=True, exist_ok=True)
    ax.write_bin(out / "pos.f64", sim.pos, "<f8")
    ax.write_bin(out / "types.i32", sim.types, "<i4")
    ax.write_bin(out / "bonds.i32", sim.bonds, "<i4")
    ax.write_excited(out, sim)
    meta = ax.export_meta(sim, CHEM, vents, {"density": 0.4, "pre_steps": pre, "has_forces": False, "traj": [],
                                             "u_total_oracle": sim.recompute_U()})
    ax.write_meta(out / "meta.json", meta)
    print(f"wrote {out}: N={N} L={L} K={sim.chem.K} E*={np.round(sim.Estar, 3).tolist()} "
          f"bonds={int((sim.bonds >= 0).sum() // 2)} excited={int(sim.e.sum())} ({time.time() - t0:.1f}s)",
          flush=True)
    return sim


def oracle_reference(d: pathlib.Path, threads=4, light=False):
    import numba
    numba.set_num_threads(threads)
    runs = []
    for seed in SEEDS:
        t0 = time.time()
        # light: G_x as the export's physics (the fixture predates ADR-0022 A1; the engine reads it from there)
        over = {"G_x": json.loads((d / "meta.json").read_text())["physics"]["G_x"]} if light else None
        sim = ax.sim_from_export(d, p_att=None, run_seed=seed, law_light=True if light else None, overrides=over)
        assert sim.law_light == light
        K = sim.chem.K
        x0 = sim.xtotals.copy()
        t0_ = sim.totals.copy()
        exc = []
        for _ in range(STEPS // EVERY):
            sim.advance(EVERY)
            exc.append(np.bincount(sim.types[sim.e != 0], minlength=K).tolist())
        dx = (sim.xtotals - x0).tolist()
        dr = (sim.totals - t0_).tolist()
        led = abs(sim.recompute_U() - (sim.U0 + sim.Q.sum() + sim.R[0]))
        runs.append({"seed": seed, "excited_mean": np.mean(exc, axis=0).tolist(), "xtotals": dx, "totals": dr,
                     "ledger_abs_err": led} | ({"q_light": sim.q_light()} if light else {}))
        print(f"  oracle seed {seed}: excited mean {np.round(np.mean(exc, axis=0), 2).tolist()} xtotals {dx} "
              f"({time.time() - t0:.1f}s)", flush=True)
    ref = {"steps": STEPS, "every": EVERY, "seeds": SEEDS,
           "xtotals_names": ["attempts", "flip_prop", "coupled_prop", "invalid", "reject", "flip_up", "flip_down",
                             "xform", "xbreak"],
           "totals_names": ["attempts", "form", "break", "swap", "pair_prop", "swap_prop", "invalid", "reject"],
           "note": "oracle (sequential §6.2 / §6.7 order), run seeds overridden as in ark-engine --run-seed; "
                   "excited_mean = mean over samples taken after every EVERY steps",
           "runs": runs}
    if light:
        ref["light"] = {"T_L": sim.phys.T_L, "G_x": sim.phys.G_x,
                        "note": "ADR-0024 light law on (sim_from_export law_light=True, G_x from the export's physics)"}
    (d / ("lref.json" if light else "xref.json")).write_text(json.dumps(ref, indent=1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="x_dead,x_decay,x_cmp")
    a = ap.parse_args(argv)
    root = pathlib.Path(a.out)
    only = a.only.split(",")
    if "x_dead" in only:
        build(root / "x_dead", 4000, [{"x": "c", "y": "c", "R": 200.0, "T": 2.5}], 2000)
    if "x_decay" in only:
        build(root / "x_decay", 4000, [], 2000, all_excited=True)
    if "x_cmp" in only:
        build(root / "x_cmp", 1000, [{"x": "c", "y": "c", "R": 10.0, "T": 4.0}], 3000)
        oracle_reference(root / "x_cmp")
    if "x_cmp_light" in only:
        oracle_reference(root / "x_cmp", light=True)


if __name__ == "__main__":
    sys.exit(main())
