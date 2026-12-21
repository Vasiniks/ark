"""Export an oracle run's final state (runs/<id>/final_state.npz) for the GPU engine.

    oracle/.venv/bin/python engine/tools/export_from_run.py --run runs/exp-001-A2-B-c1-s1 \
        --out engine/runs/cmp/B-c1-s1/start

The run's own RunConfig (chemistry, overrides, Δt, integrator, seed) is rebuilt; L is
rounded to f32 (spec §10.6: L must be representable in f32) and positions to f32 values
in [0, L). Bonds and the step counter are kept, so both codes continue the same state.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ark_export as ax  # noqa: E402
from ark_oracle.config import RunConfig  # noqa: E402
from ark_oracle.simulation import Simulation  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    d = np.load(pathlib.Path(a.run) / "final_state.npz")
    c = json.loads(str(d["config_json"]))
    L = float(np.float32(float(d["L"])))
    cfg = RunConfig(N=c["N"], L=L, run_seed=c["run_seed"], chemistry=c["chemistry"], vents=c.get("vents", []),
                    integrator=c.get("integrator", "lm"), dt=c.get("dt"),
                    physics_overrides=c.get("physics_overrides", {}),
                    law_excitation=bool(c.get("law_excitation", False)),   # ADR-0022 (spec v0.3-draft)
                    law_kinetic_lock=bool(c.get("law_kinetic_lock", False)),   # ADR-0023 (spec v0.4-draft)
                    kinetic_lock_arm=str(c.get("kinetic_lock_arm", "A")),
                    law_light=bool(c.get("law_light", False)))   # ADR-0024 (spec v0.5-draft)
    sim = Simulation(cfg)
    assert np.array_equal(sim.types, d["types"]), "type layout differs"
    sim.pos[:] = ax.to_f32_positions(np.asarray(d["pos"]) % L, L)
    sim.bonds[:] = d["bonds"]
    if sim.law_x:
        sim.e[:] = d["e"]      # §2.5 excited state (final_state.npz carries it with the law on)
    sim.step = int(d["step"])
    sim._refresh()
    sim.U0 = sim.recompute_U()
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ax.write_bin(out / "pos.f64", sim.pos, "<f8")
    ax.write_bin(out / "types.i32", sim.types, "<i4")
    ax.write_bin(out / "bonds.i32", sim.bonds, "<i4")
    ax.write_excited(out, sim)
    chem_seed = int(c["chemistry"].get("seed", 0)) if isinstance(c["chemistry"], dict) else 0
    meta = ax.export_meta(sim, chem_seed, cfg.vents, {"density": c["N"] / L ** 2, "pre_steps": int(d["step"]),
                                                       "has_forces": False, "traj": [], "source_run": str(a.run),
                                                       "L_oracle_f64": float(d["L"])})
    ax.write_meta(out / "meta.json", meta)
    print(f"wrote {out}: N={sim.N} L={L} step={sim.step} bonds={int((sim.bonds >= 0).sum() // 2)}")


if __name__ == "__main__":
    sys.exit(main())
