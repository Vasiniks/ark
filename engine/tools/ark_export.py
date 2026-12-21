"""Shared helpers for the engine <-> oracle bridge.

Export directory format ("ark-export-v1"), all little-endian, row-major:

  meta.json        run description (see `export_meta`): N, L, K, step, seeds, physics,
                   eps/B/lam tables, valence, type counts, vents, bath classes, MOVE key,
                   structural observables; chemistry_cfg and physics_overrides (the
                   oracle RunConfig entries needed to rebuild the same Simulation)
                   physics: oracle Physics.to_dict(). v0.2.2 stores p_att; v0.2.3 stores
                   k_att (p_att = k_att·dt). The engine reads either (state.rs Meta::attempt)
                   and treats a "p_att" entry in physics_overrides as a test override
                   (which, like k_att·dt, must be ≤ 0.2, spec v0.2.3 §6.2)
  pos.f64          float64[N, 2] positions; every value is exactly representable in f32,
                   and L itself is an f32 value, so oracle (f64) and engine (f32) start
                   from bit-identical coordinates
  types.i32        int32[N]
  bonds.i32        int32[N, 4] ascending partners, -1 padded (oracle layout)
  forces.f64       float64[N, 2] oracle forces at pos            (optional)
  energies.f64     float64[N]   oracle per-atom half energies E_i (optional)
  traj_<n>.f64     float64[N, 2] oracle positions after n motion steps with
                   p_att = 0 (bonds frozen), starting at meta.step (optional)
  philox.json      Philox / uniform / normal vectors from the oracle (rng.py)
  e.i8             int8[N] per-atom excited state e (ADR-0022, spec v0.3-draft); written only
                   with the excitation law on (absent = all ground)

ADR-0022 excitation law (PROPOSED, spec v0.3-draft §6.7; engine support since the engine port):
meta.json carries "law_excitation" (the oracle RunConfig flag) and "Estar" (E*_t per type: the
oracle's own §3.6 CHEM group-4 draw for Track B, the designed values for Track A). Estar is written
for every Track B export, so `ark-engine --law-excitation` can switch the law on later; G_x and an
explicit p_x test override travel in physics / physics_overrides like every other constant.

ADR-0023 kinetic-lock law (PROPOSED, spec v0.4-draft §3.7 and the §6.3 barrier change; engine
support since the engine port): meta.json carries "law_kinetic_lock" and "kinetic_lock_arm" (the
oracle RunConfig flags, written only with the law on), "chi" (χ_t per type: the oracle's §3.1 CHEM
group-5 draw for Track B, the designed angles for Track A, absent if a Track A chemistry gives only a
table) and "dG" (the §3.7 lock table ΔG[K][K]: the Simulation's own table with the law on, else the
table it would use at the export's G1, absent if the chemistry gives neither χ nor a table). chi and
dG are written for every export that can carry them, so `ark-engine --law-kinetic-lock` can switch
the law on later. G1 and κ0 travel in physics / physics_overrides like every other constant.

ADR-0024 light law (accepted with ADR-0025 arm F, spec v0.6 §6.7 Flip at T_L; engine support since the engine port):
meta.json carries "law_light" (the oracle RunConfig flag, written only with the law on). T_L travels in
physics / physics_overrides like every other constant. class_t / class_names stay the bath classes; the
light ledger line is the slot after them, in both codes.

Only the oracle's public functions are used; nothing in oracle/ is modified.
"""
from __future__ import annotations

import json
import math
import os
import pathlib
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "oracle"))

from ark_oracle.config import RunConfig, spec_version_for  # noqa: E402
from ark_oracle.observe import summary  # noqa: E402
from ark_oracle.simulation import Simulation  # noqa: E402

FORMAT = "ark-export-v1"


def f32_box(N: int, density: float) -> float:
    """L = sqrt(N/density) rounded to the nearest f32, so L is identical in both codes."""
    return float(np.float32(math.sqrt(N / density)))


def to_f32_positions(pos: np.ndarray, L: float) -> np.ndarray:
    p = pos.astype(np.float32).astype(np.float64)
    p[p >= L] -= L          # an f64 coordinate just below L may round up to L
    p[p < 0.0] = 0.0
    assert np.all((p >= 0.0) & (p < L))
    return p


def parse_vent(s: str, L: float) -> dict:
    x, y, R, T = s.split(",")
    return {"x": L / 2 if x == "c" else float(x), "y": L / 2 if y == "c" else float(y),
            "R": float(R), "T": float(T)}


def make_config(N, L, chem_seed, run_seed, vents, p_att=None, integrator="lm", dt=None, chemistry=None,
                overrides=None, law_excitation=False, law_kinetic_lock=False, kinetic_lock_arm="A",
                law_light=False) -> RunConfig:
    over = dict(overrides or {})
    if p_att is not None:
        over["p_att"] = float(p_att)
    chem = chemistry if chemistry is not None else {"seed": chem_seed}
    return RunConfig(N=N, L=L, run_seed=run_seed, chemistry=chem, vents=list(vents),
                     integrator=integrator, dt=dt, physics_overrides=over, law_excitation=bool(law_excitation),
                     law_kinetic_lock=bool(law_kinetic_lock), kinetic_lock_arm=str(kinetic_lock_arm or "A"),
                     law_light=bool(law_light))


def read_export(d) -> dict:
    d = pathlib.Path(d)
    meta = json.loads((d / "meta.json").read_text())
    N = meta["n"]
    out = {"meta": meta,
           "pos": np.fromfile(d / "pos.f64", dtype="<f8").reshape(N, 2),
           "types": np.fromfile(d / "types.i32", dtype="<i4"),
           "bonds": np.fromfile(d / "bonds.i32", dtype="<i4").reshape(N, 4)}
    ep = d / "e.i8"
    out["e"] = np.fromfile(ep, dtype="i1") if ep.exists() else np.zeros(N, dtype=np.int8)
    return out


def sim_from_export(d, p_att=0.0, threads=0, run_seed=None, kinetic_lock_arm=None, overrides=None,
                    law_light=None) -> Simulation:
    """Oracle Simulation continuing from an export (bonds frozen when p_att = 0; p_att=None
    keeps the export's physics). run_seed overrides the export's run seed (same convention
    as `ark-engine run --run-seed`); kinetic_lock_arm overrides the export's ADR-0023 arm
    (`--kinetic-lock-arm`); overrides update the export's physics_overrides (tests only);
    law_light=True switches the ADR-0024 light law on (`--law-light`; None keeps the export's flag)."""
    if threads:
        import numba
        numba.set_num_threads(int(threads))
    ex = read_export(d)
    m = ex["meta"]
    seed = m["run_seed"] if run_seed is None else int(run_seed)
    over = dict(m.get("physics_overrides") or {})
    over.update(overrides or {})
    lock = bool(m.get("law_kinetic_lock", False))
    arm = kinetic_lock_arm or m.get("kinetic_lock_arm") or "A"
    cfg = make_config(m["n"], m["l"], m["chem_seed"], seed, m["vents_cfg"], p_att=p_att,
                      integrator=m["integrator"], dt=m["physics"]["dt"], chemistry=m.get("chemistry_cfg"),
                      overrides=over, law_excitation=m.get("law_excitation", False),
                      law_kinetic_lock=lock, kinetic_lock_arm=arm,
                      law_light=bool(m.get("law_light", False)) if law_light is None else bool(law_light))
    sim = Simulation(cfg)
    if lock and "dG" in m and not overrides:      # ADR-0023: the export's table is the oracle's own
        assert np.array_equal(sim.dG, np.asarray(m["dG"], dtype=np.float64)), "lock table differs from export"
    assert np.array_equal(sim.types, ex["types"]), "type layout differs from export"
    sim.pos[:] = ex["pos"]
    sim.bonds[:] = ex["bonds"]
    if sim.law_x:
        sim.e[:] = ex["e"]
    elif np.any(ex["e"] != 0):
        raise ValueError("export carries excited atoms but its excitation law flag is off")
    sim.step = int(m["step"])
    sim._refresh()
    sim.U0 = sim.recompute_U()
    return sim


def write_bin(path, arr, dtype):
    np.ascontiguousarray(arr, dtype=dtype).tofile(path)


def write_meta(path, meta):
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(meta, f, indent=1)
    os.replace(tmp, path)


def excitation_energies(sim: Simulation):
    """§3.6 E*_t for the export: the Simulation's own values with the law on, else the oracle's
    Track B CHEM group-4 draw (or Track A designed values); None if a Track A chemistry gives none."""
    if getattr(sim, "law_x", False):
        return [float(x) for x in sim.Estar]
    try:
        return [float(x) for x in sim.chem.excitation_energies(sim.phys)]
    except ValueError:
        return None


def write_excited(out, sim: Simulation):
    """e.i8 (ADR-0022) when the law is on; nothing otherwise (v0.2.3 exports are unchanged)."""
    if getattr(sim, "law_x", False):
        write_bin(pathlib.Path(out) / "e.i8", sim.e, "i1")


def kinetic_lock_tables(sim: Simulation):
    """ADR-0023 (χ, ΔG) for the export: the Simulation's own with the law on; else the §3.1 Track B
    group-5 draw (or Track A angles) and the table the law would use at this physics (G1). Either is
    None when the chemistry cannot give it (a Track A chemistry without chi / dG)."""
    if getattr(sim, "law_lock", False):
        chi = None if sim.chi is None else [float(x) for x in sim.chi]
        return chi, np.asarray(sim.dG, dtype=np.float64).tolist()
    chem = sim.chem
    if not hasattr(chem, "kinetic_angles"):
        return None, None
    chi = chem.kinetic_angles()
    chi = None if chi is None else [float(x) for x in chi]
    try:
        dG = chem.lock_table(sim.phys).tolist()
    except ValueError:
        dG = None
    return chi, dG


def export_meta(sim: Simulation, chem_seed: int, vents_cfg: list, extra: dict) -> dict:
    ph = sim.phys
    law_x = bool(getattr(sim, "law_x", False))
    law_lock = bool(getattr(sim, "law_lock", False))
    st = summary(sim.pos, sim.types, sim.bonds, sim.L, sim.chem.K)
    meta = {
        "format": FORMAT,
        "spec_version": spec_version_for(law_x, law_lock, getattr(sim, "lock_arm", "A"),
                                         bool(getattr(sim, "law_light", False))),
        "n": int(sim.N),
        "l": float(sim.L),
        "k": int(sim.chem.K),
        "step": int(sim.step),
        "run_seed": int(sim.cfg.run_seed),
        "chem_seed": int(chem_seed),
        "chemistry": sim.chem.to_dict(),
        "integrator": sim.cfg.integrator,
        "physics": ph.to_dict(),
        "eps": sim.eps.tolist(),
        "b": sim.Btab.tolist(),
        "lam": sim.lam.tolist(),
        "chemistry_cfg": sim.cfg.chemistry,
        "physics_overrides": dict(sim.cfg.physics_overrides),
        "valence": [int(v) for v in sim.valence],
        "type_counts": [int(c) for c in sim.initial_counts],
        "vents_cfg": vents_cfg,
        "vents": sim.vents.tolist(),
        "vent_class": [int(c) for c in sim.vent_class],
        "class_t": sim.class_T.tolist(),
        "class_names": list(sim.class_names),
        "move_key": [int(sim.mk[0]), int(sim.mk[1])],
        "observables": {k: int(st[k]) for k in ["n_bonds", "n_molecules", "n_distinct", "largest_molecule",
                                                "n_free_atoms"]},
    }
    es = excitation_energies(sim)
    if es is not None:
        meta["Estar"] = es
    if law_x:
        meta["law_excitation"] = True
        meta["n_excited"] = int(np.count_nonzero(sim.e))
    chi, dG = kinetic_lock_tables(sim)
    if chi is not None:
        meta["chi"] = chi
    if dG is not None:
        meta["dG"] = dG
    if law_lock:
        meta["law_kinetic_lock"] = True
        meta["kinetic_lock_arm"] = sim.lock_arm
    if getattr(sim, "law_light", False):
        meta["law_light"] = True
    meta.update(extra)
    return meta
