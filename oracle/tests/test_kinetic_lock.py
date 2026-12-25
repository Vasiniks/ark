"""ADR-0023 proposed law (spec v0.4-draft): kinetic locks. Oracle tests M1–M10 of the ADR test plan.

  M1  nesting: law on with G1 = 0 and arm A is v0.3 bit for bit (full state incl. ledger), with the
      §6.7 channel on and off; hashes recorded from the v0.3 code (commit e9048e3, darwin-arm64);
  M2  detailed balance at uniform T, 3-atom Swap system with a locked bond: exact enumeration (oracle
      barrier primitives against an independent plain-Python reference, π K symmetric, π stationary)
      with negative controls, plus the real sweep sampled over independent replicas;
  M3  hash freeze of the v0.3 tables (K, valences, fractions, ε, B, λ, E*); χ from CHEM group 5;
  M4  ledger closure on U_total over a plain Form -> coupled Break -> Flip cycle, and in driven runs;
  M5  Swap (and Form/Break) barrier symmetry under reversal, bit for bit, on random configurations;
      the ADR's barrier numbers at the §9 constants;
  M6  arm F (cap) keeps exact detailed balance (4 atoms, excitation on, cap engaged in pair and Swap
      terms, plain and torus-straddling geometry);
  M7  stationary Boltzmann statistics on U_total of the real sweep + §6.7 channel with locked pairs;
  M8  measured Break and Swap hazards of a locked bond match the barrier prediction (both arms);
  M9  the E* < B control decays by coupled Break at the G_x − Λ̂ rate (§9 constants);
  M10 formation contrast: coupled against ordinary Form of a locked pair.
Small G0, G0s, G1, G_x are used where a test needs speed; the formulas are general (as in ADR-0022's
tests). Rate tests count exact exposures at the start of each step.
"""
import hashlib
import itertools
import json
import math
import pathlib
import sys

import numba
import numpy as np
import pytest
from numba import njit

from ark_oracle.chemistry import Chemistry
from ark_oracle.config import (DEFAULT_PHYSICS, P_ARMF, SPEC_VERSION, SPEC_VERSION_EXCITATION,
                               SPEC_VERSION_KINETIC_LOCK, SPEC_VERSION_LOCK_A, RunConfig)
from ark_oracle.excitation import X_CBREAK, X_CFORM
from ark_oracle.reactions import (T_BREAK, T_FORM, T_SWAP, acceptance, catalysis_pair, form_delta, pair_barrier,
                                  pair_dist, pair_midpoint, swap_barrier, swap_centroid, swap_delta)
from ark_oracle.rng import Purpose, derive_key, philox_py
from ark_oracle.simulation import Simulation
from ark_oracle.simulation import advance as _advance_kernel
from ark_oracle.world import is_bonded
from conftest import full_state, here, small_sim
from test_excitation import _kernel_x, _nb, _Ref, _set_state, _T

def _lsim(N=None, chem=None, L=None, run_seed=1, vents=(), positions=None, density=0.4, law_x=False, arm="A",
          lock=True, **phys):
    """Simulation with the ADR-0023 law on (unless lock=False); optional hand-placed positions
    (type-block order)."""
    if positions is not None:
        N = len(positions)
    cfg = RunConfig(N=N, L=L, density=density, run_seed=run_seed, chemistry=chem or {"seed": 1},
                    vents=list(vents), physics_overrides=phys, law_excitation=law_x,
                    law_kinetic_lock=lock, kinetic_lock_arm=arm)
    sim = Simulation(cfg)
    if positions is not None:
        sim.pos[:] = np.asarray(positions, dtype=np.float64)
        sim._refresh()
        sim.U0 = sim.recompute_U()
    return sim


def _one_thread():
    class _C:
        def __enter__(self):
            self.n0 = numba.get_num_threads()
            numba.set_num_threads(1)

        def __exit__(self, *a):
            numba.set_num_threads(self.n0)
    return _C()


def _full_hash(sim):
    st = full_state(sim)
    m = hashlib.sha256()
    for k in sorted(st):
        m.update(k.encode())
        m.update(np.ascontiguousarray(st[k]).tobytes())
    return m.hexdigest()


def _reset_U0(sim):
    sim.U0 = sim.recompute_U()


# =============================================================== M1. nesting (§6.9)

VENT = [{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}]
# v0.3 code (commit e9048e3), N = 400, run seed 11, the vent above, 2000 steps; law_x runs use G_x = 4.
# Full-state hashes: pos, bonds, F, E, Q, Qc, R, Rc, S, Sc, event counters (+ e and §6.7 counters).
V03_FULL = {
    (False, 2): "3274ee90711654b58352007bcc1459d8d777903a87d59c8d2f29bb1a64a2fb3d",   # = test_excitation V023_FULL
    (False, 7): "c50e3288d319053ed8edf9563b0d39984468acf27811bfa29748a2c651d85777",
    (True, 2): "f01cf5ea62d7e39fa923388d4e9c5ca6ea5a5b7ebe630eeb3737971df08dfe9c",
    (True, 7): "d27456b4de74e1d4d50a2c5b73f51d0dd9b59100d86c0d0d5f40fe0116d7f4a2",
}


def _m1_cfg(law_x, seed, **kw):
    ov = {"G_x": 4.0} if law_x else {}
    ov.update(kw.pop("phys", {}))
    return RunConfig(N=400, run_seed=11, chemistry={"seed": seed}, vents=VENT, physics_overrides=ov,
                     law_excitation=law_x, **kw)


@pytest.mark.parametrize("law_x", [False, True])
@pytest.mark.parametrize("seed", [2, 7])
def test_m1_nesting_G1_zero_arm_A_bit_identical_to_v03(law_x, seed):
    """§6.9: law off, and law on with G1 = 0 and arm A, reproduce the v0.3 full state (trajectory, bonds,
    forces, per-atom energies, every ledger accumulator, event counters, e) bit for bit, with the §6.7
    channel off and on. Non-vacuous: seed 7 has a drawn lock ΔG = 8.6 and G1 = 9 changes its trajectory;
    arm F at G1 = 0 also changes it (Λ > κ0 occurs: arm F does not nest, ADR-0023 §6.9)."""
    want = here(V03_FULL[(law_x, seed)])
    off = Simulation(_m1_cfg(law_x, seed))
    assert not off.law_lock and not off.dG.any() and off.P[P_ARMF] == 0.0
    off.advance(2000)
    assert _full_hash(off) == want
    nest = Simulation(_m1_cfg(law_x, seed, law_kinetic_lock=True, kinetic_lock_arm="A", phys={"G1": 0.0}))
    assert nest.law_lock and not nest.dG.any()
    nest.advance(2000)
    assert _full_hash(nest) == want
    a, b = full_state(off), full_state(nest)
    assert set(a) == set(b) and all(np.array_equal(a[k], b[k]) for k in a)
    if law_x:
        assert off.xtotals[X_CFORM] > 0 and off.xflip_cnt.sum() > 0      # the channel really ran
    assert off.totals[T_SWAP] > 300 and off.totals[T_BREAK] > 300
    if seed == 7:
        on = Simulation(_m1_cfg(law_x, seed, law_kinetic_lock=True))
        assert on.dG.max() > 8.0                                     # a strongly locked drawn pair
        on.advance(2000)
        assert _full_hash(on) != want
        f0 = Simulation(_m1_cfg(law_x, seed, law_kinetic_lock=True, kinetic_lock_arm="F", phys={"G1": 0.0}))
        f0.advance(2000)
        assert _full_hash(f0) != want


def test_m1_nesting_track_A_moving_driven():
    """§6.9 for a designed chemistry given chi, moving and vent-driven, both channels: G1 = 0 / arm A is
    bit-identical to the law off; G1 = 3 is not."""
    chem = {"designed": {"valence": [2, 2, 1], "counts": [120, 120, 60], "Estar": [2.0, 2.5, 3.0],
                         "chi": [1.0, -1.0, 2.5],
                         "traits": {"theta": [0.3, 2.0, 1.0], "phi": [0.4, 1.3, 2.2], "psi": [1.7, 1.7, 0.5]},
                         "label": "M1 track A"}}
    kw = dict(N=300, chem=chem, run_seed=5, vents=[{"x": 13.0, "y": 13.0, "R": 7.0, "T": 3.0}], law_x=True,
              G_x=3.0)
    off = _lsim(lock=False, **kw)
    nest = _lsim(G1=0.0, **kw)
    on = _lsim(G1=3.0, **kw)
    assert on.dG[0, 1] == 3.0 and not nest.dG.any()
    for s in (off, nest, on):
        s.advance(1500)
    assert _full_hash(off) == _full_hash(nest) != _full_hash(on)
    assert off.totals[T_SWAP] > 0 and off.xtotals[X_CFORM] > 0


def test_m1_flags_recording_and_engine_refusal(tmp_path):
    """Config semantics: arm F or a G1 override need the law on; unknown arm refused; config.json records
    spec v0.4 (arm A; v0.4-draft for arm F) and the kinetic_lock block; law-off runs keep their v0.2.3 / v0.3-draft labels; the
    engine export carries the law (flags, arm, χ, ΔG; engine port) and law-off exports carry no flags."""
    for bad in (dict(kinetic_lock_arm="F"), dict(physics_overrides={"G1": 0.0})):
        with pytest.raises(ValueError):
            Simulation(RunConfig(N=100, chemistry={"seed": 2}, **bad))
    with pytest.raises(ValueError):
        Simulation(RunConfig(N=100, chemistry={"seed": 2}, law_kinetic_lock=True, kinetic_lock_arm="B"))
    with pytest.raises(ValueError):                              # Track A must give chi or dG
        Simulation(RunConfig(N=10, L=10.0, law_kinetic_lock=True,
                             chemistry={"designed": {"valence": [1], "eps": [[0.0]], "B": [[0.0]]}}))
    from ark_oracle.run import execute, main
    cases = ((False, False, "A", SPEC_VERSION), (True, False, "A", SPEC_VERSION_EXCITATION),
             (False, True, "F", SPEC_VERSION_KINETIC_LOCK), (True, True, "A", SPEC_VERSION_LOCK_A))
    for law_x, lock, arm, want in cases:
        cfg = RunConfig(run_id=f"k{int(law_x)}{int(lock)}", N=100, steps=20, n_obs=10, n_check=10,
                        chemistry={"seed": 7}, law_excitation=law_x, law_kinetic_lock=lock, kinetic_lock_arm=arm)
        d = execute(cfg, out_root=tmp_path, quiet=True)
        conf = json.loads((d / "config.json").read_text())
        assert conf["spec_version"] == want
        assert ("kinetic_lock" in conf) == lock
        if lock:
            kl = conf["kinetic_lock"]
            assert kl["arm"] == arm and kl["G1"] == 9.0 and kl["law_excitation"] == law_x
            assert kl["engine_support"] is True and kl["dG_source"] == "chi"
            assert kl["chi"] == list(Chemistry.draw_kinetic_angles(7, Chemistry.from_seed(7).K))
            assert np.array_equal(np.array(kl["dG"]), Chemistry.from_seed(7).lock_table())
            assert kl["kappa0_cap"] == (3.0 if arm == "F" else None)
    assert want == "v0.4" and SPEC_VERSION_KINETIC_LOCK == "v0.4-draft"   # spec v0.4 run label
    # CLI flags reach the RunConfig
    main(["--N", "100", "--steps", "10", "--n-obs", "10", "--chem-seed", "7", "--run-id", "cli",
          "--out", str(tmp_path), "--law-kinetic-lock", "--kinetic-lock-arm", "F"])
    conf = json.loads((tmp_path / "cli" / "config.json").read_text())
    assert conf["law_kinetic_lock"] is True and conf["kinetic_lock"]["arm"] == "F"
    # engine export carries the law (engine/tools, Python bridge; ADR-0023 engine port)
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "engine" / "tools"))
    import ark_export
    s7 = _lsim(N=100, chem={"seed": 7}, arm="F")
    m = ark_export.export_meta(s7, 7, [], {})
    assert m["law_kinetic_lock"] is True and m["kinetic_lock_arm"] == "F" and m["spec_version"] == "v0.4-draft"
    assert m["chi"] == list(s7.chi) and np.array_equal(np.array(m["dG"]), s7.dG)
    m0 = ark_export.export_meta(small_sim(N=100, chem={"seed": 7}), 7, [], {})
    assert "kinetic" not in json.dumps(m0) and m0["spec_version"] == SPEC_VERSION
    assert np.array_equal(np.array(m0["dG"]), s7.dG)            # the table the law would use (G1 = 9)


# =============================================================== M3. hash freeze, χ draw

CHEM_SEEDS = (1, 2, 3, 7, 42, 1001, 1004)
# K, valence, fractions, ε, B, λ and E* of CHEM_SEEDS from the v0.3 code (commit e9048e3)
V03_CHEM = "43d1a2ea3f9d25f21ad302cd7f21d69d20668da8f3dfbb4831cfc6cc9b57487a"


def test_m3_v03_tables_frozen_and_chi_from_group_5():
    """§3.1 addition: groups 0–4 frozen (K, valences, fractions, ε, B, λ, E* hash as in v0.3, also after the
    group-5 draw); χ_t = 2π·u53(w0, w1) at CHEM counter (5, t, 0, 0); §3.7 ΔG = G1·max(0, cos(χa+χb))^8,
    bit-symmetric, G1 = 0 -> zeros; locked fraction P(ΔG ≥ ⅔G1) ≈ 0.101 over drawn type pairs."""
    m = hashlib.sha256()
    n_pairs = n_locked = 0
    for seed in CHEM_SEEDS + tuple(range(2000, 2400)):
        c = Chemistry.from_seed(seed)
        chi = c.kinetic_angles()
        dG = c.lock_table()
        if seed in CHEM_SEEDS:
            for a in (np.int64(c.K), c.valence.astype(np.int64), c.fractions, c.eps, c.B, c.lam,
                      c.excitation_energies()):
                m.update(np.ascontiguousarray(a).tobytes())
            key = derive_key(seed, int(Purpose.CHEM))
            for t in range(c.K):
                w = philox_py([5, t, 0, 0], key)
                u = ((w[0] >> 5) * 67108864.0 + (w[1] >> 6)) / 9007199254740992.0
                assert chi[t] == 6.283185307179586 * u
                for b in range(c.K):
                    want = 9.0 * max(0.0, math.cos(chi[t] + chi[b])) ** 8
                    assert abs(dG[t, b] - want) < 1e-12
            assert np.array_equal(dG, dG.T)
            assert not c.lock_table(DEFAULT_PHYSICS.replace(G1=0.0)).any()
            # χ is independent of the v0.3 draws: a different group, not a re-use of θ, φ, ψ
            assert not set(chi) & set(c.traits["theta"] + c.traits["phi"] + c.traits["psi"])
        iu = np.triu_indices(c.K)
        n_pairs += len(iu[0])
        n_locked += int(np.count_nonzero(dG[iu] >= 6.0))
    assert m.hexdigest() == here(V03_CHEM)
    frac = n_locked / n_pairs
    print(f"locked fraction {frac:.4f} over {n_pairs} drawn type pairs (ADR: 0.101)")
    assert abs(frac - 0.101) < 0.02
    # Track A: chi -> formula with the run's G1; dG table used as given; to_dict / from_config round trip
    ca = Chemistry.designed([1, 1], eps=np.zeros((2, 2)), B=np.zeros((2, 2)), chi=[0.5, -0.5])
    assert np.array_equal(ca.lock_table(), [[9.0 * math.cos(1.0) ** 8, 9.0], [9.0, 9.0 * math.cos(1.0) ** 8]])
    assert ca.lock_table(DEFAULT_PHYSICS.replace(G1=2.0))[0, 1] == 2.0
    tab = [[0.0, 5.0], [5.0, 1.0]]
    cb = Chemistry.designed([1, 1], eps=np.zeros((2, 2)), B=np.zeros((2, 2)), chi=[0.5, -0.5], dG=tab)
    assert np.array_equal(cb.lock_table(), tab) and np.array_equal(cb.lock_table(DEFAULT_PHYSICS.replace(G1=0.0)), tab)
    for c in (ca, cb):
        back = Chemistry.from_config({"designed": c.to_dict()["designed"]})
        assert np.array_equal(back.lock_table(), c.lock_table())
    with pytest.raises(ValueError):
        Chemistry.designed([1], eps=[[0.0]], B=[[0.0]]).lock_table()
    with pytest.raises(AssertionError):
        Chemistry.designed([1, 1], eps=np.zeros((2, 2)), B=np.zeros((2, 2)), dG=[[0.0, 1.0], [2.0, 0.0]])
    with pytest.raises(AssertionError):
        Chemistry.designed([1, 1], eps=np.zeros((2, 2)), B=np.zeros((2, 2)), dG=[[0.0, -1.0], [-1.0, 0.0]])


# =============================================================== reference (independent of the barrier code)

class _LockRef(_Ref):
    """test_excitation._Ref (plain Python from the spec: energies, minimum image, Λ sum, Λ̂ max, T,
    §6.4) plus ADR-0023: ΔG from χ by math.cos, arm F cap per Λ term. Calls no oracle barrier code.
    Perturbations (negative controls):
      swap_broken_only  Swap lock = ΔG of the broken bond only (not symmetric under reversal)
      lock_form_only    the lock raises Form but not Break barriers (not symmetric)
      swap_no_lock      Swap ignores the lock (symmetric: detailed balance holds, barrier check fails)
      cap_mean          arm F caps the Swap mean instead of each Λ term (symmetric; barrier check fails)"""
    LOCK_PERTURBATIONS = ("swap_broken_only", "lock_form_only", "swap_no_lock", "cap_mean")

    def __init__(self, sim, chi, G1, arm, perturb=None):
        super().__init__(sim, None)
        assert perturb is None or perturb in self.LOCK_PERTURBATIONS
        self.lp = perturb
        self.chi = [float(c) for c in chi]
        self.G1 = float(G1)
        self.arm = arm
        self.k0 = float(sim.phys.kappa0)

    def dG(self, i, j):                                          # §3.7
        return self.G1 * max(0.0, math.cos(self.chi[self.t[i]] + self.chi[self.t[j]])) ** 8

    def lam_eff(self, i, j, excl=()):                            # §6.3 v0.4-draft arms
        s = self.lam_sum(i, j, excl)
        return min(s, self.k0) if self.arm == "F" else s

    def pair_G(self, i, j, forming):
        lock = self.dG(i, j)
        if self.lp == "lock_form_only" and not forming:
            lock = 0.0
        return max(0.0, self.G0 + lock - self.lam_eff(i, j))

    def swap_G(self, a, b, c):
        lock = max(self.dG(a, b), self.dG(b, c))
        if self.lp == "swap_broken_only":
            lock = self.dG(a, b)
        elif self.lp == "swap_no_lock":
            lock = 0.0
        if self.lp == "cap_mean" and self.arm == "F":
            return max(0.0, self.G0s + lock - min(0.5 * (self.lam_sum(a, b, (c,)) + self.lam_sum(b, c, (a,))), self.k0))
        return max(0.0, self.G0s + lock - 0.5 * (self.lam_eff(a, b, (c,)) + self.lam_eff(b, c, (a,))))


def _deg(bs, i):
    return sum(1 for p in bs if i in p)


def _states(N, rpairs, valence, with_e):
    out = []
    for mask in range(1 << len(rpairs)):
        bs = frozenset(p for k, p in enumerate(rpairs) if mask >> k & 1)
        if any(_deg(bs, i) > valence[i] for i in range(N)):
            continue
        for e in (itertools.product((0, 1), repeat=N) if with_e else [(0,) * N]):
            out.append((bs, tuple(e)))
    return out


def _ref_kernels_lock(ref, states, index, U, b, rec, with_x):
    """Reference per-visit kernels of atom b: §6.2 sweep (Kr) and, with_x, the §6.7 channel (Kx,
    unchanged by ADR-0023: coupled G‡ = G_x − Λ̂)."""
    n = len(states)
    Kx, Kr = np.zeros((n, n)), np.zeros((n, n))
    NB = ref.nbrs(b)
    Eb = ref.Es[ref.t[b]]

    def add(K, s, t, w, key, dE, G, T):
        rec[key] = (t, dE, G, T)
        a = ref.acc(U[s], U[s] + dE, G, T)
        K[s, t] += w * a
        K[s, s] += w * (1.0 - a)

    for s, (bs, e) in enumerate(states):
        if with_x:
            e2 = list(e)
            e2[b] = 1 - e[b]
            e2 = tuple(e2)
            add(Kx, s, index[(bs, e2)], 0.5, (b, s, "flip"), Eb if e[b] == 0 else -Eb, ref.Gx, ref.T(ref.x[b]))
            if not NB:
                Kx[s, s] += 0.5
            for j in NB:
                w = 0.5 / len(NB)
                pr = (min(b, j), max(b, j))
                if pr in bs and e[b] == 0:
                    bs2, dE = bs - {pr}, -ref.form_dE(b, j) + Eb
                elif pr not in bs and e[b] == 1 and _deg(bs, b) < ref.val[b] and _deg(bs, j) < ref.val[j]:
                    bs2, dE = bs | {pr}, ref.form_dE(b, j) - Eb
                else:
                    Kx[s, s] += w
                    continue
                add(Kx, s, index[(bs2, e2)], w, (b, s, "coupled", j), dE,
                    max(0.0, ref.Gx - ref.lam_hat(b, j)), ref.T(ref.midpoint(b, j)))
        if not NB:
            Kr[s, s] += 0.5
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            if pr in bs:
                bs2, dE, forming = bs - {pr}, -ref.form_dE(b, j), False
            elif _deg(bs, b) < ref.val[b] and _deg(bs, j) < ref.val[j]:
                bs2, dE, forming = bs | {pr}, ref.form_dE(b, j), True
            else:
                Kr[s, s] += w
                continue
            add(Kr, s, index[(bs2, e)], w, (b, s, "pair", j), dE, ref.pair_G(b, j, forming),
                ref.T(ref.midpoint(b, j)))
        D = sorted(q for p in bs if b in p for q in p if q != b)
        if not D or not NB:
            Kr[s, s] += 0.5
            continue
        for a in D:
            for c in NB:
                w = 0.5 / (len(D) * len(NB))
                pbc = (min(b, c), max(b, c))
                if c == a or pbc in bs or _deg(bs, c) >= ref.val[c] or ref.dist(a, b) >= ref.rr:
                    Kr[s, s] += w
                    continue
                bs2 = (bs - {(min(a, b), max(a, b))}) | {pbc}
                dE = -ref.form_dE(a, b) + ref.form_dE(b, c)
                add(Kr, s, index[(bs2, e)], w, (b, s, "swap", a, c), dE, ref.swap_G(a, b, c),
                    ref.T(ref.centroid(a, b, c)))
    return Kx, Kr


def _kernel_r_lock(sim, states, index, U, b, rec, info):
    """§6.2 per-visit kernel of atom b from the oracle's primitives, with the ADR-0023 barriers
    (reactions.pair_barrier, swap_barrier). Also checks reversal symmetry of every barrier, bit for bit,
    and records whether the arm F cap is engaged (info)."""
    n = len(states)
    K = np.zeros((n, n))
    c = sim.cells
    NB = _nb(sim, b)
    tb = sim.types[b]
    args = (sim.pos, sim.types, sim.lam, sim.dG, sim.P, sim.L, c.nc, c.cell_start, c.cell_atoms)
    rcat = sim.phys.r_cat
    for s, (bs, e) in enumerate(states):
        if not NB:
            K[s, s] += 0.5
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            tj = sim.types[j]
            r = pair_dist(b, j, sim.pos, sim.L)[2]
            if pr in bs:
                bs2, dE = bs - {pr}, -form_delta(r, tb, tj, sim.eps, sim.Btab, sim.P)
            elif _deg(bs, b) < sim.valence[tb] and _deg(bs, j) < sim.valence[tj]:
                bs2, dE = bs | {pr}, form_delta(r, tb, tj, sim.eps, sim.Btab, sim.P)
            else:
                K[s, s] += w
                continue
            t = index[(bs2, e)]
            assert abs(dE - (U[t] - U[s])) < 1e-12
            G = pair_barrier(b, j, *args)
            assert G == pair_barrier(j, b, *args)
            lam = catalysis_pair(b, j, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms, rcat, -1)
            info["pair_over_cap"] |= lam > sim.phys.kappa0
            T = _T(sim, *pair_midpoint(b, j, sim.pos, sim.L))
            rec[(b, s, "pair", j)] = (t, dE, G, T)
            a = acceptance(dE, G, T)
            K[s, t] += w * a
            K[s, s] += w * (1 - a)
        D = sorted(q for p in bs if b in p for q in p if q != b)
        if not D or not NB:
            K[s, s] += 0.5
            continue
        for a_ in D:
            for c_ in NB:
                w = 0.5 / (len(D) * len(NB))
                pbc = (min(b, c_), max(b, c_))
                rab = pair_dist(a_, b, sim.pos, sim.L)[2]
                if (c_ == a_ or pbc in bs or _deg(bs, c_) >= sim.valence[sim.types[c_]]
                        or rab >= sim.phys.r_react):
                    K[s, s] += w
                    continue
                bs2 = (bs - {(min(a_, b), max(a_, b))}) | {pbc}
                t = index[(bs2, e)]
                dE = swap_delta(a_, b, c_, sim.pos, sim.types, sim.eps, sim.Btab, sim.P, sim.L)
                assert abs(dE - (U[t] - U[s])) < 1e-12
                G = swap_barrier(a_, b, c_, *args)
                assert G == swap_barrier(c_, b, a_, *args)                 # M5 inline
                for (i, j, x) in ((a_, b, c_), (b, c_, a_)):
                    info["swap_over_cap"] |= catalysis_pair(i, j, sim.pos, sim.types, sim.lam, sim.L, c.nc,
                                                            c.cell_start, c.cell_atoms, rcat, x) > sim.phys.kappa0
                T = _T(sim, *swap_centroid(a_, b, c_, sim.pos, sim.L))
                rec[(b, s, "swap", a_, c_)] = (t, dE, G, T)
                acc = acceptance(dE, G, T)
                K[s, t] += w * acc
                K[s, s] += w * (1 - acc)
    return K


def _full_step(Kx, Kr, px, pa):
    """One step: §6.2 visits then §6.7 visits, each lazy with its attempt probability (fixed scrambled
    order; the order does not matter for stationarity)."""
    n = Kr[0].shape[0]
    I = np.eye(n)
    N = len(Kr)
    order = [(k + 1) % N for k in range(N)][::-1]               # a fixed non-identity permutation
    step = I.copy()
    for b in order:
        step = step @ ((1 - pa) * I + pa * Kr[b])
    if Kx is not None:
        for b in reversed(order):
            step = step @ ((1 - px) * I + px * Kx[b])
    return step


def _stationary(step):
    w, v = np.linalg.eig(step.T)
    k = int(np.argmin(np.abs(w - 1.0)))
    st = np.real(v[:, k])
    return st / st.sum(), int(np.sum(np.abs(w - 1.0) < 1e-9))


def _lock_check(sim, chi, G1, arm, Tv, with_x, perturb=None):
    """Kernel from oracle primitives against the independent reference, then detailed balance and
    stationarity with π = Boltzmann on the reference U_total."""
    ref = _LockRef(sim, chi, G1, arm, perturb)
    out = {}
    states = _states(sim.N, ref.rpairs(), ref.val, with_x)
    index = {s: k for k, s in enumerate(states)}
    out["nb_equal"] = all(ref.nbrs(b) == _nb(sim, b) for b in range(sim.N))
    U = np.array([ref.U(*st) for st in states])
    U_orc = np.empty(len(states))
    for k, st in enumerate(states):
        _set_state(sim, st)
        U_orc[k] = sim.recompute_U()
    out["U"] = float(np.max(np.abs(U - U_orc)))
    rk, rr = {}, {}
    info = {"pair_over_cap": False, "swap_over_cap": False}
    Kr_k = [_kernel_r_lock(sim, states, index, U_orc, b, rk, info) for b in range(sim.N)]
    Kx_k = [_kernel_x(sim, states, index, U_orc, b, rk) for b in range(sim.N)] if with_x else None
    KK = [_ref_kernels_lock(ref, states, index, U, b, rr, with_x) for b in range(sim.N)]
    Kx_r = [k[0] for k in KK] if with_x else None
    Kr_r = [k[1] for k in KK]
    out.update(info)
    out["n_states"], out["n_transitions"] = len(states), len(rr)
    out["keys_equal"] = set(rk) == set(rr)
    common = set(rk) & set(rr)
    out["target_equal"] = all(rk[k][0] == rr[k][0] for k in common)
    for q, name in ((1, "dE"), (2, "G"), (3, "T")):
        out[name] = max(abs(rk[k][q] - rr[k][q]) for k in common)
    out["n_swap"] = sum(1 for k in rr if k[2] == "swap")
    out["n_locked_swap"] = sum(1 for k in rr if k[2] == "swap" and max(ref.dG(k[3], k[0]), ref.dG(k[0], k[4])) > 0.5)
    out["G_values"] = sorted({round(v[2], 9) for k, v in rr.items() if k[2] in ("pair", "swap")})
    allK_k = Kr_k + (Kx_k or [])
    allK_r = Kr_r + (Kx_r or [])
    out["K"] = max(float(np.max(np.abs(a - b))) for a, b in zip(allK_k, allK_r))
    pi = np.exp(-(U - U.min()) / Tv)
    pi /= pi.sum()
    out["pi"] = pi
    px, pa = sim.p_x, sim.phys.p_att_eff
    for tag, Kx, Kr in (("ref", Kx_r, Kr_r), ("kernel", Kx_k, Kr_k)):
        allK = Kr + (Kx or [])
        out[f"rowsum_{tag}"] = max(float(np.max(np.abs(K.sum(1) - 1.0))) for K in allK)
        out[f"db_{tag}"] = max(float(np.max(np.abs(pi[:, None] * K - (pi[:, None] * K).T))) for K in allK)
        step = _full_step(Kx, Kr, px, pa)
        out[f"stat_{tag}"] = float(np.max(np.abs(pi @ step - pi)))
        st, nu = _stationary(step)
        out[f"n_unit_{tag}"] = nu
        out[f"eig_{tag}"] = float(np.max(np.abs(st - pi)))
        out[f"stationary_{tag}"] = st
    out["states"] = states
    return out


def _assert_exact(out):
    assert out["nb_equal"] and out["keys_equal"] and out["target_equal"]
    assert out["U"] < 1e-12
    assert out["dE"] < 1e-12 and out["G"] < 1e-12 and out["T"] < 1e-12 and out["K"] < 1e-12
    for tag in ("ref", "kernel"):
        assert out[f"rowsum_{tag}"] < 1e-14
        assert out[f"db_{tag}"] < 1e-15                         # per-visit detailed balance
        assert out[f"stat_{tag}"] < 1e-14                       # π stationary for one full step
        assert out[f"n_unit_{tag}"] == 1 and out[f"eig_{tag}"] < 1e-10


# =============================================================== M2. 3-atom Swap system with a locked bond

# X (type 0), A (type 1), C (type 2), valence 1 each; every pair within r_react. χ_X + χ_A = 0 -> X–A fully
# locked (ΔG = G1); ΔG_XC = 0; ΔG_AC = G1·cos(1.4)^8 ≈ 6e-7·G1. C catalyses X–A with λ = 5 > κ0 (Track A),
# so the arm F cap is engaged for X–A Form/Break. Swap Λ terms are 0 (three atoms, all participants).
POS3 = [[3.0, 3.0], [4.0, 3.0], [3.5, 3.85]]
CHI3 = [0.2, -0.2, 1.6]


def _chem3(M=1):
    lam = np.zeros((3, 3, 3))
    lam[2, 0, 1] = lam[2, 1, 0] = 5.0
    lam[0, 1, 2] = lam[0, 2, 1] = 1.0
    lam[1, 0, 2] = lam[1, 2, 0] = 1.0
    eps = np.full((3, 3), 0.2)
    B = np.array([[0.0, -1.5, -0.5], [-1.5, 0.0, 0.3], [-0.5, 0.3, 0.0]])
    return {"designed": {"valence": [1, 1, 1], "counts": [M, M, M], "eps": eps.tolist(), "B": B.tolist(),
                         "lam": lam.tolist(), "chi": CHI3, "Estar": [1.0, 1.5, 0.8],
                         "label": "ADR-0023 M2/M7 3-atom Swap"}}


PHYS3 = dict(p_att=0.2, G0=1.5, G0s=1.0, G1=3.0)
PHYS3X = dict(PHYS3, p_x=0.2, G_x=2.5)       # M7: + the §6.7 channel (coupled X–A clamps at 0: Λ̂ = 5)


@pytest.mark.parametrize("arm", ["A", "F"])
@pytest.mark.parametrize("Tv", [1.0, 2.5])
def test_m2_detailed_balance_locked_swap_exact(arm, Tv):
    """M2: every transition of the 3-atom system (Form/Break of a locked and unlocked pair, Swap that breaks
    or forms the locked X–A bond) agrees between the oracle barrier code and the reference (target, ΔE, G‡, T
    to 1e-12), π K is symmetric per visit and π is THE stationary law of a full step, at uniform T."""
    vents = [] if Tv == 1.0 else [{"x": 5.0, "y": 5.0, "R": 50.0, "T": Tv}]
    sim = _lsim(positions=POS3, chem=_chem3(), L=12.0, vents=vents, arm=arm, **PHYS3)
    out = _lock_check(sim, CHI3, 3.0, arm, Tv, with_x=False)
    print(arm, Tv, {k: v for k, v in out.items() if k not in ("pi", "states") and not k.startswith("stationary")})
    _assert_exact(out)
    assert out["n_states"] == 4 and out["n_swap"] >= 4 and out["n_locked_swap"] >= 4
    assert out["pair_over_cap"]
    # the locked Swap barrier is G0s + G1 = 4 in both directions (no catalysts on Swap terms)
    assert 4.0 in out["G_values"]


@pytest.mark.parametrize("perturb", _LockRef.LOCK_PERTURBATIONS)
def test_m2_reference_check_is_not_vacuous(perturb):
    """Negative controls: an asymmetric lock (Swap with the broken bond's ΔG only, or a lock on Form but
    not Break) breaks detailed balance and π is no longer stationary; symmetric but wrong rules (no lock
    on Swap, arm F cap on the mean) keep detailed balance but fail the barrier agreement."""
    if perturb == "cap_mean":                                    # needs a Swap with a capped Λ term: 4 atoms
        sim = _m6_sim("F", "plain")
        out = _lock_check(sim, CHI4, PHYS4["G1"], "F", 1.0, with_x=True, perturb=perturb)
    else:
        sim = _lsim(positions=POS3, chem=_chem3(), L=12.0, arm="F", **PHYS3)   # arm A clamps X–A at 0
        out = _lock_check(sim, CHI3, 3.0, "F", 1.0, with_x=False, perturb=perturb)
    print(perturb, out["G"], out["K"], out["db_ref"], out["stat_ref"])
    assert out["keys_equal"] and out["dE"] < 1e-12
    assert out["G"] > 0.2 and out["K"] > 1e-4
    if perturb in ("swap_broken_only", "lock_form_only"):
        assert out["db_ref"] > 1e-4 and out["stat_ref"] > 1e-5
    else:
        assert out["db_ref"] < 1e-15 and out["stat_ref"] < 1e-14


# ---- sampled: the real sweep (+ channel), many independent replicas of a frozen motif in one box

def _replicas(local_pos, local_types, M, spacing=7.0):
    """M translated copies of a motif on a square grid (spacing > r_cat + r_react, so copies never
    interact). Returns positions in type-block order, L, and g[r, k] = global index of local atom k."""
    side = int(math.ceil(math.sqrt(M)))
    K = max(local_types) + 1
    n_t = [local_types.count(t) for t in range(K)]
    off = np.concatenate([[0], np.cumsum([M * n for n in n_t])])
    g = np.zeros((M, len(local_types)), dtype=np.int64)
    pos = np.zeros((M * len(local_types), 2))
    for r in range(M):
        ox, oy = (r % side) * spacing, (r // side) * spacing
        rank = [0] * K
        for k, (p, t) in enumerate(zip(local_pos, local_types)):
            gi = off[t] + r * n_t[t] + rank[t]
            rank[t] += 1
            g[r, k] = gi
            pos[gi] = (p[0] + ox, p[1] + oy)
    return pos, side * spacing, g


def _adv_args(sim):
    c = sim.cells
    return (sim.pos, sim.pos_new, sim.types, sim.bonds, sim.F, sim.E, sim.F_new, sim.E_new, sim.T_old, sim.cls_old,
            sim.valence, sim.eps, sim.Btab, sim.lam, sim.P, sim.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms,
            c.cell_fill, sim.vents, sim.vent_class, np.uint64(sim.mk[0]), np.uint64(sim.mk[1]),
            np.int64(sim.integrator), sim.keys, sim.Q, sim.Qc, sim.R, sim.Rc, sim.S, sim.Sc, sim.form_cnt,
            sim.break_cnt, sim.swap_cnt, sim.totals, sim.buf, np.int64(sim.bn), sim.kappa, sim.bc0, sim.bs0,
            sim.kbuf, sim.e, sim.Estar, sim.xkeys, sim.xflip_cnt, sim.xform_cnt, sim.xbreak_cnt, sim.xtotals,
            sim.dG)


@njit(cache=False)
def _occupancy(nsteps, step0, gi, gj, ga, bonds, e, occ, args):
    """Advance the real oracle step (simulation.advance, positions frozen) nsteps times and add, per
    replica r, one count to occ[r, code] for the state after each step (code: bonded local pairs, then
    local e bits)."""
    M = gi.shape[0]
    npair = gi.shape[1]
    nat = ga.shape[1]
    for s in range(nsteps):
        _advance_kernel(1, step0 + s, False, *args)
        for r in range(M):
            code = 0
            for k in range(npair):
                if is_bonded(bonds, gi[r, k], gj[r, k]):
                    code |= 1 << k
            for k in range(nat):
                if e[ga[r, k]]:
                    code |= 1 << (npair + k)
            occ[r, code] += 1


def _sample(sim, g, local_pairs, states, nsteps, burn):
    """Per-replica occupancy fractions of the enumerated states (exact replica independence -> SE from the
    spread over replicas)."""
    gi = np.ascontiguousarray(g[:, [p[0] for p in local_pairs]])
    gj = np.ascontiguousarray(g[:, [p[1] for p in local_pairs]])
    nat = g.shape[1]
    npair = len(local_pairs)
    occ = np.zeros((g.shape[0], 1 << (npair + nat)), dtype=np.int64)
    with _one_thread():
        _occupancy(burn, sim.step, gi, gj, g, sim.bonds, sim.e, occ, _adv_args(sim))
        sim.step += burn
        occ[:] = 0
        _occupancy(nsteps, sim.step, gi, gj, g, sim.bonds, sim.e, occ, _adv_args(sim))
        sim.step += nsteps
    pidx = {p: k for k, p in enumerate(local_pairs)}
    codes = []
    for bs, e in states:
        cde = sum(1 << pidx[p] for p in bs) + sum(1 << (npair + k) for k in range(nat) if e[k])
        codes.append(cde)
    assert np.all(occ[:, codes].sum(1) == nsteps), "a state outside the enumeration was visited"
    return occ[:, codes] / nsteps


def _sampled_vs_exact(f, pi, alt, nsteps):
    """TVD of the replica-mean occupancy against π, its noise scale, and the power against an alternative
    stationary law `alt` (from a perturbed, non-detailed-balance kernel)."""
    M = f.shape[0]
    mean = f.mean(0)
    se = f.std(0, ddof=1) / math.sqrt(M)
    se = np.maximum(se, np.sqrt(pi * (1.0 - pi) / (M * nsteps)))   # floor for never-visited states
    tvd = 0.5 * float(np.abs(mean - pi).sum())
    noise = float(np.sum(0.5 * se * math.sqrt(2.0 / math.pi)))   # E TVD of pure noise
    tvd_alt = 0.5 * float(np.abs(alt - pi).sum())
    well = pi * M * nsteps > 200                                 # z only where SE estimates are reliable
    z = np.abs(mean - pi)[well] / se[well]
    return tvd, noise, tvd_alt, float(z.max())


@pytest.mark.parametrize("arm", ["A", "F"])
def test_m2_sampled_real_sweep_locked_swap(arm):
    """M2 on the real §6.2 sweep (Philox draws, sequential reference): 400 independent replicas of the
    3-atom system; state occupancy -> Boltzmann. Power: the swap_broken_only error shifts the stationary
    law by a TVD ≥ 10× the tolerance."""
    M = 400
    pos, L, g = _replicas(POS3, [0, 1, 2], M)
    sim = _lsim(positions=pos.tolist(), chem=_chem3(M), L=L, arm=arm, **PHYS3)
    one = _lsim(positions=POS3, chem=_chem3(), L=12.0, arm=arm, **PHYS3)
    out = _lock_check(one, CHI3, 3.0, arm, 1.0, with_x=False)
    bad = _lock_check(one, CHI3, 3.0, arm, 1.0, with_x=False, perturb="swap_broken_only")
    f = _sample(sim, g, [(0, 1), (0, 2), (1, 2)], out["states"], nsteps=6000, burn=500)
    tvd, noise, tvd_alt, zmax = _sampled_vs_exact(f, out["pi"], bad["stationary_ref"], 6000)
    print(f"arm {arm}: TVD {tvd:.5f}, noise {noise:.5f}, perturbed-law TVD {tvd_alt:.4f}, max |z| {zmax:.2f}, "
          f"pi {np.round(out['pi'], 4)}, swaps {sim.totals[T_SWAP]}")
    assert tvd < 3 * noise + 1e-4 and zmax < 4.5
    assert tvd_alt > 10 * (3 * noise + 1e-4)
    assert sim.totals[T_SWAP] > 5000 and sim.ledger_check()["ledger_ok"]


# =============================================================== M6/M7. 4 atoms, excitation on, both arms

# POS4 of test_excitation (types 0, 0, 0, 1; valence 2, 1); every pair within r_react and every pair midpoint
# has the two other atoms within r_cat. χ0 + χ1 = 0: the 0–1 pairs are locked; 0–0 and 1–1 are not.
# λ = 2 for every catalyst/pair except λ_0(0, 1) = 3.5 (> κ0, Track A): pair Λ ∈ {4, 5.5, 7} and the
# Swap terms carry a single catalyst with λ up to 3.5, so the arm F cap engages in both.
POS4 = [[3.0, 3.0], [4.0, 3.0], [4.1, 4.05], [2.95, 4.0]]
POS4_WRAPPED = [[(x - 3.5) % 12.0, (y - 3.5) % 12.0] for x, y in POS4]
CHI4 = [1.3, -1.3]
PHYS4 = dict(p_att=0.2, p_x=0.2, G0=1.5, G0s=1.0, G_x=2.0, G1=3.0)


def _chem4(M=1):
    lam = np.full((2, 2, 2), 2.0)
    lam[0, 0, 1] = lam[0, 1, 0] = 3.5
    return {"designed": {"valence": [2, 1], "counts": [3 * M, M], "Estar": [1.2, 0.7], "chi": CHI4, "lam": lam.tolist(),
                         "traits": {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [0.8, 0.8]},
                         "label": "ADR-0023 M6/M7"}}


def _m6_sim(arm, geometry, Tv=1.0):
    vents = [] if Tv == 1.0 else [{"x": 5.0, "y": 5.0, "R": 50.0, "T": Tv}]
    return _lsim(positions=POS4 if geometry == "plain" else POS4_WRAPPED, chem=_chem4(), L=12.0, vents=vents,
                 law_x=True, arm=arm, **PHYS4)


@pytest.mark.parametrize("geometry", ["plain", "wrapped"])
@pytest.mark.parametrize("arm", ["A", "F"])
def test_m6_arm_F_cap_keeps_exact_detailed_balance(arm, geometry):
    """M6 (+ the exact half of M7): 4 atoms, every (bonds, e) state, §6.2 sweep with locked pairs and the §6.7
    channel. Oracle barrier code = reference to 1e-12; π = Boltzmann on U_total is per-visit detailed
    balanced and THE stationary law, for arm A and arm F, with the cap engaged in pair and Swap Λ terms,
    on a torus-straddling copy too (minimum image in every midpoint). The arms give different kernels."""
    sim = _m6_sim(arm, geometry, Tv=1.0 if geometry == "plain" else 2.5)
    out = _lock_check(sim, CHI4, PHYS4["G1"], arm, 1.0 if geometry == "plain" else 2.5, with_x=True)
    print(arm, geometry, out["n_states"], out["n_transitions"], out["G_values"], out["db_kernel"], out["eig_kernel"])
    _assert_exact(out)
    assert out["pair_over_cap"] and out["swap_over_cap"]
    assert out["n_transitions"] > 1000 and out["n_locked_swap"] > 100
    other = _lock_check(_m6_sim("F" if arm == "A" else "A", geometry), CHI4, PHYS4["G1"], "F" if arm == "A" else "A",
                        1.0, with_x=True)
    assert out["G_values"] != other["G_values"]


@pytest.mark.parametrize("arm", ["A", "F"])
def test_m7_sampled_boltzmann_coupled_channel_and_locks(arm):
    """M7 on the real code: §6.2 sweep with the locked X–A pair + §6.7 channel, 400 independent replicas of
    the 3-atom system with excitation on (32 (bonds, e) states); the joint occupancy matches Boltzmann on
    U_total. Power: the swap_broken_only error shifts the stationary law by ≥ 5× the tolerance. Locked Forms,
    Swaps that break and form X–A, and coupled moves all occur. (The 4-atom system, where the arm F cap also
    acts on Swap terms, is checked exactly in M6: sampling its 240 states has too little power per second.)"""
    M = 400
    pos, L, g = _replicas(POS3, [0, 1, 2], M)
    sim = _lsim(positions=pos.tolist(), chem=_chem3(M), L=L, law_x=True, arm=arm, **PHYS3X)
    one = _lsim(positions=POS3, chem=_chem3(), L=12.0, law_x=True, arm=arm, **PHYS3X)
    out = _lock_check(one, CHI3, 3.0, arm, 1.0, with_x=True)
    _assert_exact(out)
    bad = _lock_check(one, CHI3, 3.0, arm, 1.0, with_x=True, perturb="swap_broken_only")
    f = _sample(sim, g, [(0, 1), (0, 2), (1, 2)], out["states"], nsteps=20000, burn=1000)
    tvd, noise, tvd_alt, zmax = _sampled_vs_exact(f, out["pi"], bad["stationary_ref"], 20000)
    locked_swaps = int(sim.swap_cnt[0, 1, 2].sum() + sim.swap_cnt[2, 0, 1].sum() + sim.swap_cnt[1, 0, 2].sum()
                       + sim.swap_cnt[2, 1, 0].sum())
    print(f"arm {arm}: TVD {tvd:.5f}, noise {noise:.5f}, perturbed TVD {tvd_alt:.4f}, max |z| {zmax:.2f}, "
          f"states {len(out['states'])}, X–A forms {sim.form_cnt[0, 1].sum()}, locked swaps {locked_swaps}, "
          f"coupled {sim.xtotals[X_CFORM]}/{sim.xtotals[X_CBREAK]}")
    assert tvd < 3 * noise and zmax < 4.5
    assert tvd_alt > 5 * 3 * noise
    assert sim.form_cnt[0, 1].sum() > 1000 and locked_swaps > 1000
    assert sim.xtotals[X_CFORM] > 1000 and sim.xtotals[X_CBREAK] > 1000
    assert sim.ledger_check()["ledger_ok"]


# =============================================================== M5. barrier symmetry under reversal

@pytest.mark.parametrize("arm", ["A", "F"])
def test_m5_barrier_symmetry_random_configurations(arm):
    """M5: on dense random configurations (torus, K = 3, locks from χ, random λ up to 3.5 > κ0), every Swap
    barrier equals the reverse Swap's bit for bit, every Form/Break barrier is symmetric in (i, j), and both
    equal the reference formula to 1e-12. The cases include clamped barriers, capped Λ terms (arm F), and
    Swaps whose lock comes from the broken bond, from the formed bond, and from neither."""
    rng = np.random.default_rng(23)
    chi = [0.4, -0.4, 2.0]
    stats = dict(n_swap=0, clamp=0, cap=0, lock_broken=0, lock_formed=0, unlocked=0, n_pair=0)
    for trial in range(5):
        lam = rng.uniform(0.0, 3.5, size=(3, 3, 3)) * (rng.uniform(size=(3, 3, 3)) < 0.3)
        lam = 0.5 * (lam + lam.transpose(0, 2, 1))
        chem = {"designed": {"valence": [2, 2, 2], "counts": [24, 24, 12], "eps": np.zeros((3, 3)).tolist(),
                             "B": np.zeros((3, 3)).tolist(), "lam": lam.tolist(), "chi": chi, "label": "M5"}}
        sim = _lsim(positions=rng.uniform(0.0, 10.0, size=(60, 2)).tolist(), chem=chem, L=10.0, arm=arm,
                    G1=3.0)                                              # §9 G0 = 4, G0s = 3
        ref = _LockRef(sim, chi, 3.0, arm)
        c = sim.cells
        args = (sim.pos, sim.types, sim.lam, sim.dG, sim.P, sim.L, c.nc, c.cell_start, c.cell_atoms)
        for b in range(sim.N):
            NB = _nb(sim, b)
            for j in NB:
                G = pair_barrier(b, j, *args)
                assert G == pair_barrier(j, b, *args)
                assert abs(G - ref.pair_G(b, j, True)) < 1e-12
                stats["n_pair"] += 1
            for a, cc in itertools.permutations(NB, 2):
                G = swap_barrier(a, b, cc, *args)
                assert G == swap_barrier(cc, b, a, *args)
                assert abs(G - ref.swap_G(a, b, cc)) < 1e-12
                stats["n_swap"] += 1
                stats["clamp"] += G == 0.0
                stats["cap"] += max(ref.lam_sum(a, b, (cc,)), ref.lam_sum(b, cc, (a,))) > ref.k0
                dab, dbc = ref.dG(a, b), ref.dG(b, cc)
                stats["lock_broken" if dab > dbc + 1 else "lock_formed" if dbc > dab + 1 else "unlocked"] += 1
    print(arm, stats)
    assert stats["n_swap"] > 3000 and all(v > 50 for v in stats.values())
    assert stats["clamp"] < 0.6 * stats["n_swap"]                # mostly unclamped barriers are compared


def test_m5_adr_barrier_numbers_at_section9_constants():
    """The ADR's numbers at the §9 constants (G0 = 4, G0s = 3, G1 = 9, κ0 = 3): a fully locked pair has
    Form/Break G‡ = 13; next to one aligned catalyst (λ = κ0) 10 in both arms; next to Λ = 8 (R1 tail)
    5 in arm A and 10 in arm F; a Swap breaking it 12 − mean Λ_eff (arm A 4 at Λ = 8 on both terms,
    arm F 9). The §6.7 coupled barrier ignores the lock: G_x − Λ̂ = 7."""
    from ark_oracle.excitation import catalysis_max
    # a (X) at (0, 0), b (A) at (1, 0), c (A) at (1.6, 0.9); catalysts of type C on the X–A pairs
    base = [[5.0, 5.0], [6.0, 5.0], [6.6, 5.9]]   # a–b midpoint (5.5, 5), b–c midpoint (6.3, 5.45)
    for n_cat, lamv, wantA, wantF, swapA, swapF in ((0, 3.0, 13.0, 13.0, 12.0, 12.0), (1, 3.0, 10.0, 10.0, None, None),
                                                    (2, 4.0, 5.0, 10.0, 4.0, 9.0)):
        for arm, want, wswap in (("A", wantA, swapA), ("F", wantF, swapF)):
            # catalysts above and below the a–b midpoint, ≥ r_react from a, b, c
            # catalysts ≥ r_react from a, b, c; for n_cat = 2 within r_cat of both Swap midpoints
            cats = [[5.5, 6.75]] if n_cat == 1 else [[5.9, 3.6], [5.7, 6.8]][:n_cat]
            lam = np.zeros((3, 3, 3))
            lam[2, 0, 1] = lam[2, 1, 0] = lam[2, 1, 1] = lamv
            chem = {"designed": {"valence": [1, 2, 1], "counts": [1, 2, n_cat], "eps": np.zeros((3, 3)).tolist(),
                                 "B": np.zeros((3, 3)).tolist(), "lam": lam.tolist(), "chi": [0.3, -0.3, 1.5],
                                 "Estar": [5.0, 5.0, 5.0], "label": "ADR numbers"}}
            sim = _lsim(positions=base + cats, chem=chem, L=12.0, arm=arm, law_x=True)
            assert sim.phys.G1 == 9.0 and sim.dG[0, 1] == 9.0 and sim.phys.G_x == 10.0
            c = sim.cells
            args = (sim.pos, sim.types, sim.lam, sim.dG, sim.P, sim.L, c.nc, c.cell_start, c.cell_atoms)
            G = pair_barrier(0, 1, *args)
            Lam = catalysis_pair(0, 1, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms, 2.0, -1)
            print(arm, n_cat, "Λ", Lam, "G‡", G, "Swap", swap_barrier(0, 1, 2, *args))
            assert Lam == n_cat * lamv
            assert abs(G - want) < 1e-12
            if wswap is not None:
                # Swap a–b + c -> a + b–c: breaks the locked X–A (0–1), forms A–A (1–2, unlocked)
                assert abs(swap_barrier(0, 1, 2, *args) - wswap) < 1e-12
            if n_cat == 1:
                lh = catalysis_max(0, 1, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms, 2.0)
                assert sim.phys.G_x - lh == 7.0


# =============================================================== M4. ledger over Form -> coupled Break -> Flip

def test_m4_ledger_form_coupled_break_flip_cycle():
    """M4. (a) Frozen locked, endergonic pair X–A (B = +1, E*_X = 3 ≥ B): the cycle plain Form -> coupled Break
    (X excited) -> Flip down returns to the start state; the three heat bookings sum to 0 (|err| < 1e-12),
    Σ_env is unchanged and U_total closes. (b) Moving, vent-driven runs with locks (both arms) and the channel:
    the §8.3 identity on U_total closes at every check while locked pairs form, break and swap."""
    chem = {"designed": {"valence": [1, 1], "counts": [1, 1], "eps": np.zeros((2, 2)).tolist(),
                         "B": [[0.0, 1.0], [1.0, 0.0]], "chi": [0.2, -0.2], "Estar": [3.0, 20.0],
                         "label": "M4 locked pair"}}
    found = 0
    for seed in range(1, 80):
        sim = _lsim(positions=[[3.0, 3.0], [4.05, 3.0]], chem=chem, L=10.0, run_seed=seed, law_x=True,
                    p_att=0.2, p_x=0.2, G0=0.0, G1=2.0, G_x=1.0)
        assert sim.dG[0, 1] == 2.0
        U0, q0, s0 = sim.recompute_U(), float(sim.Q.sum()), float(sim.S[0])
        with _one_thread():
            for _ in range(20000):
                sim.advance(1, do_move=False)
                if sim.e[0] == 0 and sim.bonds[0, 0] < 0 and (sim.totals[T_FORM] or sim.xtotals[X_CFORM]):
                    break
        ev = (int(sim.totals[T_FORM]), int(sim.xtotals[X_CBREAK]), int(sim.xflip_cnt[0, 1]),
              int(sim.totals[T_BREAK]), int(sim.xtotals[X_CFORM]), int(sim.xflip_cnt[0, 0]), int(sim.totals[T_SWAP]))
        if ev != (1, 1, 1, 0, 0, 0, 0):
            continue                                            # another path: next seed
        found += 1
        assert abs(float(sim.Q.sum()) - q0) < 1e-12
        assert abs(float(sim.S[0]) - s0) < 1e-12                # T = T0 = 1
        assert abs(sim.recompute_U() - U0) < 1e-12
        assert sim.ledger_check()["ledger_ok"]
        if found >= 3:
            break
    assert found >= 3
    # (b) driven, moving
    chem2 = {"designed": {"valence": [2, 2], "counts": [150, 150], "Estar": [2.0, 2.5], "chi": [1.0, -1.0],
                          "traits": {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [1.7, 1.7]},
                          "label": "M4 driven"}}
    for arm in ("A", "F"):
        sim = _lsim(N=300, chem=chem2, run_seed=5, vents=[{"x": 13.0, "y": 13.0, "R": 7.0, "T": 3.0}], law_x=True,
                    arm=arm, G_x=3.0, G1=3.0)
        for _ in range(8):
            sim.advance(400)
            chk = sim.ledger_check()
            assert chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"], chk
        locked_forms = int(sim.form_cnt[0, 1].sum())
        locked_swaps = sum(int(sim.swap_cnt[ta, tb, tc].sum()) for ta, tb, tc in itertools.product(range(2), repeat=3)
                           if {ta, tb} == {0, 1} or {tb, tc} == {0, 1})
        print(arm, "locked forms", locked_forms, "breaks", int(sim.break_cnt[0, 1].sum()), "locked swaps", locked_swaps,
              "coupled", sim.xtotals[X_CFORM], "ledger error", chk["ledger_error"])
        assert locked_forms > 50 and sim.break_cnt[0, 1].sum() > 50 and locked_swaps > 10
        assert sim.xtotals[X_CFORM] > 50


# =============================================================== M8–M10. rates (exact exposures)

def _motif_sim(local_pos, local_types, M, chem_kw, arm="A", law_x=False, **phys):
    pos, L, g = _replicas(local_pos, local_types, M)
    K = max(local_types) + 1
    counts = [M * local_types.count(t) for t in range(K)]
    chem = {"designed": dict(chem_kw, counts=counts, label="ADR-0023 rate motif")}
    sim = _lsim(positions=pos.tolist(), chem=chem, L=L, arm=arm, law_x=law_x, **phys)
    return sim, g


def _set_bonds(sim, pairs):
    for i, j in pairs:
        for a, b in ((i, j), (j, i)):
            row = sorted([x for x in sim.bonds[a] if x >= 0] + [b])
            sim.bonds[a, :len(row)] = row
    sim._refresh()
    _reset_U0(sim)


def _poisson_ok(n, lam, k=4.0):
    return abs(n - lam) < k * math.sqrt(lam)


@pytest.mark.parametrize("case", ["bare", "crowd-A", "crowd-F"])
def test_m8_locked_bond_break_rate_matches_barrier(case):
    """M8 (Break): isolated, frozen X–A pairs at r = r0 (B = −1, ε = 0, so ΔE_Break = +1), fully locked
    (ΔG = G1 = 3). |N| = 1 for both atoms, so per bonded pair per step
      Break hazard = p_att·e^{−(1 + G‡)},  Form hazard (unbonded) = p_att·e^{−G‡},
      G‡ = max(0, G0 + ΔG − Λ_eff). 'bare': G0 = 1, G‡ = 4. 'crowd': G0 = 3 and two catalysts (λ = 2.5 each,
    Λ = 5 > κ0) at (0.5, ±1.6), within r_cat of the midpoint but beyond r_react of X and A: arm A G‡ = 1, arm F
    G‡ = 3 (G0 = 3 keeps the within-step re-formation, which the step-start exposure misses, below 1 %).
    Lifetime = 1/hazard."""
    crowd = case != "bare"
    arm = case[-1] if crowd else "A"
    lp = [[0.0, 0.0], [1.0, 0.0]] + ([[0.5, 1.6], [0.5, -1.6]] if crowd else [])
    lt = [0, 1] + ([2, 2] if crowd else [])
    K = 3 if crowd else 2
    lam = np.zeros((K, K, K))
    if crowd:
        lam[2, 0, 1] = lam[2, 1, 0] = 2.5
    B = np.zeros((K, K))
    B[0, 1] = B[1, 0] = -1.0
    M = 400 if not crowd else 200
    sim, g = _motif_sim(lp, lt, M, dict(valence=[1] * K, eps=np.zeros((K, K)).tolist(), B=B.tolist(),
                                        lam=lam.tolist(), chi=[0.5, -0.5] + ([2.0] if crowd else [])),
                        arm=arm, G0=3.0 if crowd else 1.0, G1=3.0)
    X, A = g[:, 0], g[:, 1]
    _set_bonds(sim, zip(X, A))
    Gs = 4.0 if not crowd else (1.0 if arm == "A" else 3.0)
    nsteps = 5000 if not crowd else 2500
    expo_b = 0
    with _one_thread():
        for _ in range(nsteps):
            expo_b += int(np.count_nonzero(sim.bonds[X, 0] == A))
            sim.advance(1, do_move=False)
    expo_f = M * nsteps - expo_b
    pa = sim.phys.p_att_eff
    nb, nf = int(sim.break_cnt[0, 1].sum()), int(sim.form_cnt[0, 1].sum())
    lam_b, lam_f = pa * math.exp(-(1.0 + Gs)) * expo_b, pa * math.exp(-Gs) * expo_f
    life = sim.phys.dt / (pa * math.exp(-(1.0 + Gs)))
    print(f"{case}: G‡ {Gs}; breaks {nb} vs {lam_b:.0f}, forms {nf} vs {lam_f:.0f}; lifetime {life:.3f} τ "
          f"(measured {sim.phys.dt * expo_b / max(nb, 1):.3f} τ)")
    assert nb > 300 and nf > 300
    assert _poisson_ok(nb, lam_b) and _poisson_ok(nf, lam_f)
    assert sim.totals[T_SWAP] == 0 and sim.ledger_check()["ledger_ok"]


@pytest.mark.parametrize("locked", [True, False])
def test_m8_swap_rate_includes_max_lock(locked):
    """M8 (Swap): a (type A) – b (type B) bonded, c (type C) free, on a line at r = 1 (a–c at 2 > r_react).
    Only b's visit can Swap (pick a from D_b, c from N_b = {a, c}: ½), so per motif per step
      a–b + c -> a + b–c  and the reverse both have hazard p_att·½·½·e^{−(G0s + max(ΔG_AB, ΔG_BC))}
    (B_AB = B_BC = −1, ε = 0: ΔE = 0; no catalysts). Locked A–B: the lock enters both directions (the
    reverse Swap FORMS the locked bond); unlocked twin: e^{G1} faster."""
    lp = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]
    B = np.zeros((3, 3))
    B[0, 1] = B[1, 0] = B[1, 2] = B[2, 1] = -1.0
    chi = [0.5, -0.5, 2.5] if locked else [0.5, 1.5, 2.5]
    M = 300
    sim, g = _motif_sim(lp, [0, 1, 2], M, dict(valence=[1, 1, 1], eps=np.zeros((3, 3)).tolist(), B=B.tolist(),
                                               chi=chi), p_att=0.2, G0=2.0, G0s=1.0, G1=3.0)
    lock = max(sim.dG[0, 1], sim.dG[1, 2])
    assert (abs(lock - 3.0) < 1e-12) if locked else lock < 1e-9
    a, b, c = g[:, 0], g[:, 1], g[:, 2]
    _set_bonds(sim, zip(a, b))
    nsteps = 4500 if locked else 1000
    ex_f = ex_r = 0
    with _one_thread():
        for _ in range(nsteps):
            ex_f += int(np.count_nonzero((sim.bonds[b, 0] == a) & (sim.bonds[c, 0] < 0)))
            ex_r += int(np.count_nonzero((sim.bonds[b, 0] == c) & (sim.bonds[a, 0] < 0)))
            sim.advance(1, do_move=False)
    h = sim.phys.p_att_eff * 0.25 * math.exp(-(1.0 + lock))
    nf, nr = int(sim.swap_cnt[0, 1, 2].sum()), int(sim.swap_cnt[2, 1, 0].sum())
    print(f"locked={locked}: forward {nf} vs {h * ex_f:.0f}, reverse {nr} vs {h * ex_r:.0f}")
    assert nf > 300 and nr > 300
    assert _poisson_ok(nf, h * ex_f) and _poisson_ok(nr, h * ex_r)
    assert sim.totals[T_SWAP] == nf + nr and sim.ledger_check()["ledger_ok"]


@pytest.mark.parametrize("Es", [3.0, 5.0])
def test_m9_estar_below_B_control_decays_at_coupled_rate(Es):
    """M9 at the §9 constants (G0 = 4, G1 = 9, G_x = 10, κ0 = 3; p_att = p_x = 0.2 for counts): frozen locked,
    endergonic X–A (B = +4) next to one aligned catalyst (λ_C = κ0 at (0.5, 1.6)). Plain Break: G‡ = 13 − 3 = 10
    (downhill), hazard p_att·e^{−10}. Coupled Break by X (ground): ΔE = −B + E*, G‡ = G_x − Λ̂ = 7, hazard
    p_x·½·e^{−(max(0, E* − B) + 7)}. E* = 3 < B is the R2 control: downhill, the bond lives only
    ~e^7/(20–50) τ ≈ 22–55 τ at p = 0.1 (no storage). E* = 5 ≥ B: e^{E*−B} slower. A's E* = 50 (inert)."""
    lp = [[0.0, 0.0], [1.0, 0.0], [0.5, 1.6]]
    lam = np.zeros((3, 3, 3))
    lam[2, 0, 1] = lam[2, 1, 0] = 3.0
    B = np.zeros((3, 3))
    B[0, 1] = B[1, 0] = 4.0
    M = 1000
    sim, g = _motif_sim(lp, [0, 1, 2], M, dict(valence=[1, 1, 1], eps=np.zeros((3, 3)).tolist(), B=B.tolist(),
                                               lam=lam.tolist(), chi=[0.5, -0.5, 2.0], Estar=[Es, 50.0, 50.0]),
                        law_x=True, p_att=0.2, p_x=0.2)
    assert sim.dG[0, 1] == 9.0 and sim.phys.G0 == 4.0 and sim.phys.G_x == 10.0
    X, A = g[:, 0], g[:, 1]
    _set_bonds(sim, zip(X, A))
    nsteps = 6000
    ex_cb = ex_b = 0
    with _one_thread():
        for _ in range(nsteps):
            bonded = sim.bonds[X, 0] == A
            ex_b += int(np.count_nonzero(bonded))
            ex_cb += int(np.count_nonzero(bonded & (sim.e[X] == 0)))
            sim.advance(1, do_move=False)
    h_cb = sim.p_x * 0.5 * math.exp(-(max(0.0, Es - 4.0) + 7.0))
    h_b = sim.phys.p_att_eff * math.exp(-10.0)
    ncb, nb = int(sim.xbreak_cnt[0, 1].sum()), int(sim.break_cnt[0, 1].sum())
    life_c = sim.phys.dt / (0.05 * math.exp(-(max(0.0, Es - 4.0) + 7.0)))        # at p = k_att·Δt = 0.1
    life = 1.0 / (1.0 / life_c + 0.1 * math.exp(-10.0) / sim.phys.dt)
    print(f"E* = {Es}: coupled Breaks {ncb} vs {h_cb * ex_cb:.0f}, plain Breaks {nb} vs {h_b * ex_b:.0f}; "
          f"lifetime at p = 0.1: {life_c:.1f} τ against coupled Break, {life:.1f} τ overall")
    assert ncb > (350 if Es < 4 else 120)
    assert _poisson_ok(ncb, h_cb * ex_cb) and _poisson_ok(nb, h_b * ex_b)
    assert int(sim.xbreak_cnt[1:].sum()) == 0                   # only carriers were excited by a Break
    if Es < 4:
        assert 20.0 < life_c < 60.0                             # the ADR number e^7/(20–50) τ
    assert sim.ledger_check()["ledger_ok"]


def test_m10_formation_contrast_coupled_vs_ordinary():
    """M10: frozen X (excited at start) and A at r = r0, unbonded, locked (G0 = 1, G1 = 5: G0(a, b) = 6),
    B = +1, E*_X = 2 ≥ B, G_x = 3, no catalysts, p_att = p_x = 0.2. Per motif per step:
      ordinary Form (either atom, unbonded)        p_att·e^{−(B + G0(a, b))}  = 0.2·e^{−7}
      coupled Form (X excited, unbonded)           p_x·½·e^{−(max(0, B − E*) + G_x)} = 0.1·e^{−3}
    so the carrier forms the locked bond ½·e^{G0(a, b) + B − G_x} ≈ 27× faster (ADR: e^{G0(a,b) − G_x}·...).
    The coupled rate does not depend on the lock: the G1 = 2 twin has the same coupled hazard and an
    e^{5 − 2} faster ordinary Form. (G1 = 2, not 0: a fast ordinary Form would bias the step-start exposure
    of the coupled move, which runs later in the same step.)"""
    res = {}
    for G1 in (5.0, 2.0):
        lp = [[0.0, 0.0], [1.0, 0.0]]
        B = [[0.0, 1.0], [1.0, 0.0]]
        M = 500
        sim, g = _motif_sim(lp, [0, 1], M, dict(valence=[1, 1], eps=np.zeros((2, 2)).tolist(), B=B,
                                                chi=[0.5, -0.5], Estar=[2.0, 50.0]),
                            law_x=True, p_att=0.2, p_x=0.2, G0=1.0, G1=G1, G_x=3.0)
        X, A = g[:, 0], g[:, 1]
        sim.e[X] = 1
        _reset_U0(sim)
        nsteps = 4000 if G1 == 5.0 else 1500
        ex_c = ex_p = 0
        with _one_thread():
            for _ in range(nsteps):
                free = (sim.bonds[X, 0] < 0) & (sim.bonds[A, 0] < 0)
                ex_p += int(np.count_nonzero(free))
                ex_c += int(np.count_nonzero(free & (sim.e[X] == 1)))
                sim.advance(1, do_move=False)
        h_c = sim.p_x * 0.5 * math.exp(-3.0)
        h_p = sim.phys.p_att_eff * math.exp(-(1.0 + 1.0 + G1))
        nc, npl = int(sim.xform_cnt[0, 1].sum()), int(sim.form_cnt[0, 1].sum())
        res[G1] = (nc / ex_c, npl / ex_p)
        print(f"G1 = {G1}: coupled Forms {nc} vs {h_c * ex_c:.0f}, ordinary Forms {npl} vs {h_p * ex_p:.0f}; "
              f"contrast measured {res[G1][0] / res[G1][1]:.1f}, predicted {h_c / h_p:.1f}")
        assert nc > 300 and npl > 100
        assert _poisson_ok(nc, h_c * ex_c) and _poisson_ok(npl, h_p * ex_p)
        assert sim.ledger_check()["ledger_ok"]
    assert res[5.0][0] / res[5.0][1] > 10.0                     # the carrier route dominates for the locked pair
    assert abs(math.log(res[2.0][1] / res[5.0][1]) - 3.0) < 0.3  # ordinary Form: e^{ΔG1} slower
    assert abs(res[2.0][0] / res[5.0][0] - 1.0) < 0.1           # coupled Form: unchanged by the lock
