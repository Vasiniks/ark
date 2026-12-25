"""ADR-0024 light law (accepted with ADR-0025 arm F, spec v0.6): light. The §6.7 Flip is accepted at a uniform light
temperature T_L instead of T(x_b), and its heat is booked to its own "light" ledger line Q_L, with the
entropy term −Q_L/T_L (review R1). Tests of the ADR test plan and review R2/R3:

  1. nesting (R2): light off is the v0.4 code bit for bit (positions, bonds, e, F, E, every ledger
     accumulator, event counters; hashes recorded from the unmodified v0.4 code at commit 8164075,
     darwin-arm64), with vents, the excitation law and the kinetic lock on; light needs the excitation
     law; spec label v0.6 with the lock and arm F, else v0.5-draft; run outputs and the engine export carry the light line and flag;
  2. equilibrium (R2, R8): light on with T_L = T everywhere is equilibrium at one temperature: at
     T_L = T0 = 1 with no vents the trajectory is the light-off one bit for bit (only the Flip heat
     moves to the light line); the real kernel samples Boltzmann on U_total (frozen 4-atom system);
     a uniform T = T_L = 2 world relaxes to 1/(1 + e^{E*/T}) per type with zero net flux;
  3. dilute gas: at T_L = 3 and T = 1 the stationary excited fraction per type is 1/(1 + e^{E*_t/T_L});
  4. ledger (R3): U_total(t) − U_total(0) = Q_cold + Q_hot + Q_L + R to 1e-9·max(1, |U|) over a driven
     light-on run, and over an explicit closed cycle Flip up at T_L -> coupled Form at T(midpoint) ->
     plain Break -> motion, with T_L ≠ T(midpoint);
  5. entropy: Σ_env ≥ 0 on average in light-on runs (with and without vents).
"""
import hashlib
import json
import math
import pathlib
import sys

import numba
import numpy as np
import pytest

from ark_oracle.config import (P_TL, SPEC_VERSION, SPEC_VERSION_EXCITATION, SPEC_VERSION_LIGHT,
                               SPEC_VERSION_LOCK_A, SPEC_VERSION_V06, RunConfig, spec_version_for)
from ark_oracle.excitation import X_CBREAK, X_CFORM
from ark_oracle.reactions import T_BREAK, T_FORM
from ark_oracle.simulation import Simulation
from conftest import full_state, here
from test_excitation import CHEM4, POS4, _bond_states, _one_thread, _Ref

VENT = [{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}]


def _full_hash(sim):
    st = full_state(sim)
    m = hashlib.sha256()
    for k in sorted(st):
        m.update(k.encode())
        m.update(np.ascontiguousarray(st[k]).tobytes())
    return m.hexdigest()


def _cfg(N=400, chem=None, run_seed=11, vents=(), light=False, lock=False, L=None, density=0.4, **phys):
    return RunConfig(N=N, L=L, density=density, run_seed=run_seed, chemistry=chem or {"seed": 2},
                     vents=list(vents), physics_overrides=phys, law_excitation=True, law_kinetic_lock=lock,
                     law_light=light)


def _check(sim):
    chk = sim.ledger_check()
    assert chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"], chk
    return chk


# =============================================================== 1. nesting (§7.4, R2)

# v0.4 code (commit 8164075, before the ADR-0024 port): N = 400, run seed 11, the vent above, excitation
# law on with G_x = 4, kinetic lock on (G1 = 9, arm A), 600 steps. Full-state hash (pos, bonds, F, E, Q,
# Qc, R, Rc, S, Sc, §6.2 and §6.7 event counters, e, E*).
V04_FULL = {2: "0a2f99f7fe8f48704a52ecc1d7450b173f4eeaa3351d470c85c9f6df9c584dea",
            7: "45fe7c2e84e1747e55dde6c177eed02e97de66c787b811b98635ef45b44e4341"}


@pytest.mark.parametrize("seed", [2, 7])
def test_nesting_light_off_bit_identical_to_v04(seed):
    """R2: light off reproduces the v0.4 full state bit for bit, accumulators included (the light line
    does not exist: Q has the bath classes only). Non-vacuous: light on (T_L = 3) changes the state."""
    off = Simulation(_cfg(chem={"seed": seed}, vents=VENT, lock=True, G_x=4.0))
    assert not off.law_light and off.P[P_TL] == 0.0 and off.light_slot is None
    assert len(off.Q) == len(off.class_T) == 2
    off.advance(600)
    assert off.xflip_cnt.sum() > 50                              # the Flip was active
    assert _full_hash(off) == here(V04_FULL[seed])
    on = Simulation(_cfg(chem={"seed": seed}, vents=VENT, lock=True, light=True, G_x=4.0))
    assert on.law_light and on.P[P_TL] == 3.0 and on.light_slot == 2 and len(on.Q) == 3
    on.advance(600)
    assert not np.array_equal(on.e, off.e) and on.Q[2] != 0.0
    _check(on)


def test_light_needs_excitation_and_flag_semantics():
    with pytest.raises(ValueError, match="excitation"):
        Simulation(RunConfig(N=100, chemistry={"seed": 2}, law_light=True))
    with pytest.raises(ValueError, match="T_L"):                 # T_L override with light off
        Simulation(_cfg(N=100, T_L=2.0))
    with pytest.raises(ValueError, match="T_L"):
        Simulation(_cfg(N=100, light=True, T_L=0.0))
    s = Simulation(_cfg(N=100, light=True, T_L=2.0))
    assert s.P[P_TL] == 2.0 and s.phys.T_L == 2.0


def test_spec_label_run_outputs_and_export(tmp_path):
    """v0.6 with excitation, lock arm F and light all on, v0.5-draft for any other light-on run (the other labels
    unchanged); config.json "light" block; metrics Q_light
    (not in Q_hot) and entropy_prod_light = −Q_light/T_L; ledger.csv Q_light column; the engine export
    carries law_light and round-trips it (and T_L through physics)."""
    assert spec_version_for(False, False) == SPEC_VERSION
    assert spec_version_for(True, False) == SPEC_VERSION_EXCITATION
    assert spec_version_for(True, True, "A") == SPEC_VERSION_LOCK_A == "v0.4"
    assert spec_version_for(True, True, "A", True) == spec_version_for(True, False, "A", True) == "v0.5-draft"
    assert SPEC_VERSION_LIGHT == "v0.5-draft"
    assert spec_version_for(True, True, "F", True) == spec_version_for(True, True, "f", True) == SPEC_VERSION_V06 == "v0.6"
    assert spec_version_for(True, True, "F", False) == spec_version_for(False, True, "F") == "v0.4-draft"
    assert spec_version_for(True, False, "F", True) == "v0.5-draft"      # the arm means nothing with the lock off
    from ark_oracle.run import execute
    cfg = RunConfig(run_id="v06", N=100, steps=20, n_obs=10, n_check=10, chemistry={"seed": 7}, law_excitation=True,
                    law_kinetic_lock=True, kinetic_lock_arm="F", law_light=True)
    conf = json.loads((execute(cfg, out_root=tmp_path, quiet=True) / "config.json").read_text())
    assert conf["spec_version"] == "v0.6" and conf["kinetic_lock"]["arm"] == "F" and conf["light"]["T_L"] == 3.0
    vent = [{"x": 7.0, "y": 7.0, "R": 5.0, "T": 3.0}]
    for light in (False, True):
        cfg = _cfg(N=200, vents=vent, light=light, G_x=4.0)
        cfg.run_id, cfg.steps, cfg.n_obs, cfg.n_check = f"l{int(light)}", 400, 100, 100
        d = execute(cfg, out_root=tmp_path, quiet=True)
        conf = json.loads((d / "config.json").read_text())
        assert conf["spec_version"] == ("v0.5-draft" if light else "v0.3-draft")
        assert ("light" in conf) == light and conf["physics"]["T_L"] == 3.0
        rows = (d / "metrics.csv").read_text().splitlines()
        head, last = rows[0].split(","), dict(zip(rows[0].split(","), rows[-1].split(",")))
        assert ("Q_light" in head) == light and ("entropy_prod_light" in head) == light
        led = (d / "ledger.csv").read_text().splitlines()
        assert ("Q_light" in led[0].split(",")) == light
        prog = json.loads((d / "progress.json").read_text())
        assert ("Q_light" in prog["latest"]) == light
        assert all(r.split(",")[5] == "1" for r in led[1:])      # ledger_ok at every check
        if light:
            assert conf["light"] == {"T_L": 3.0, "ledger_slot": 2, "engine_support": True}
            ql = float(last["Q_light"])
            assert ql != 0.0 and float(last["entropy_prod_light"]) == -ql / 3.0
            assert float(led[-1].split(",")[-1]) == ql
            z = np.load(d / "final_state.npz")
            assert abs(float(last["Q_hot"]) - float(z["Q"][1])) < 1e-12 and z["Q"].shape == (3,)
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "engine" / "tools"))
    import ark_export
    for light in (False, True):
        sim = Simulation(_cfg(N=100, run_seed=4, light=light))
        out = tmp_path / f"export{int(light)}"
        out.mkdir()
        ark_export.write_bin(out / "pos.f64", sim.pos, "<f8")
        ark_export.write_bin(out / "types.i32", sim.types, "<i4")
        ark_export.write_bin(out / "bonds.i32", sim.bonds, "<i4")
        ark_export.write_excited(out, sim)
        meta = ark_export.export_meta(sim, 2, [], {})
        ark_export.write_meta(out / "meta.json", meta)
        assert meta.get("law_light", False) == light and meta["physics"]["T_L"] == 3.0
        assert meta["spec_version"] == ("v0.5-draft" if light else "v0.3-draft")
        assert meta["class_t"] == [1.0]                          # bath classes only; light is the next slot
        assert ark_export.sim_from_export(out).law_light == light
    assert ark_export.sim_from_export(tmp_path / "export0", law_light=True).law_light


# =============================================================== 2. equilibrium (T_L = T)

def test_light_at_T0_without_vents_is_light_off_trajectory():
    """T_L = T0 = 1, no vents: the Flip acceptance is unchanged (T_L = T(x_b) = 1 exactly), so the
    trajectory, bonds, e, event counters and Σ_env are the light-off ones bit for bit; only the Flip heat
    moves from the cold line to the light line (Q_cold(off) = Q_cold(on) + Q_L(on) to rounding)."""
    off = Simulation(_cfg(N=300, chem={"seed": 5}, run_seed=3, G_x=0.5))
    on = Simulation(_cfg(N=300, chem={"seed": 5}, run_seed=3, light=True, T_L=1.0, G_x=0.5))
    off.advance(2000)
    on.advance(2000)
    a, b = full_state(off), full_state(on)
    for k in a:
        if k not in ("Q", "Qc"):
            assert np.array_equal(a[k], b[k]), k
    assert on.xflip_cnt.sum() > 100 and on.Q[1] != 0.0
    assert abs(off.Q[0] - (on.Q[0] + on.Q[1])) < 1e-9 * max(1.0, abs(off.Q[0]))
    assert on.entropy_prod() == off.entropy_prod()
    assert abs(on.entropy_prod_classes() - off.entropy_prod_classes()) < 1e-9
    _check(on)


def test_sampled_kernel_with_light_matches_boltzmann():
    """R2 equilibrium check: light on at T_L = 1 with no vents (T = 1 everywhere). The real oracle kernel
    (Philox draws, §6.2 sweep + §6.7 channel with the Flip at T_L, frozen positions) samples the joint
    (bonds, e) Boltzmann law on U_total. Same check and tolerance as test_excitation's sampled-kernel
    test (TVD < 3·E0, E0 = the iid expected TVD), with half the samples."""
    cfg = RunConfig(N=len(POS4), L=12.0, run_seed=1, chemistry=CHEM4, law_excitation=True, law_light=True,
                    physics_overrides=dict(p_att=0.2, p_x=0.2, G0=1.5, G0s=1.0, G_x=1.0, T_L=1.0))
    sim = Simulation(cfg)
    sim.pos[:] = np.asarray(POS4, dtype=np.float64)
    sim._refresh()
    sim.U0 = sim.recompute_U()
    ref = _Ref(sim)
    states = _bond_states(sim.N, ref.rpairs(), ref.val)
    U = np.array([ref.U(*st) for st in states])
    pi = np.exp(-(U - U.min()))
    pi /= pi.sum()
    exact = dict(zip(states, pi))
    nsamp = 75000
    counts = {}
    with _one_thread():
        sim.advance(2500, do_move=False)
        for _ in range(nsamp):
            sim.advance(5, do_move=False)
            s = (frozenset((i, int(j)) for i in range(sim.N) for j in sim.bonds[i] if j > i),
                 tuple(int(x) for x in sim.e))
            counts[s] = counts.get(s, 0) + 1
    assert set(counts) <= set(exact)
    tvd = 0.5 * sum(abs(counts.get(k, 0) / nsamp - p) for k, p in exact.items())
    E0 = sum(0.5 * math.sqrt(2 * p * (1 - p) / (math.pi * nsamp)) for p in pi)
    print(f"light T_L = 1: sampled TVD = {tvd:.4f}, iid E0 = {E0:.4f}, Q_L = {sim.q_light():.3f}")
    assert tvd < 3 * E0, (tvd, E0)
    assert sim.xflip_cnt.sum() > 10000 and sim.q_light() != 0.0
    _check(sim)


def test_uniform_T_equals_T_L_excited_fraction_and_zero_flux():
    """T = T_L = 2 everywhere (a vent covering the box, light on at T_L = 2): the dead-universe checks of
    test_excitation (Track B chemistry 5, G_x = 3): excited fraction per type -> 1/(1 + e^{E*/T}) (SE from
    20 batch means), zero net flux in every channel, ledger closes with the light line."""
    T = 2.0
    sim = Simulation(_cfg(N=300, chem={"seed": 5}, run_seed=3, vents=[{"x": 0.0, "y": 0.0, "R": 50.0, "T": T}],
                          light=True, T_L=T, G_x=3.0))
    sim.advance(3000)
    x0 = sim.xflip_cnt.copy()
    f0 = (sim.xform_cnt.sum(), sim.xbreak_cnt.sum())
    b0 = (sim.form_cnt.sum(), sim.break_cnt.sum())
    K = sim.chem.K
    cnt = np.bincount(sim.types, minlength=K)
    nb_, per = 20, 50
    fr = np.zeros((nb_, K))
    for bi in range(nb_):
        acc = np.zeros(K)
        for _ in range(per):
            sim.advance(20)
            acc += np.bincount(sim.types[sim.e == 1], minlength=K)
        fr[bi] = acc / (per * cnt)
    want = 1.0 / (1.0 + np.exp(sim.Estar / T))
    got, se = fr.mean(0), fr.std(0, ddof=1) / math.sqrt(nb_)
    print("E*", sim.Estar, "f_eq", want, "measured", got, "SE", se)
    for t in range(K):
        assert abs(got[t] - want[t]) < 4 * se[t] + 0.003, (t, got[t], want[t], se[t])
    up, dn = (sim.xflip_cnt - x0).sum(0)
    cf, cb = sim.xform_cnt.sum() - f0[0], sim.xbreak_cnt.sum() - f0[1]
    pf, pb = sim.form_cnt.sum() - b0[0], sim.break_cnt.sum() - b0[1]
    print(f"flips up/down {up}/{dn}, coupled form/break {cf}/{cb}, plain form/break {pf}/{pb}")
    for a, b in ((up, dn), (cf, cb), (pf, pb)):
        assert a + b > 200
        assert abs(int(a) - int(b)) < 5 * math.sqrt(a + b), (a, b)
    _check(sim)


# =============================================================== 3. dilute gas at T_L = 3, T = 1

def test_dilute_gas_stationary_excited_fraction():
    """Dilute gas (density 0.02σ⁻², ⟨neighbours within r_react⟩ ≈ 0.14), Track B chemistry 3 (K = 5, drawn
    E* 3.1–5.1), spec constants (G_x = 10, p_x = 0.1), light on at T_L = 3, T = T0 = 1 (no vents).
    Prediction: per type, f_t = 1/(1 + e^{E*_t/T_L}).

    Tolerance basis: coupled moves are negligible (asserted: < 1 % of flips), so each atom's e is an
    independent two-state chain with per-step probabilities a = p_x·½·e^{−(G_x+E*)/T_L} (up) and
    b = p_x·½·e^{−G_x/T_L} (down), stationary a/(a+b) = f_t and per-step correlation λ = 1 − a − b. With
    M samples Δ steps apart (after a burn-in of > 6 relaxation times 1/(a+b)), the sampled mean of the
    type-t fraction has variance f(1−f)/(n_t·M)·(1+ρ)/(1−ρ), ρ = λ^Δ (AR(1) correction). We require
    |measured − f_t| < 4·SE for every type (and check the measured flip up/down ratio the same way)."""
    sim = Simulation(_cfg(N=1500, chem={"seed": 3}, run_seed=3, density=0.02, light=True))
    assert sim.phys.G_x == 10.0 and sim.p_x == 0.1 and sim.phys.T_L == 3.0 and not sim.vents.size
    TL, Gx, px = 3.0, 10.0, sim.p_x
    K = sim.chem.K
    n_t = np.bincount(sim.types, minlength=K)
    a = px * 0.5 * np.exp(-(Gx + sim.Estar) / TL)
    b = px * 0.5 * math.exp(-Gx / TL)
    relax = 1.0 / (a + b)
    burn, every, M = 3000, 200, 100
    assert burn > 6 * relax.max()
    sim.advance(burn)
    x0 = sim.xflip_cnt.copy()
    acc = np.zeros(K)
    for _ in range(M):
        sim.advance(every)
        acc += np.bincount(sim.types[sim.e == 1], minlength=K)
    got = acc / (M * n_t)
    want = 1.0 / (1.0 + np.exp(sim.Estar / TL))
    assert np.allclose(want, a / (a + b))
    rho = (1.0 - a - b) ** every
    se = np.sqrt(want * (1 - want) / (n_t * M) * (1 + rho) / (1 - rho))
    flips = int((sim.xflip_cnt - x0).sum())
    coupled = int(sim.xtotals[X_CFORM] + sim.xtotals[X_CBREAK])
    print("E*", np.round(sim.Estar, 3), "n", n_t, "\n want", np.round(want, 4), "\n got ", np.round(got, 4),
          "\n SE  ", np.round(se, 4), f"\n flips {flips}, coupled {coupled}")
    assert coupled < 0.01 * flips and flips > 5000
    z = (got - want) / se
    assert np.all(np.abs(z) < 4.0), z
    _check(sim)


# =============================================================== 4. ledger (R3)

def test_ledger_closed_cycle_flip_coupled_form_plain_break_motion():
    """R3. Two atoms b (E* = 3) and j (E* = 50: never excited), frozen, no vents (T = 1), light on at
    T_L = 3 ≠ T(midpoint) = 1. Seeds whose first excursion is exactly Flip up at T_L -> coupled Form at
    T(midpoint) -> plain §6.2 Break (and nothing else) are kept. Over the cycle the bond and e return to
    the start, so Q_L = +E* exactly, Q_chem (two bookings on the cold line) = −E* to rounding, and
    Σ_env changes by −E*/T_L + E*/T0 > 0 (energy carried from the light bath to the cold bath). Then
    motion: 300 moving steps; U_total(t) − U_total(0) − Q_L − Q_chem − Q_move − R = 0 to 1e-9."""
    Es = 3.0
    chem = {"designed": {"valence": [1, 1], "counts": [1, 1], "eps": [[0.0, 0.0], [0.0, 0.0]],
                         "B": [[0.0, 1.0], [1.0, 0.0]], "Estar": [Es, 50.0], "label": "ADR-0024 R3 cycle"}}
    found = 0
    with _one_thread():
        for seed in range(1, 200):
            sim = Simulation(_cfg(N=2, chem=chem, L=10.0, run_seed=seed, light=True, p_att=0.2, G0=2.0, G_x=1.0))
            sim.pos[:] = [[3.0, 3.0], [4.05, 3.0]]
            sim._refresh()
            sim.U0 = sim.recompute_U()
            q0, s0 = sim.Q.copy(), float(sim.S[0])
            for _ in range(30000):
                sim.advance(1, do_move=False)
                if sim.xflip_cnt[0, 0] >= 1 and sim.e[0] == 0 and sim.bonds[0, 0] < 0:
                    break
            ev = (int(sim.xflip_cnt[0, 0]), int(sim.xtotals[X_CFORM]), int(sim.totals[T_BREAK]),
                  int(sim.xflip_cnt[0, 1] + sim.xflip_cnt[1].sum()), int(sim.totals[T_FORM]),
                  int(sim.xtotals[X_CBREAK]))
            if ev != (1, 1, 1, 0, 0, 0):
                continue                                         # another path: next seed
            found += 1
            dq = sim.Q - q0
            assert sim.light_slot == 1 and dq[1] == Es               # Q_L = +E* (one booking at T_L)
            assert abs(dq[0] - (-Es)) < 1e-12                          # coupled Form + plain Break at T = 1
            assert abs((float(sim.S[0]) - s0) - (-Es / 3.0 + Es / 1.0)) < 1e-12
            assert abs(sim.recompute_U() - sim.U0) < 1e-12           # closed: same bonds, same e
            _check(sim)
            sim.advance(300)                                         # motion (Q_move, R)
            chk = _check(sim)
            assert chk["ledger_error"] <= 1e-9 * max(1.0, abs(chk["U"]))
            assert abs(chk["U"] - (sim.U0 + sim.Q[0] + sim.Q[1] + sim.R[0])) <= 1e-9 * max(1.0, abs(chk["U"]))
            if found >= 3:
                break
    assert found >= 3


@pytest.mark.parametrize("vents", [(), tuple(VENT)])
def test_ledger_closes_in_driven_light_runs(vents):
    """R3: a driven light-on run (T_L = 3, T0 = 1, with and without a hot vent; excitation channel and
    kinetic lock on, G_x = 4 for activity): the §8.3 identity on U_total, which includes Q_L, holds to
    1e-9·max(1, |U|) at every check, while the light line carries a large gross flux."""
    sim = Simulation(_cfg(chem={"seed": 7}, run_seed=5, vents=vents, light=True, lock=True, G_x=4.0))
    for _ in range(8):
        sim.advance(250)
        chk = _check(sim)
        assert chk["Q_light"] == sim.Q[sim.light_slot]
    print("Q", sim.Q, "R", sim.R, "flips", sim.xflip_cnt.sum(0), "coupled", sim.xtotals[X_CFORM],
          sim.xtotals[X_CBREAK], "err", chk["ledger_error"])
    assert sim.xflip_cnt.sum() > 2000 and sim.xtotals[X_CFORM] > 20 and sim.q_light() > 0.0


# =============================================================== 5. entropy production

@pytest.mark.parametrize("vents", [(), tuple(VENT)])
def test_entropy_production_nonnegative_with_light(vents):
    """§8.4: with light on (T_L = 3 > T = 1) the world is driven even without vents (R8). After a burn-in
    the environment entropy production Σ_env (per booking, including −Q_L/T_L) grows: its mean increment
    over 12 windows is > 0 by more than 3 SE. The light term itself is negative (the light bath gives
    energy) and the cold-bath term more than compensates."""
    sim = Simulation(_cfg(chem={"seed": 7}, run_seed=9, vents=vents, light=True, lock=True, G_x=4.0))
    sim.advance(1500)
    S, QL = [sim.entropy_prod()], [sim.q_light()]
    for _ in range(12):
        sim.advance(250)
        S.append(sim.entropy_prod())
        QL.append(sim.q_light())
    dS, dQL = np.diff(S), np.diff(QL)
    m, se = dS.mean(), dS.std(ddof=1) / math.sqrt(len(dS))
    print(f"vents={bool(vents)}: dΣ_env per window {m:.3f} ± {se:.3f}; light part {-dQL.mean() / 3.0:.3f}")
    assert m > 0.0 and m > 3 * se
    assert dQL.mean() > 0.0                                     # net absorption from the light bath
    _check(sim)
