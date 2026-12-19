"""§6.2 v0.2.3 (ADR-0015): reaction attempts are defined per unit time,
p_att = k_att·Δt with k_att = 100/τ and p_att ≤ 0.2."""
import numpy as np
import pytest

from ark_oracle.config import P_ATT_MAX, Physics, RunConfig
from conftest import small_sim

DIMERS = {"designed": {"valence": [1], "eps": [[0.0]], "B": [[-1.04]], "label": "dimers (exp-001 set A)"}}


def test_p_att_derived_from_k_att():
    assert Physics().p_att_eff == 0.1                   # identical to v0.2.2 at the default Δt
    assert Physics(dt=0.0005).p_att_eff == 0.05
    assert RunConfig(dt=0.002).physics().p_att_eff == pytest.approx(0.2)
    assert RunConfig(physics_overrides={"k_att": 50.0}).physics().p_att_eff == pytest.approx(0.05)
    assert RunConfig(physics_overrides={"p_att": 0.0}).physics().p_att_eff == 0.0   # motion-only control
    d = RunConfig(dt=0.0005).physics().to_dict()
    assert d["k_att"] == 100.0 and d["p_att"] is None and d["p_att_effective"] == 0.05


def test_p_att_above_limit_is_an_error():
    with pytest.raises(ValueError):
        Physics(dt=0.003)                                # k_att·Δt = 0.3
    with pytest.raises(ValueError):
        Physics(p_att=P_ATT_MAX + 0.01)                  # explicit override is bounded too
    with pytest.raises(ValueError):
        small_sim(N=100, dt=0.0025)


def _break_rate(dt, seed=1, warm_tau=5.0, tau=30.0):
    """Break events per τ per atom at equilibrium (one thread: a small system is faster serial)."""
    import numba
    n0 = numba.get_num_threads()
    numba.set_num_threads(1)
    try:
        sim = small_sim(N=600, chem=DIMERS, density=0.1, run_seed=seed, dt=dt)
        sim.advance(int(round(warm_tau / dt)))
        b0 = int(sim.break_cnt.sum())
        sim.advance(int(round(tau / dt)))
    finally:
        numba.set_num_threads(n0)
    n = int(sim.break_cnt.sum()) - b0
    return n / (tau * sim.N), n


def test_break_rate_per_tau_is_dt_invariant():
    r1, n1 = _break_rate(0.001)
    r2, n2 = _break_rate(0.0005)
    assert min(n1, n2) > 1500
    # v0.2.2 (one fixed p_att per step) would give a ratio of ~2 here
    assert r2 / r1 == pytest.approx(1.0, abs=0.15), (r1, r2)
