"""§2 atom conservation, §8.3 ledger closure, §2.3 valence, bond sanity (thousands of steps)."""
import numpy as np

from ark_oracle.ledger import bonds_consistent
from conftest import small_sim


def _run_checks(sim, nsteps, every):
    for _ in range(nsteps // every):
        sim.advance(every)
        c = sim.ledger_check()
        assert c["atoms_ok"], c
        assert c["ledger_ok"], c
        assert c["bonds_ok"], c["bonds_msg"]
    return sim


def test_ledger_closure_and_conservation_uniform_T():
    sim = small_sim(N=600, chem={"seed": 1})
    t0 = sim.types.copy()
    _run_checks(sim, 4000, 250)
    assert np.array_equal(sim.types, t0)                       # §2.2 types never change
    assert sim.totals[1] > 0 and sim.totals[2] > 0             # reactions happened


def test_ledger_closure_with_hot_vent():
    sim = small_sim(N=600, chem={"seed": 2}, vents=[{"x": 10.0, "y": 10.0, "R": 8.0, "T": 3.0}])
    _run_checks(sim, 4000, 250)
    assert sim.Q[1] != 0.0                                      # heat booked in the hot class


def test_valence_never_exceeded_and_bonds_sane():
    for seed in (1, 2, 3, 4, 5):
        sim = small_sim(N=400, chem={"seed": seed}, run_seed=seed)
        for _ in range(10):
            sim.advance(300)
            ok, msg = bonds_consistent(sim.bonds, sim.types, sim.valence)
            assert ok, msg
            deg = (sim.bonds >= 0).sum(1)
            assert np.all(deg <= sim.valence[sim.types])
            # spec allows any bond length (a stretched bond persists until it can
            # break, §6.6); sanity: with k_s = 40 at T = 1 nothing is absurdly long.
            i, s = np.nonzero(sim.bonds >= 0)
            d = sim.pos[i] - sim.pos[sim.bonds[i, s]]
            d -= sim.L * np.rint(d / sim.L)
            assert np.hypot(d[:, 0], d[:, 1]).max() < 2.0


def test_no_bond_forms_beyond_r_react():
    """§6.1: Form requires r < r_react; frozen pair at 1.6σ must never bond."""
    from conftest import frozen_sim
    chem = {"designed": {"valence": [1], "eps": [[0.0]], "B": [[-4.0]], "label": "far pair"}}
    sim = frozen_sim([[2.0, 2.0], [3.6, 2.0]], [2], chem, L=10.0, p_att=0.2, G0=0.0)   # §6.2 max p_att
    sim.advance(15000, do_move=False)
    assert (sim.bonds >= 0).sum() == 0 and sim.totals[1] == 0
    sim.pos[1] = [3.4, 2.0]
    sim._refresh()
    sim.advance(15000, do_move=False)
    assert sim.totals[1] > 100                                  # at 1.4σ it does form (and break)
