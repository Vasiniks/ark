"""§4 energy/force consistency."""
import numpy as np

from ark_oracle.energy import forces_energies, u_b, u_nb
from conftest import small_sim


def _bond_some(sim, n=60):
    """Create some valid bonds between close pairs (state set-up for the test)."""
    from ark_oracle.world import add_bond_row, degree
    L = sim.L
    made = 0
    for i in range(sim.N):
        d = sim.pos - sim.pos[i]
        d -= L * np.rint(d / L)
        r = np.hypot(d[:, 0], d[:, 1])
        for j in np.argsort(r)[1:3]:
            if r[j] < 1.5 and j not in sim.bonds[i] and degree(sim.bonds, i) < sim.valence[sim.types[i]] \
                    and degree(sim.bonds, j) < sim.valence[sim.types[j]]:
                add_bond_row(sim.bonds, i, j)
                add_bond_row(sim.bonds, j, i)
                made += 1
        if made >= n:
            break
    sim._refresh()
    return made


def test_forces_are_minus_gradient():
    sim = small_sim(N=300, chem={"seed": 2})
    sim.advance(300)            # get contacts, core overlaps and bonds
    _bond_some(sim)
    h = 1e-6
    rng = np.random.default_rng(0)
    for i in rng.choice(sim.N, 25, replace=False):
        for ax in range(2):
            x0 = sim.pos[i, ax]
            sim.pos[i, ax] = x0 + h
            sim.cells.build(sim.pos, sim.L)
            up = sim.recompute_U()
            sim.pos[i, ax] = x0 - h
            sim.cells.build(sim.pos, sim.L)
            um = sim.recompute_U()
            sim.pos[i, ax] = x0
            sim.cells.build(sim.pos, sim.L)
            fd = -(up - um) / (2 * h)
            assert abs(fd - sim.F[i, ax]) < 1e-5 * max(1.0, abs(fd)), (i, ax, fd, sim.F[i, ax])


def test_per_atom_energies_sum_to_U():
    sim = small_sim(N=300, chem={"seed": 3})
    sim.advance(200)
    assert abs(sim.E.sum() - sim.recompute_U()) < 1e-9 * max(1, abs(sim.recompute_U()))


def test_pair_terms_c1_at_cutoffs():
    for r0 in (1.0, 2.0):
        for eps in (-1.5, 0.7):
            a = u_nb(r0 - 1e-9, eps, 100.0, 2.0, 1.0)
            b = u_nb(r0 + 1e-9, eps, 100.0, 2.0, 1.0)
            assert abs(a[0] - b[0]) < 1e-6 and abs(a[1] - b[1]) < 1e-6
    assert u_nb(2.5, 1.0, 100.0, 2.0, 1.0) == (0.0, 0.0)
    assert u_b(1.0, -2.0, 40.0, 1.0) == (-2.0, 0.0)


def test_forces_bounded_by_core():
    sim = small_sim(N=400, chem={"seed": 1})
    sim.advance(2000)
    assert np.all(np.isfinite(sim.F)) and np.abs(sim.F).max() < 500
