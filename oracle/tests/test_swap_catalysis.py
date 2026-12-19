"""§6.1 Swap reversibility and §6.3 catalysis symmetry."""
import numpy as np

from ark_oracle.reactions import (acceptance, catalysis_pair, pair_midpoint, swap_centroid, swap_delta,
                                  swap_lambda)
from ark_oracle.world import add_bond_row, remove_bond_row
from conftest import small_sim


def _setup():
    sim = small_sim(N=500, chem={"seed": 4})
    sim.advance(500)
    c = sim.cells
    return sim, c


def test_catalysis_symmetric():
    sim, c = _setup()
    assert np.allclose(sim.lam, sim.lam.transpose(0, 2, 1))
    L = sim.L
    for i in range(0, sim.N, 7):
        d = sim.pos - sim.pos[i]
        d -= L * np.rint(d / L)
        r = np.hypot(d[:, 0], d[:, 1])
        for j in np.nonzero((r < 1.5) & (r > 0))[0]:
            a = catalysis_pair(i, j, sim.pos, sim.types, sim.lam, L, c.nc, c.cell_start, c.cell_atoms, 2.0, -1)
            b = catalysis_pair(j, i, sim.pos, sim.types, sim.lam, L, c.nc, c.cell_start, c.cell_atoms, 2.0, -1)
            assert a == b                                   # bit-identical, so the barrier is shared
            assert pair_midpoint(i, j, sim.pos, L) == pair_midpoint(j, i, sim.pos, L)


def test_catalysis_changes_rates_not_equilibria():
    for dE in (-2.0, -0.3, 0.0, 0.7, 3.0):
        for G in (0.0, 1.0, 4.0):
            for T in (1.0, 2.5):
                ratio = acceptance(dE, G, T) / acceptance(-dE, G, T)
                assert np.isclose(ratio, np.exp(-dE / T))


def test_swap_reversible():
    sim, c = _setup()
    L = sim.L
    found = 0
    for b in range(sim.N):
        partners = [a for a in sim.bonds[b] if a >= 0]
        if not partners:
            continue
        a = partners[0]
        d = sim.pos - sim.pos[b]
        d -= L * np.rint(d / L)
        r = np.hypot(d[:, 0], d[:, 1])
        for cc in np.nonzero((r < 1.5) & (r > 0))[0]:
            if cc == a or cc in sim.bonds[b]:
                continue
            bonds0 = sim.bonds.copy()
            fwd = swap_delta(a, b, cc, sim.pos, sim.types, sim.eps, sim.Btab, sim.P, L)
            lf = swap_lambda(a, b, cc, sim.pos, sim.types, sim.lam, L, c.nc, c.cell_start, c.cell_atoms, 2.0)
            cf = swap_centroid(a, b, cc, sim.pos, L)
            remove_bond_row(sim.bonds, a, b); remove_bond_row(sim.bonds, b, a)
            add_bond_row(sim.bonds, b, cc); add_bond_row(sim.bonds, cc, b)
            rev = swap_delta(cc, b, a, sim.pos, sim.types, sim.eps, sim.Btab, sim.P, L)
            lr = swap_lambda(cc, b, a, sim.pos, sim.types, sim.lam, L, c.nc, c.cell_start, c.cell_atoms, 2.0)
            cr = swap_centroid(cc, b, a, sim.pos, L)
            remove_bond_row(sim.bonds, cc, b); remove_bond_row(sim.bonds, b, cc)
            add_bond_row(sim.bonds, b, a); add_bond_row(sim.bonds, a, b)
            assert np.array_equal(sim.bonds, bonds0)            # reverse restores the state exactly
            assert fwd == -rev                                   # ΔE antisymmetric
            assert lf == lr and cf == cr                         # same barrier, same T point
            found += 1
            break
        if found > 40:
            break
    assert found > 10
