"""§11 observation is read-only (§11.4) and the molecule hash behaves."""
import numpy as np

from ark_oracle.observe import (components, max_local_density, molecule_hashes, pair_bond_histogram, summary)
from ark_oracle.render import draw_frame
from conftest import full_state, small_sim


def test_observe_does_not_mutate_state():
    sim = small_sim(N=500, chem={"seed": 2})
    sim.advance(1500)
    before = full_state(sim)
    cells = [np.array(x, copy=True) for x in (sim.cells.cell_of, sim.cells.cell_start, sim.cells.cell_atoms)]
    summary(sim.pos, sim.types, sim.bonds, sim.L, sim.chem.K)
    pair_bond_histogram(sim.pos, sim.types, sim.bonds, sim.eps, sim.Btab, sim.P, sim.L)
    molecule_hashes(sim.types, sim.bonds, components(sim.bonds))
    max_local_density(sim.pos, sim.L)
    draw_frame(sim.pos, sim.types, sim.bonds, sim.L, sim.vents, 200)
    after = full_state(sim)
    for k in before:
        assert np.array_equal(before[k], after[k]), k
    for x, y in zip(cells, (sim.cells.cell_of, sim.cells.cell_start, sim.cells.cell_atoms)):
        assert np.array_equal(x, y)
    # and observing must not change the future either
    a = small_sim(N=300, chem={"seed": 5}); b = small_sim(N=300, chem={"seed": 5})
    for _ in range(5):
        a.advance(100); b.advance(100)
        summary(a.pos, a.types, a.bonds, a.L, a.chem.K)
    assert np.array_equal(a.pos, b.pos) and np.array_equal(a.bonds, b.bonds)


def _chain(types, edges):
    N = len(types)
    bonds = -np.ones((N, 4), dtype=np.int32)
    for i, j in edges:
        for x, y in ((i, j), (j, i)):
            k = int((bonds[x] >= 0).sum())
            bonds[x, k] = y
            bonds[x, :k + 1] = np.sort(bonds[x, :k + 1])
    return np.asarray(types, dtype=np.int32), bonds


def test_wl_hash_isomorphism():
    # two copies of the same labelled path, numbered differently; and a different molecule
    t, b = _chain([0, 1, 2, 2, 1, 0, 0, 1, 1],
                  [(0, 1), (1, 2), (5, 4), (4, 3), (6, 7), (7, 8)])
    roots, sizes, h = molecule_hashes(t, b, components(b))
    d = {int(r): int(x) for r, x in zip(roots, h)}
    assert d[0] == d[3]                 # 0-1-2 path == 5-4-3 path (types 0,1,2)
    assert d[0] != d[6]                 # 0-1-1 is different
    assert sorted(sizes.tolist()) == [3, 3, 3]
