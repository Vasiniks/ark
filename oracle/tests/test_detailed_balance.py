"""§6.4 detailed balance: with positions frozen, the stationary distribution of
bond states under reaction sweeps alone must be Boltzmann, exp(−E(S)/T)."""
import itertools

import numpy as np
import pytest

from ark_oracle.energy import u_b, u_nb
from conftest import frozen_sim

POS = [[3.0, 3.0], [4.0, 3.0], [4.1, 4.05], [2.95, 4.0], [3.55, 3.6]]   # 4 reactants + 1 catalyst-ish atom


def _chem():
    # Track A, 2 types; non-trivial ε, B and catalysis so Λ > 0 for some bonds.
    return {"designed": {
        "valence": [2, 1], "counts": [4, 1],
        "traits": {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [0.8, 0.8]},
        "label": "detailed-balance test"}}


def _exact(sim, T):
    """Boltzmann weights over every valence-respecting bond set."""
    N = sim.N
    pairs = []
    for i, j in itertools.combinations(range(N), 2):
        d = sim.pos[i] - sim.pos[j]
        r = np.hypot(*d)
        if r < sim.phys.r_react:
            pairs.append((i, j, r))
    P = sim.P
    probs = {}
    for mask in range(1 << len(pairs)):
        deg = np.zeros(N, int)
        E = 0.0
        for k, (i, j, r) in enumerate(pairs):
            ti, tj = sim.types[i], sim.types[j]
            if mask >> k & 1:
                deg[i] += 1
                deg[j] += 1
                E += u_b(r, sim.Btab[ti, tj], P[2], P[3])[0]
            else:
                E += u_nb(r, sim.eps[ti, tj], P[0], P[1], P[13])[0]
        if np.all(deg <= sim.valence[sim.types]):
            probs[frozenset((i, j) for k, (i, j, r) in enumerate(pairs) if mask >> k & 1)] = np.exp(-E / T)
    Z = sum(probs.values())
    return {k: v / Z for k, v in probs.items()}


def _state(sim):
    return frozenset((i, int(j)) for i in range(sim.N) for j in sim.bonds[i] if j > i)


@pytest.mark.parametrize("Tv", [1.0, 2.5])
def test_bond_states_boltzmann(Tv):
    vents = [] if Tv == 1.0 else [{"x": 5.0, "y": 5.0, "R": 50.0, "T": Tv}]   # uniform T = Tv
    # p_att = 0.2 is the §6.2 (v0.2.3) maximum; 5 sweeps per sample replace the former p_att = 1
    sim = frozen_sim(POS, [4, 1], _chem(), L=12.0, vents=vents, p_att=0.2, G0=1.5, G0s=1.0)
    assert sim.lam.max() > 0
    exact = _exact(sim, Tv)
    counts = {}
    nsweep = 120000                       # samples, one every 5 sweeps (5 x 0.2 = the former p_att = 1)
    import numba
    n0 = numba.get_num_threads()
    numba.set_num_threads(1)              # 5 atoms: threading overhead dominates
    try:
        sim.advance(2500, do_move=False)
        for _ in range(nsweep):
            sim.advance(5, do_move=False)
            s = _state(sim)
            counts[s] = counts.get(s, 0) + 1
    finally:
        numba.set_num_threads(n0)
    assert set(counts) <= set(exact)
    tvd = 0.5 * sum(abs(counts.get(k, 0) / nsweep - p) for k, p in exact.items())
    assert tvd < 0.02, tvd
    # the most likely states individually (5σ, with a generous correlation factor 3)
    for k, p in sorted(exact.items(), key=lambda kv: -kv[1])[:6]:
        f = counts.get(k, 0) / nsweep
        assert abs(f - p) < 5 * 3 * np.sqrt(p * (1 - p) / nsweep) + 1e-3, (k, f, p)
    assert sim.totals[3] > 0           # Swaps were accepted too
