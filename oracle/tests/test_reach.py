"""exp-010a observation helpers (ark_oracle.reach): torus metric, local density, per-atom bond state,
density standardisation. All read-only (project law 6)."""
import numpy as np

from ark_oracle.reach import (atom_observables, density_edges, local_count, nearest_centre, standardise,
                              torus_delta)


def test_torus_delta_and_nearest_centre():
    L = 10.0
    assert np.allclose(torus_delta([9.5, 0.2], [0.5, 9.9], L), [-1.0, 0.3])
    assert np.allclose(torus_delta(5.0, 0.0, L), 5.0) or np.allclose(torus_delta(5.0, 0.0, L), -5.0)
    pos = np.array([[0.1, 0.1], [9.9, 9.9], [5.0, 5.0], [2.5, 7.5]])
    centres = np.array([[0.0, 0.0], [5.0, 5.0]])
    r, idx = nearest_centre(pos, centres, L)
    assert np.allclose(r, [np.hypot(0.1, 0.1), np.hypot(0.1, 0.1), 0.0, np.hypot(2.5, 2.5)])
    assert list(idx[:3]) == [0, 0, 1]


def test_local_count_matches_brute_force_on_torus():
    rng = np.random.default_rng(3)
    L = 20.0
    pos = rng.uniform(0, L, size=(400, 2))
    pos[0] = [0.05, 0.05]
    pos[1] = [19.95, 19.95]  # neighbours only through the periodic boundary
    keep = pos.copy()
    for rad in (1.0, 2.5, 7.0, 12.0):  # 12 > L/3 exercises the no-cell-list fallback
        got = local_count(pos, L, rad)
        d = torus_delta(pos[:, None, :], pos[None, :, :], L)
        r = np.sqrt((d * d).sum(axis=2))
        want = (r < rad).sum(axis=1) - 1
        assert np.array_equal(got, want), rad
    assert np.array_equal(pos, keep)  # read-only


def test_atom_observables():
    types = np.array([0, 1, 1, 0])
    bonds = np.array([[1, 2, -1, -1], [0, -1, -1, -1], [0, -1, -1, -1], [-1, -1, -1, -1]])
    valence = np.array([2, 1])
    B = np.array([[0.0, -3.0], [-3.0, 2.0]])
    keep = bonds.copy()
    o = atom_observables(types, bonds, valence, B)
    assert np.allclose(o["degree"], [2, 1, 1, 0])
    assert np.allclose(o["sat"], [1.0, 1.0, 1.0, 0.0])
    assert np.allclose(o["meanB"][:3], [-3.0, -3.0, -3.0]) and np.isnan(o["meanB"][3])
    assert np.allclose(o["endo"][:3], 0.0) and np.isnan(o["endo"][3])
    assert np.array_equal(bonds, keep)


def test_density_edges_min_count():
    n = np.array([0] * 3 + [1] * 30 + [2] * 5 + [3] * 25 + [9] * 4)
    e = density_edges(n, 20)
    cells = np.searchsorted(e, n, side="right")
    assert np.bincount(cells).min() >= 20
    assert density_edges(np.array([1, 2, 3]), 20).size == 0


def test_standardise_removes_pure_density_confound():
    """Bond state depends only on local density (no drive). The 'driven' sample is depleted (fewer
    neighbours); raw means differ, density-standardised residuals agree with zero."""
    rng = np.random.default_rng(11)
    K = 2
    n_ref = rng.poisson(10, 20000)
    t_ref = rng.integers(0, K, n_ref.size)
    n_tgt = rng.poisson(5, 20000)  # depleted
    t_tgt = rng.integers(0, K, n_tgt.size)

    def p(n, t):
        return np.clip(0.05 * n + 0.1 * t, 0, 1)

    o_ref = (rng.random(n_ref.size) < p(n_ref, t_ref)).astype(float)
    o_tgt = (rng.random(n_tgt.size) < p(n_tgt, t_tgt)).astype(float)
    keep = o_ref.copy()
    resid, resid_ref, sup = standardise(o_ref, t_ref, n_ref, o_tgt, t_tgt, n_tgt, K, min_count=20)
    assert abs(o_tgt.mean() - o_ref.mean()) > 0.15  # the raw comparison is confounded
    assert abs(np.nanmean(resid[sup])) < 0.01  # standardised: no effect
    assert abs(np.nanmean(resid_ref)) < 1e-12
    assert sup.mean() > 0.95
    assert np.array_equal(o_ref, keep)
    # a real per-atom shift at the same density is kept
    resid2, _, sup2 = standardise(o_ref, t_ref, n_ref, 0.5 * o_tgt,
                                  t_tgt, n_tgt, K, min_count=20)
    assert np.nanmean(resid2[sup2]) < -0.1
