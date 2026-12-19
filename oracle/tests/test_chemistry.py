"""§3 chemistry tables and §3.5 prior."""
import numpy as np

from ark_oracle.chemistry import Chemistry, round_counts
from ark_oracle.config import DEFAULT_PHYSICS as P


def test_prior_ranges_and_determinism():
    for seed in range(1, 40):
        c = Chemistry.from_seed(seed)
        assert 3 <= c.K <= 8
        assert np.all((c.valence >= 1) & (c.valence <= 4))
        assert np.allclose(c.eps, c.eps.T) and np.allclose(c.B, c.B.T)
        assert np.all(np.abs(c.eps) <= P.eps0 + 1e-12)
        assert np.all(np.abs(c.B) <= P.B1 + 1e-12)                      # §3.3 B ∈ [−B1, B1]
        assert np.all(c.lam >= 0) and np.all(c.lam <= P.kappa0 + 1e-12)
        assert np.array_equal(c.lam, c.lam.transpose(0, 2, 1))          # λ_c(a,b) = λ_c(b,a), bitwise
        assert np.array_equal(c.eps, c.eps.T) and np.array_equal(c.B, c.B.T)
        assert abs(c.fractions.sum() - 1) < 1e-12
        d = Chemistry.from_seed(seed)
        assert np.array_equal(c.eps, d.eps) and np.array_equal(c.lam, d.lam)


def test_formulas_match_spec():
    c = Chemistry.from_seed(7)
    th, ph, ps = map(np.array, (c.traits["theta"], c.traits["phi"], c.traits["psi"]))
    a, b, k = 0, 1, 2
    assert np.isclose(c.eps[a, b], P.eps0 * np.cos(th[a] + th[b]))
    assert np.isclose(c.B[a, b], -P.B1 * np.cos(ph[a] + ph[b]))
    assert np.isclose(c.lam[k, a, b], P.kappa0 * max(0.0, np.cos(ps[k] - ph[a] - ph[b])) ** 8)


def test_largest_remainder_rounding():
    assert round_counts(np.array([1 / 3, 1 / 3, 1 / 3]), 100).tolist() == [34, 33, 33]   # ties by index
    for seed in range(1, 20):
        c = Chemistry.from_seed(seed)
        for N in (1, 17, 2000, 4001):
            assert c.counts(N).sum() == N


def test_designed_track_a_labelled():
    c = Chemistry.designed([1], eps=[[0.0]], B=[[-1.04]], label="set A")
    assert c.track == "A" and "designed" in c.label
    assert c.B[0, 0] == -1.04 and c.lam.sum() == 0
