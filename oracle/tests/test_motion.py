"""§5 motion (v0.2.2, ADR-0012): Leimkuhler–Matthews step for free particles.

For a free particle (F = 0, T = 1, μ = 1) one LM step is
    Δx_n = sqrt(2Δt) (ξ_n + ξ_{n+1}) / 2,   ξ_k = Philox(run_seed, MOVE, (k, i)),
so per component: Var(Δx_n) = 2Δt · 1/2 = Δt, Cov(Δx_n, Δx_{n+1}) = 2Δt · 1/4, i.e.
lag-1 correlation +1/2 and zero beyond. Over M steps the sum telescopes,
Σ_{n<M} (ξ_n + ξ_{n+1})/2 = ξ_0/2 + ξ_1 + … + ξ_{M−1} + ξ_M/2, so the variance per
component is 2Δt (M − 1/2): the long-time diffusion constant is exactly μ k_B T.
(Euler: Var(Δx_n) = 2Δt, no correlation, 2Δt·M over M steps.)
"""
import numpy as np
import pytest

from ark_oracle.rng import normals2
from ark_oracle.world import min_image
from conftest import small_sim

FREE = {"designed": {"valence": [1], "eps": [[0.0]], "B": [[0.0]], "label": "free particles"}}


def _free(N=4000, integrator="lm", run_seed=5):
    # no core (A = 0), no reactions (p_att = 0): pure Brownian motion at T = 1
    return small_sim(N=N, chem=FREE, run_seed=run_seed, density=0.1, integrator=integrator, A=0.0, p_att=0.0)


def _step_displacements(sim, M):
    out = np.empty((M, sim.N, 2))
    for n in range(M):
        old = sim.pos.copy()
        sim.advance(1)
        d = sim.pos - old
        out[n] = d - sim.L * np.rint(d / sim.L)
    return out


def test_lm_step_uses_noise_counters_n_and_n_plus_1():
    sim = _free(N=50)
    sim.advance(7)                                  # arbitrary start step
    s = sim.step
    old = sim.pos.copy()
    sim.advance(1)
    k0, k1 = np.uint64(sim.mk[0]), np.uint64(sim.mk[1])
    amp = np.sqrt(2.0 * sim.phys.dt)
    for i in range(sim.N):
        a = np.array(normals2(k0, k1, s, i, 0))
        b = np.array(normals2(k0, k1, s + 1, i, 0))
        expect = amp * 0.5 * (a + b)
        got = np.array([min_image(sim.pos[i, 0] - old[i, 0], sim.L), min_image(sim.pos[i, 1] - old[i, 1], sim.L)])
        assert np.allclose(got, expect, rtol=0, atol=1e-12), (i, got, expect)


def test_euler_step_uses_noise_counter_n_only():
    sim = _free(N=50, integrator="euler")
    sim.advance(3)
    s = sim.step
    old = sim.pos.copy()
    sim.advance(1)
    k0, k1 = np.uint64(sim.mk[0]), np.uint64(sim.mk[1])
    amp = np.sqrt(2.0 * sim.phys.dt)
    for i in range(sim.N):
        expect = amp * np.array(normals2(k0, k1, s, i, 0))
        got = np.array([min_image(sim.pos[i, 0] - old[i, 0], sim.L), min_image(sim.pos[i, 1] - old[i, 1], sim.L)])
        assert np.allclose(got, expect, rtol=0, atol=1e-12)


@pytest.mark.parametrize("integ,var_factor,rho1", [("lm", 0.5, 0.5), ("euler", 1.0, 0.0)])
def test_free_particle_step_statistics(integ, var_factor, rho1):
    sim = _free(integrator=integ)
    dt = sim.phys.dt
    M = 200
    d = _step_displacements(sim, M)                  # [M, N, 2]
    var = d.var()                                    # per component, pooled
    assert var == pytest.approx(2 * dt * var_factor, rel=0.02)
    x = d.reshape(M, -1)
    c1 = np.mean(x[1:] * x[:-1]) / np.mean(x * x)
    c2 = np.mean(x[2:] * x[:-2]) / np.mean(x * x)
    assert abs(c1 - rho1) < 0.01
    assert abs(c2) < 0.01
    # long-time diffusion: MSD per component over M steps
    tot = d.sum(0)
    expect = 2 * dt * (M - 0.5) if integ == "lm" else 2 * dt * M
    assert tot.var() == pytest.approx(expect, rel=0.05)
    D = (tot ** 2).sum(1).mean() / (4 * M * dt)      # 2D: MSD = 4 D t
    assert D == pytest.approx(1.0, rel=0.05)         # μ k_B T = 1
