"""§10 determinism: same seeds -> bit-identical state; thread count, chunking and
checkpoint/resume do not change results; different seeds differ. Every test runs
with the spec integrator (LM, v0.2.2) and the Euler comparison integrator."""
import numba
import numpy as np
import pytest

from conftest import full_state, small_sim

INTEGRATORS = ["lm", "euler"]


def _same(a, b):
    return all(np.array_equal(a[k], b[k]) for k in a)


@pytest.mark.parametrize("integ", INTEGRATORS)
def test_same_seeds_bit_identical(integ):
    a = small_sim(N=500, chem={"seed": 2}, run_seed=7, integrator=integ)
    b = small_sim(N=500, chem={"seed": 2}, run_seed=7, integrator=integ)
    a.advance(800)
    b.advance(800)
    assert _same(full_state(a), full_state(b))


@pytest.mark.parametrize("integ", INTEGRATORS)
def test_different_seeds_differ(integ):
    a = small_sim(N=500, chem={"seed": 2}, run_seed=7, integrator=integ)
    b = small_sim(N=500, chem={"seed": 2}, run_seed=8, integrator=integ)
    a.advance(200)
    b.advance(200)
    assert not np.array_equal(a.pos, b.pos)


def test_integrators_differ():
    a = small_sim(N=300, chem={"seed": 2}, run_seed=7, integrator="lm")
    b = small_sim(N=300, chem={"seed": 2}, run_seed=7, integrator="euler")
    a.advance(10)
    b.advance(10)
    assert not np.array_equal(a.pos, b.pos)


@pytest.mark.parametrize("integ", INTEGRATORS)
def test_threads_and_chunking_invariant(integ):
    n0 = numba.get_num_threads()
    try:
        numba.set_num_threads(1)
        a = small_sim(N=800, chem={"seed": 3}, run_seed=3, integrator=integ)
        a.advance(600)
        numba.set_num_threads(max(2, n0))
        b = small_sim(N=800, chem={"seed": 3}, run_seed=3, integrator=integ)
        for n in (1, 99, 100, 150, 250):          # uneven chunks, including single steps
            b.advance(n)
    finally:
        numba.set_num_threads(n0)
    assert _same(full_state(a), full_state(b))


@pytest.mark.parametrize("integ", INTEGRATORS)
def test_checkpoint_resume_bit_identical(tmp_path, integ):
    a = small_sim(N=400, chem={"seed": 1}, run_seed=2, integrator=integ)
    a.advance(300)
    a.save(str(tmp_path / "ck.npz"))
    a.advance(300)
    b = small_sim(N=400, chem={"seed": 1}, run_seed=2, integrator=integ)
    b.load(str(tmp_path / "ck.npz"))
    b.advance(300)
    assert _same(full_state(a), full_state(b))
