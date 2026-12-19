"""§10 determinism: same seeds -> bit-identical state; thread count, chunking and
checkpoint/resume do not change results; different seeds differ."""
import numba
import numpy as np

from conftest import full_state, small_sim


def _same(a, b):
    return all(np.array_equal(a[k], b[k]) for k in a)


def test_same_seeds_bit_identical():
    a = small_sim(N=500, chem={"seed": 2}, run_seed=7)
    b = small_sim(N=500, chem={"seed": 2}, run_seed=7)
    a.advance(800)
    b.advance(800)
    assert _same(full_state(a), full_state(b))


def test_different_seeds_differ():
    a = small_sim(N=500, chem={"seed": 2}, run_seed=7)
    b = small_sim(N=500, chem={"seed": 2}, run_seed=8)
    a.advance(200)
    b.advance(200)
    assert not np.array_equal(a.pos, b.pos)


def test_threads_and_chunking_invariant():
    n0 = numba.get_num_threads()
    try:
        numba.set_num_threads(1)
        a = small_sim(N=800, chem={"seed": 3}, run_seed=3)
        a.advance(600)
        numba.set_num_threads(max(2, n0))
        b = small_sim(N=800, chem={"seed": 3}, run_seed=3)
        for _ in range(6):
            b.advance(100)
    finally:
        numba.set_num_threads(n0)
    assert _same(full_state(a), full_state(b))


def test_checkpoint_resume_bit_identical(tmp_path):
    a = small_sim(N=400, chem={"seed": 1}, run_seed=2)
    a.advance(300)
    a.save(str(tmp_path / "ck.npz"))
    a.advance(300)
    b = small_sim(N=400, chem={"seed": 1}, run_seed=2)
    b.load(str(tmp_path / "ck.npz"))
    b.advance(300)
    assert _same(full_state(a), full_state(b))
