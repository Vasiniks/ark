"""§10.1 Philox4x32-10 and draw helpers."""
import numpy as np

from ark_oracle.rng import Purpose, derive_key, philox_py, pick_index, u53, uniforms2


def test_philox_known_answers():
    # Random123 kat_vectors, philox4x32 10 rounds.
    kat = [
        ([0, 0, 0, 0], [0, 0], [0x6627E8D5, 0xE169C58D, 0xBC57AC4C, 0x9B00DBD8]),
        ([0xFFFFFFFF] * 4, [0xFFFFFFFF] * 2, [0x408F276D, 0x41C83B0E, 0xA20BC7C6, 0x6D5451FD]),
        ([0x243F6A88, 0x85A308D3, 0x13198A2E, 0x03707344], [0xA4093822, 0x299F31D0],
         [0xD16CFE09, 0x94FDCCEB, 0x5001E420, 0x24126EA1]),
    ]
    for ctr, key, want in kat:
        assert philox_py(ctr, key) == want


def test_reproducible_and_counter_sensitive():
    k = derive_key(12345, Purpose.MOVE)
    a = philox_py([7, 3, 0, 0], k)
    assert a == philox_py([7, 3, 0, 0], k)
    assert a != philox_py([7, 4, 0, 0], k)
    assert a != philox_py([8, 3, 0, 0], k)


def test_key_scheme_v02():
    s = (5 << 32) | 77
    assert derive_key(s, 3) == (77, 5 ^ 3)
    assert derive_key(1, Purpose.ORDER) != derive_key(1, Purpose.ACCEPT)


def test_uniforms_and_picks():
    vals = np.array([uniforms2(1, 2, 0, i, 0) for i in range(20000)])
    assert vals.min() >= 0.0 and vals.max() < 1.0
    assert abs(vals.mean() - 0.5) < 0.01
    assert u53(np.uint64(0xFFFFFFFF), np.uint64(0xFFFFFFFF)) < 1.0
    for n in [1, 2, 3, 7, 100]:
        assert pick_index(np.uint64(0), n) == 0
        assert pick_index(np.uint64(0xFFFFFFFF), n) == n - 1
    picks = np.bincount([pick_index(np.uint64(philox_py([0, i, 0, 0], (9, 9))[0]), 5) for i in range(20000)])
    assert np.all(np.abs(picks / 20000 - 0.2) < 0.015)
