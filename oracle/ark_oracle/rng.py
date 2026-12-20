"""Counter-based randomness (§10.1, ADR-0003): Philox4x32-10.

Exact contract (a GPU engine must reproduce this bit-for-bit):

* ``philox4x32_10(c0, c1, c2, c3, k0, k1)`` is Random123's Philox4x32 with 10
  rounds. Round: ``(hi0, lo0) = mulhilo32(0xD2511F53, c0)``,
  ``(hi1, lo1) = mulhilo32(0xCD9E8D57, c2)``,
  ``c = (hi1 ^ c1 ^ k0, lo1, hi0 ^ c3 ^ k1, lo0)``; between rounds the key is
  bumped by ``(0x9E3779B9, 0xBB67AE85)`` mod 2^32.
* Key derivation (§10.1, v0.2): for a 64-bit seed ``s`` and a purpose id ``p``
  (enum `Purpose` below), ``key = (s & 0xFFFFFFFF, (s >> 32) ^ p)``.
* Counter layout for a draw: ``(step, index, extra, 0)`` with all words taken
  mod 2^32. ``step`` is the 0-based global step, ``index`` the atom id (or other
  index given per call site), ``extra`` the sub-draw number (0 unless stated).
  Purpose is in the key, never in the counter.
* Uniforms: ``u53(w0, w1) = ((w0 >> 5) * 2^26 + (w1 >> 6)) * 2^-53`` in [0, 1)
  (exact in float64). ``u24(w) = (w >> 8) * 2^-24`` (float32 engines).
  One Philox call yields two u53 values: (w0, w1) and (w2, w3).
* SPEC-AMBIGUITY (§10.1 "Box–Muller on the four words"), our word assignment —
  Normals (Box–Muller): with ``u1 = u53(w0, w1)``, ``u2 = u53(w2, w3)``,
  ``rad = sqrt(-2 ln(1 - u1))``, ``z0 = rad cos(2π u2)``, ``z1 = rad sin(2π u2)``.
  Philox words and uniforms are bit-exact everywhere; normals additionally
  depend on the libm used for log/cos/sin (agree to ~1 ulp).
"""
from __future__ import annotations

from enum import IntEnum

import numpy as np
from numba import njit

MASK32 = np.uint64(0xFFFFFFFF)
M0 = np.uint64(0xD2511F53)
M1 = np.uint64(0xCD9E8D57)
W0 = np.uint64(0x9E3779B9)
W1 = np.uint64(0xBB67AE85)
U32 = np.uint64(32)
SH5 = np.uint64(5)
SH6 = np.uint64(6)
SH8 = np.uint64(8)


class Purpose(IntEnum):
    """§10.1 purpose ids (part of the key). Never reuse an id for a new purpose."""
    CHEM = 1     # §3.5 chemistry draws (keyed by chemistry seed)
    INIT = 2     # initial placement (keyed by run seed)
    MOVE = 3     # §5 Brownian noise
    ORDER = 4    # §6.2 visit order
    PROPOSE = 5  # §6.2 p_att coin
    KIND = 6     # §6.2 pair move vs Swap coin
    PICK1 = 7    # §6.2 first pick (j, or a for Swap)
    PICK2 = 8    # §6.2 second pick (c for Swap)
    ACCEPT = 9   # §6.4 acceptance uniform
    BEND = 10    # ADR-0017 candidate: per-type κ_t, ψ0_t draws (keyed by chemistry seed)
    # §6.7 excitation channel (spec v0.3-draft, ADR-0022); keyed by run seed. Id 10 is never reused.
    XORDER = 11    # §6.7 visit order
    XPROPOSE = 12  # §6.7 p_x attempt coin
    XKIND = 13     # §6.7 flip vs coupled coin
    XPICK = 14     # §6.7 coupled partner pick from N_b
    XACCEPT = 15   # §6.7 acceptance uniform (§6.4 rule)


PURPOSE_CHEM = int(Purpose.CHEM)
PURPOSE_INIT = int(Purpose.INIT)
PURPOSE_MOVE = int(Purpose.MOVE)

TWO_PI = 6.283185307179586
INV_2_53 = 1.0 / 9007199254740992.0
INV_2_24 = 1.0 / 16777216.0


@njit(cache=True, inline="always")
def philox4x32_10(c0, c1, c2, c3, k0, k1):
    """Philox4x32-10. Inputs are uint64 holding 32-bit values; returns 4 uint64."""
    c0 = np.uint64(c0) & MASK32
    c1 = np.uint64(c1) & MASK32
    c2 = np.uint64(c2) & MASK32
    c3 = np.uint64(c3) & MASK32
    k0 = np.uint64(k0) & MASK32
    k1 = np.uint64(k1) & MASK32
    for r in range(10):
        p0 = M0 * c0
        p1 = M1 * c2
        hi0 = p0 >> U32
        lo0 = p0 & MASK32
        hi1 = p1 >> U32
        lo1 = p1 & MASK32
        n0 = (hi1 ^ c1 ^ k0) & MASK32
        n2 = (hi0 ^ c3 ^ k1) & MASK32
        c0 = n0
        c1 = lo1
        c2 = n2
        c3 = lo0
        k0 = (k0 + W0) & MASK32
        k1 = (k1 + W1) & MASK32
    return c0, c1, c2, c3


@njit(cache=True, inline="always")
def u53(w0, w1):
    """Uniform in [0, 1) from the top 27 bits of w0 and top 26 bits of w1."""
    return (float(w0 >> SH5) * 67108864.0 + float(w1 >> SH6)) * INV_2_53


@njit(cache=True, inline="always")
def u24(w):
    return float(w >> SH8) * INV_2_24


@njit(cache=True, inline="always")
def uniforms2(k0, k1, c0, c1, c2):
    """Two u53 uniforms from one Philox call at counter (c0, c1, c2, 0)."""
    w0, w1, w2, w3 = philox4x32_10(c0, c1, c2, 0, k0, k1)
    return u53(w0, w1), u53(w2, w3)


@njit(cache=True, inline="always")
def normals2(k0, k1, c0, c1, c2):
    """Two standard normals (Box–Muller) from one Philox call."""
    a, b = uniforms2(k0, k1, c0, c1, c2)
    rad = np.sqrt(-2.0 * np.log(1.0 - a))
    th = TWO_PI * b
    return rad * np.cos(th), rad * np.sin(th)


@njit(cache=True, inline="always")
def key32(k0, k1, c0, c1, c2):
    """A 32-bit sort key (word 0) from one Philox call."""
    w0, w1, w2, w3 = philox4x32_10(c0, c1, c2, 0, k0, k1)
    return w0


def derive_key(seed: int, purpose: int) -> tuple[int, int]:
    """Philox key for (seed, purpose) (§10.1 v0.2): (s & 0xFFFFFFFF, (s >> 32) ^ purpose)."""
    s = int(seed) & 0xFFFFFFFFFFFFFFFF
    return s & 0xFFFFFFFF, ((s >> 32) ^ int(purpose)) & 0xFFFFFFFF


@njit(cache=True, inline="always")
def pick_index(w, n):
    """§6.2 v0.2 uniform pick in 0..n−1 from a 32-bit word: (w · n) >> 32."""
    return np.int64((w * np.uint64(n)) >> U32)


def philox_py(ctr, key):
    """Convenience wrapper: python ints in, list of 4 python ints out."""
    w = philox4x32_10(ctr[0], ctr[1], ctr[2], ctr[3], key[0], key[1])
    return [int(x) for x in w]
