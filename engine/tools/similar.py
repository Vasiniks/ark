"""Similar molecules, not only exact copies (exp-026, exp-027).

A fragment is an atom with its bonded partners: its type and the sorted types of its neighbours. A molecule is the collection of its fragments.
Likeness of two molecules = shared fragments / all fragments of both (1 for exact copies). *Relatives* have a likeness of at least LIKE.

  family      chance that two large molecules of a world are relatives
  neighbours  relatives closer than 20 σ, over the number expected if the molecules were dealt out over the same places (far zone)
  spot        the molecule with the most relatives around it, against the same deals (finds one single place)
"""
import numba as nb
import numpy as np

import bigworld as B

LIKE, REG = 0.6, B.REGIONS ** 2


def fragments(ty, b, mol, use):
    """Sorted fragment codes of every molecule in `use`: (start, codes). ty: types, b: bonds (-1 = none), mol: molecule index of each atom."""
    k = np.where(b >= 0, ty[np.maximum(b, 0)] + 1, 0)
    k.sort(1)
    code = ty.astype(np.int64)
    for q in range(k.shape[1]):
        code = code * 10 + k[:, q]
    new = np.full(mol.max() + 1, -1, np.int64)
    new[use] = np.arange(len(use))
    m = new[mol]
    keep = m >= 0
    o = np.lexsort((code[keep], m[keep]))
    return np.concatenate([[0], np.cumsum(np.bincount(m[keep], minlength=len(use)))]), code[keep][o]


@nb.njit(cache=True)
def alike(s, f, i, j, like):
    a, b, ea, eb, c = s[i], s[j], s[i + 1], s[j + 1], 0
    n = (ea - a) + (eb - b)
    if min(ea - a, eb - b) < like * max(ea - a, eb - b):                      # sizes too different to reach the bar
        return False
    while a < ea and b < eb:
        if f[a] == f[b]:
            c += 1
            a += 1
            b += 1
        elif f[a] < f[b]:
            a += 1
        else:
            b += 1
    return c >= like * (n - c) - 1e-9


@nb.njit(cache=True, parallel=True)
def pairs_alike(s, f, p, q, like):
    out = np.zeros(len(p), np.bool_)
    for x in nb.prange(len(p)):
        out[x] = alike(s, f, p[x], q[x], like)
    return out


@nb.njit(cache=True, parallel=True)
def share(s, f, sample, like):
    """For every molecule: the share of the sample that are its relatives."""
    n = len(s) - 1
    out = np.zeros(n)
    for i in nb.prange(n):
        c = 0
        for j in sample:
            if j != i and alike(s, f, i, j, like):
                c += 1
        out[i] = c / len(sample)
    return out


def regions(cen, L):
    r = np.floor(cen / L * B.REGIONS).astype(int) % B.REGIONS
    return r[:, 0] * B.REGIONS + r[:, 1]


def random_pairs(m, n, rng):
    p, q = rng.integers(m, size=n), rng.integers(m - 1, size=n)
    return p, q + (q >= p)


def tally(s, f, reg, rng, n=2_000_000, like=LIKE):
    """Random pairs, counted by the regions of both: (relatives, all), each REG x REG. Fewer pairs in small worlds: every pair counts once on average."""
    m = len(s) - 1
    if m < 2:
        return np.zeros((2, REG, REG))
    p, q = random_pairs(m, min(n, m * (m - 1) // 2), rng)
    a, k = pairs_alike(s, f, p, q, like), reg[p] * REG + reg[q]
    return np.stack([np.bincount(k[a], minlength=REG ** 2), np.bincount(k, minlength=REG ** 2)]).reshape(2, REG, REG).astype(float)


def chance(T, skip=None):
    """Relatives per pair from summed tallies, without the pairs that touch one region."""
    if skip is None:
        return T[0].sum() / max(T[1].sum(), 1)
    x = [t.sum() - t[skip].sum() - t[:, skip].sum() + t[skip, skip] for t in T]
    return x[0] / max(x[1], 1)


def log_ratio(f, a, b):
    """log f(a) / f(b) and z, leaving out each region in turn. f(world, skip) -> value."""
    full = np.log(max(f(a, None), 1e-12) / max(f(b, None), 1e-12))
    jk = np.array([np.log(max(f(a, r), 1e-12) / max(f(b, r), 1e-12)) for r in range(REG)])
    se = float(np.sqrt((REG - 1) * jk.var()))
    return float(np.exp(full)), float(full / se) if se > 0 else 0.0


def score(k, m):
    return np.where(k > m, k * np.log(np.maximum(k, 1) / np.maximum(m, 1e-9)) - (k - m), 0.0)


def spot(s, f, p, q, rng, deals=500, like=LIKE, sample=2000):
    """The highest score of any molecule for relatives around it, and the same for every deal of the molecules over the places."""
    n = len(s) - 1
    if n < 30 or not len(p):
        return None
    sh = np.maximum(share(s, f, rng.choice(n, min(sample, n), replace=False), like), 0.5 / min(sample, n))
    near = np.bincount(p, minlength=n) + np.bincount(q, minlength=n)            # neighbours of each place

    def best(d):                                                                # d[place] = molecule there
        a = pairs_alike(s, f, d[p], d[q], like)
        k = np.bincount(p[a], minlength=n) + np.bincount(q[a], minlength=n)
        return float(score(k, near * sh[d]).max())
    seen = best(np.arange(n))
    deal = np.array([best(rng.permutation(n)) for _ in range(deals)])
    return {"score": seen, "p": float((1 + (deal >= seen).sum()) / (1 + deals)), "chance99": float(np.quantile(deal, 0.99))}
