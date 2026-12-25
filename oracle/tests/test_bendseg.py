"""ADR-0017 candidate law (PROPOSED): bond bending stiffness + soft non-crossing segments,
behind RunConfig.law_bend_noncross (default off).

  * flag off: spec v0.2.3 bit-identical (state hashes recorded from the v0.2.3 code at
    commit 2a62fb3 before the law was added) and v0.2.3 chemistry draws unchanged;
  * analytic forces = −∇U (finite differences) for the elementary terms and full systems;
  * cell-list energies = brute force; per-atom split sums to U;
  * detailed balance: frozen-position bond-state statistics = exact Boltzmann enumeration
    over every valence-respecting bond set, with an independent energy implementation;
  * ledger closure, cache patches, determinism (threads, chunking, checkpoint/resume).
"""
import hashlib
import itertools
import math

import numba
import numpy as np
import pytest

from ark_oracle.bendseg import bend_term, extra_energy_bruteforce, extra_forces, seg_pair
from ark_oracle.chemistry import Chemistry
from ark_oracle.config import RunConfig
from ark_oracle.energy import forces_energies, u_b, u_nb
from ark_oracle.simulation import Simulation
from conftest import full_state, here, small_sim


def _hash(sim):
    st = full_state(sim)
    m = hashlib.sha256()
    for k in sorted(st):
        m.update(k.encode())
        m.update(np.ascontiguousarray(st[k]).tobytes())
    return m.hexdigest()


def _law_sim(N=400, chem=None, run_seed=1, vents=(), L=None, **phys):
    cfg = RunConfig(N=N, L=L, run_seed=run_seed, chemistry=chem or {"seed": 1004}, vents=list(vents),
                    physics_overrides=phys, law_bend_noncross=True)
    return Simulation(cfg)


def _polymer_chem(kappa=20.0, psi0_deg=150.0, valence=2, B=-8.0, eps=0.0):
    return {"designed": {"valence": [valence], "eps": [[eps]], "B": [[B]], "kappa": [kappa],
                         "psi0": [math.radians(psi0_deg)], "label": "ADR-0017 test polymer"}}


# ---------------------------------------------------------------- flag off = v0.2.3

V023 = [  # (small_sim kwargs, sha256 of the full state after 1000 steps), from the v0.2.3 code
    (dict(N=500, chem={"seed": 2}, run_seed=7),
     "9d2875a8cdbb06240481de24789971044953830e601b9b6934db3aac999f04ca"),
    (dict(N=400, chem={"seed": 1004}, run_seed=3, vents=[{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}]),
     "e34b16b68397e1c7a80ca23de3011ebda26aa0dc708f9f34fe67d4451db3ddb3"),
]


@pytest.mark.parametrize("case", range(len(V023)))
def test_flag_off_bit_identical_to_v023(case):
    kw, h = V023[case]
    sim = small_sim(**kw)
    assert not sim.bn
    sim.advance(1000)
    assert _hash(sim) == here(h)


def test_v023_chemistry_draws_unchanged():
    """CHEM-stream tables of seeds 1–20 and the exp-003/005 seeds 1001–1120 (v0.2.3 hash)."""
    m = hashlib.sha256()
    for seed in list(range(1, 21)) + list(range(1001, 1121)):
        c = Chemistry.from_seed(seed)
        for a in (np.int64(c.K), c.valence.astype(np.int64), c.fractions, c.eps, c.B, c.lam, c.counts(2000)):
            m.update(np.ascontiguousarray(a).tobytes())
    assert m.hexdigest() == here("2fa95b20c88c9ee5bcab6f8cdbda910922039edb2115ee2ebe2aac28cc32972d")


def test_bend_draws_prior_and_separate_stream():
    ks, ps = [], []
    for seed in range(1001, 1121):
        c = Chemistry.from_seed(seed)
        k, p = c.bend_params()
        assert len(k) == c.K
        ks += list(k)
        ps += list(p)
        k2, p2 = Chemistry.draw_bend(seed, c.K)
        assert np.array_equal(k, k2) and np.array_equal(p, p2)
    ks, ps = np.array(ks), np.array(ps)
    assert ks.min() >= 0 and ks.max() <= 20.0 and 8 < ks.mean() < 12
    assert ps.min() >= 2 * np.pi / 3 and ps.max() <= np.pi
    # Track A override and the designed default
    c = Chemistry.from_config(_polymer_chem(kappa=7.0, psi0_deg=150.0))
    k, p = c.bend_params()
    assert k[0] == 7.0 and abs(p[0] - math.radians(150)) < 1e-15
    c = Chemistry.from_config({"designed": {"valence": [2], "B": [[-1.0]]}})
    assert np.array_equal(c.bend_params()[0], [0.0])


def test_law_with_zero_constants_equals_v023():
    """κ = 0 and A_s = 0: the law code path adds exact zeros -> the v0.2.3 trajectory."""
    kw, h = V023[0]
    cfg = RunConfig(N=kw["N"], run_seed=kw["run_seed"], chemistry={"designed": {}}, law_bend_noncross=True)
    c = Chemistry.from_seed(2)
    chem = Chemistry.designed(c.valence, fractions=c.fractions, eps=c.eps, B=c.B, lam=c.lam, kappa=np.zeros(c.K))
    cfg.physics_overrides = {"A_s": 0.0}
    a = Simulation(cfg, chem=chem)
    b = small_sim(**kw)
    a.advance(400)
    b.advance(400)
    assert a.bn
    for k in ("pos", "bonds", "F", "E", "Q", "R", "totals"):
        assert np.array_equal(getattr(a, k), getattr(b, k)), k


# ---------------------------------------------------------------- elementary terms

def _bend_ref(a, b, kap, psi0):
    D = a @ b
    Z = a[0] * b[1] - a[1] * b[0]
    return kap * (1 - math.cos(math.atan2(abs(Z), D) - psi0))


def test_bend_term_value_and_gradient():
    rng = np.random.default_rng(1)
    psi0 = 2.4
    c0, s0 = math.cos(psi0), math.sin(psi0)
    cases = [rng.normal(size=4) for _ in range(300)]
    # near-singular geometries: almost straight and almost folded back
    for eps in (1e-3, 1e-5):
        cases += [np.array([1.0, 0.0, -1.1, eps]), np.array([1.0, 0.0, -1.1, -eps]),
                  np.array([1.0, 0.0, 0.9, eps]), np.array([0.7, 0.3, 1.4, 0.6 + eps])]
    h = 1e-7
    for v in cases:
        a, b = v[:2], v[2:]
        U, gax, gay, gbx, gby = bend_term(a[0], a[1], b[0], b[1], 13.0, c0, s0)
        assert abs(U - _bend_ref(a, b, 13.0, psi0)) < 1e-11
        g = np.array([gax, gay, gbx, gby])
        assert np.all(np.isfinite(g)) and np.abs(g).max() < 13.0 * 3.0 / min(np.hypot(*a), np.hypot(*b))
        Z = a[0] * b[1] - a[1] * b[0]
        if abs(Z) < 1e-4 * np.hypot(*a) * np.hypot(*b):
            continue      # FD across the ψ = 0, π ridge is not a derivative
        for q in range(4):
            vp, vm = v.copy(), v.copy()
            vp[q] += h
            vm[q] -= h
            fd = (_bend_ref(vp[:2], vp[2:], 13.0, psi0) - _bend_ref(vm[:2], vm[2:], 13.0, psi0)) / (2 * h)
            assert abs(fd - g[q]) < 2e-6 * max(1.0, abs(fd)), (v, q, fd, g[q])


def _segdist_ref(P0, P1, R0, R1):
    """Independent: dense sampling of segment 1 + exact point-to-segment distance (upper bound
    within ~1e-6 of the true minimum for unit-scale segments), 0 for a proper crossing."""
    def ccw(A, B, C):
        return (B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0])
    if ccw(P0, P1, R0) * ccw(P0, P1, R1) < 0 and ccw(R0, R1, P0) * ccw(R0, R1, P1) < 0:
        return 0.0
    t = np.linspace(0, 1, 200001)[:, None]
    X = P0 + t * (P1 - P0)
    d = R1 - R0
    u = np.clip(((X - R0) @ d) / (d @ d), 0, 1)[:, None]
    return float(np.min(np.hypot(*(X - (R0 + u * d)).T)))


def test_seg_pair_distance_and_forces():
    rng = np.random.default_rng(2)
    L = 20.0
    As, sigs = 100.0, 0.5
    n_active = 0
    for trial in range(400):
        c = rng.uniform(5, 15, 2)
        pos = np.zeros((4, 2))
        pos[0] = c + rng.normal(scale=0.5, size=2)
        pos[1] = pos[0] + rng.normal(scale=0.7, size=2)
        pos[2] = c + rng.normal(scale=0.5, size=2)
        pos[3] = pos[2] + rng.normal(scale=0.7, size=2)
        if trial % 50 == 0:                       # parallel / collinear-ish special cases
            pos[2] = pos[0] + [0.1, 0.3]
            pos[3] = pos[1] + [0.1, 0.3]
        out = seg_pair(0, 1, 2, 3, pos, L, As, sigs)
        d = out[1]
        dref = _segdist_ref(pos[0], pos[1], pos[2], pos[3])
        if d < sigs:
            assert abs(d - dref) < 1e-5, (trial, d, dref)
            assert abs(out[0] - 0.5 * As * (1 - d / sigs) ** 2) < 1e-12
        else:
            assert dref >= sigs - 1e-5 and out[0] == 0.0
        F = np.array(out[2:]).reshape(4, 2)
        assert np.abs(F.sum(0)).max() < 1e-9            # translation invariance
        if trial % 50 == 0 or not (0.01 < d < sigs - 0.01):
            continue      # exactly parallel: tie between endpoints = kink, FD is not a derivative
        n_active += 1
        h = 1e-7
        for i in range(4):
            for ax in range(2):
                pp, pm = pos.copy(), pos.copy()
                pp[i, ax] += h
                pm[i, ax] -= h
                fd = -(seg_pair(0, 1, 2, 3, pp, L, As, sigs)[0] - seg_pair(0, 1, 2, 3, pm, L, As, sigs)[0]) / (2 * h)
                assert abs(fd - F[i, ax]) < 1e-4 * max(1.0, abs(fd)), (trial, i, ax, fd, F[i, ax])
    assert n_active > 40


def test_seg_pair_minimum_image():
    L = 10.0
    pos = np.array([[9.8, 5.0], [0.6, 5.0], [0.2, 5.3], [0.2, 6.5]])   # bond 0-1 wraps in x
    U, d = seg_pair(0, 1, 2, 3, pos, L, 100.0, 0.5)[:2]
    assert abs(d - 0.3) < 1e-12 and U > 0


# ---------------------------------------------------------------- full systems

HOT = [{"x": 10.0, "y": 10.0, "R": 100.0, "T": 3.0}]   # uniform T = 3: stretched bonds, segment contacts
# (at T = 1 the core repulsion alone keeps non-adjacent bonds ≥ 0.5σ apart almost always)


def _polymer_state(steps=3000, N=500, run_seed=2, **kw):
    sim = _law_sim(N=N, chem=_polymer_chem(**kw), run_seed=run_seed, vents=HOT)
    sim.advance(steps)
    k = 0
    while sim.extra_U()[1] < 0.1 and k < 20:     # stop at a state with segment terms active
        sim.advance(50)
        k += 1
    return sim


@pytest.fixture(scope="module")
def polymer():
    sim = _polymer_state()
    Ub, Us = sim.extra_U()
    assert (sim.bonds >= 0).sum() // 2 > 150 and Ub > 1.0 and Us > 0.1, (Ub, Us)
    return sim


def test_energy_cell_list_equals_bruteforce(polymer):
    s = polymer
    a = s.extra_U()
    b = extra_energy_bruteforce(s.pos, s.types, s.bonds, s.L, s.kappa, s.bc0, s.bs0, s.P)
    assert abs(a[0] - b[0]) < 1e-10 and abs(a[1] - b[1]) < 1e-10


def test_per_atom_energies_sum_to_U(polymer):
    U = polymer.recompute_U()
    assert abs(polymer.E.sum() - U) < 1e-9 * max(1.0, abs(U))


def test_cached_forces_match_fresh_after_reactions(polymer):
    """F, E patched by accepted reactions = a fresh evaluation (exact up to rounding)."""
    s = polymer
    s.advance(500)
    F = np.zeros_like(s.F)
    E = np.zeros_like(s.E)
    c = s.cells
    forces_energies(s.pos, s.types, s.bonds, s.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms, s.eps, s.Btab,
                    s.P, F, E)
    extra_forces(s.pos, s.types, s.bonds, s.L, s.kappa, s.bc0, s.bs0, s.P, F, E)
    assert s.totals[1] + s.totals[2] + s.totals[3] > 0
    assert np.abs(F - s.F).max() < 1e-9 and np.abs(E - s.E).max() < 1e-9
    # reactions only (frozen positions) also keep the caches exact
    s.advance(2000, do_move=False)
    F[:] = 0.0
    E[:] = 0.0
    forces_energies(s.pos, s.types, s.bonds, s.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms, s.eps, s.Btab,
                    s.P, F, E)
    extra_forces(s.pos, s.types, s.bonds, s.L, s.kappa, s.bc0, s.bs0, s.P, F, E)
    assert np.abs(F - s.F).max() < 1e-9 and np.abs(E - s.E).max() < 1e-9


@pytest.mark.parametrize("which", ["polymer", "random"])
def test_forces_are_minus_gradient_with_law(which, polymer):
    if which == "polymer":
        sim = polymer
    else:
        sim = _law_sim(N=400, chem={"seed": 1004}, run_seed=4)
        sim.advance(3000)
    h = 1e-6
    rng = np.random.default_rng(0)
    deg = (sim.bonds >= 0).sum(1)
    cand = np.nonzero(deg > 0)[0]
    worst = 0.0
    for i in rng.choice(cand, min(40, len(cand)), replace=False):
        for ax in range(2):
            x0 = sim.pos[i, ax]
            sim.pos[i, ax] = x0 + h
            sim.cells.build(sim.pos, sim.L)
            up = sim.recompute_U()
            sim.pos[i, ax] = x0 - h
            sim.cells.build(sim.pos, sim.L)
            um = sim.recompute_U()
            sim.pos[i, ax] = x0
            sim.cells.build(sim.pos, sim.L)
            fd = -(up - um) / (2 * h)
            worst = max(worst, abs(fd - sim.F[i, ax]) / max(1.0, abs(fd)))
    assert worst < 1e-5, worst


def test_ledger_closure_with_law_and_vent():
    sim = _law_sim(N=500, chem={"seed": 1004}, run_seed=5, vents=[{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}])
    for _ in range(16):
        sim.advance(250)
        c = sim.ledger_check()
        assert c["ledger_ok"] and c["atoms_ok"] and c["bonds_ok"], c
    assert sim.totals[1] > 0 and sim.totals[2] > 0 and sim.extra_U()[0] > 0


def test_ledger_closure_polymer_with_segments():
    sim = _law_sim(N=400, chem=_polymer_chem(kappa=20.0, valence=3), run_seed=6, vents=HOT)
    seg_seen = 0.0
    for _ in range(12):
        sim.advance(250)
        c = sim.ledger_check()
        assert c["ledger_ok"] and c["atoms_ok"] and c["bonds_ok"], c
        seg_seen = max(seg_seen, sim.extra_U()[1])
    assert seg_seen > 0.0 and sim.totals[3] > 0


# ---------------------------------------------------------------- determinism

def test_law_determinism_threads_chunks_checkpoint(tmp_path):
    n0 = numba.get_num_threads()
    try:
        numba.set_num_threads(1)
        a = _law_sim(N=500, chem={"seed": 1004}, run_seed=3)
        a.advance(600)
        numba.set_num_threads(max(2, n0))
        b = _law_sim(N=500, chem={"seed": 1004}, run_seed=3)
        for n in (1, 99, 100, 150, 250):
            b.advance(n)
    finally:
        numba.set_num_threads(n0)
    sa, sb = full_state(a), full_state(b)
    assert all(np.array_equal(sa[k], sb[k]) for k in sa)
    a.save(str(tmp_path / "ck.npz"))
    a.advance(300)
    c = _law_sim(N=500, chem={"seed": 1004}, run_seed=3)
    c.load(str(tmp_path / "ck.npz"))
    c.advance(300)
    sa, sc = full_state(a), full_state(c)
    assert all(np.array_equal(sa[k], sc[k]) for k in sa)
    d = small_sim(N=500, chem={"seed": 1004}, run_seed=3)     # flag off differs
    d.advance(600)
    assert not np.array_equal(d.pos, b.pos)


# ---------------------------------------------------------------- detailed balance (§6.4)

# Four atoms of one valence-2 type. Bonds possible (r < r_react): AB, AC, BC, CD. Bond CD's
# end C sits 0.4σ above the middle of AB, so AB and CD (no shared atom) have U_seg = 2 kT;
# every pair of bonds at A, B or C makes an angle with κ = 3, ψ0 = 150°.
DB_POS = [[3.0, 3.0], [4.2, 3.0], [3.6, 3.4], [3.6, 4.6]]
DB_KAP, DB_PSI0 = 3.0, math.radians(150.0)


def _db_chem():
    return {"designed": {"valence": [2], "eps": [[0.5]], "B": [[-3.0]], "kappa": [DB_KAP], "psi0": [DB_PSI0],
                         "label": "ADR-0017 detailed-balance test"}}


def _db_exact(sim, T, law=True, seg=True):
    """Independent energies: pair terms + κ(1 − cos(atan2(|Z|, D) − ψ0)) + segment sampling."""
    N = sim.N
    pos = sim.pos
    P = sim.P
    pairs = [(i, j, float(np.hypot(*(pos[i] - pos[j])))) for i, j in itertools.combinations(range(N), 2)
             if np.hypot(*(pos[i] - pos[j])) < sim.phys.r_react]
    probs = {}
    for mask in range(1 << len(pairs)):
        bset = [(i, j) for k, (i, j, r) in enumerate(pairs) if mask >> k & 1]
        deg = np.zeros(N, int)
        for i, j in bset:
            deg[i] += 1
            deg[j] += 1
        if np.any(deg > sim.valence[sim.types]):
            continue
        E = 0.0
        for k, (i, j, r) in enumerate(pairs):
            if mask >> k & 1:
                E += u_b(r, sim.Btab[0, 0], P[2], P[3])[0]
            else:
                E += u_nb(r, sim.eps[0, 0], P[0], P[1], P[13])[0]
        if law:
            for c in range(N):
                nb = sorted([j for i, j in bset if i == c] + [i for i, j in bset if j == c])
                for i, k in itertools.combinations(nb, 2):
                    E += _bend_ref(pos[i] - pos[c], pos[k] - pos[c], DB_KAP, DB_PSI0)
            for (p, q), (r, s) in itertools.combinations(bset, 2):
                if seg and len({p, q, r, s}) == 4:
                    d = _segdist_ref(pos[p], pos[q], pos[r], pos[s])
                    if d < 0.5:
                        E += 50.0 * (1 - d / 0.5) ** 2
        probs[frozenset(bset)] = math.exp(-E / T)
    Z = sum(probs.values())
    return {k: v / Z for k, v in probs.items()}


def _batch_z(x, p, nb=50):
    """(mean − p) / batch-means standard error (correlated samples)."""
    x = np.asarray(x, float)
    bm = x[: len(x) // nb * nb].reshape(nb, -1).mean(1)
    se = max(bm.std(ddof=1) / math.sqrt(nb), 1e-4)
    return (x.mean() - p) / se


@pytest.mark.parametrize("Tv", [1.0, 2.5])
def test_bond_states_boltzmann_with_law(Tv):
    """G0 = G0s = 0 for fast mixing (with G0 = 1.5 the dominant state's samples are correlated
    over ~100 samples and an ad hoc error factor is unreliable; we use batch means instead)."""
    vents = [] if Tv == 1.0 else [{"x": 5.0, "y": 5.0, "R": 50.0, "T": Tv}]
    cfg = RunConfig(N=4, L=12.0, run_seed=11, chemistry=_db_chem(), vents=vents,
                    physics_overrides={"p_att": 0.2, "G0": 0.0, "G0s": 0.0}, law_bend_noncross=True)
    sim = Simulation(cfg)
    sim.pos[:] = np.asarray(DB_POS)
    sim._refresh()
    sim.U0 = sim.recompute_U()
    exact = _db_exact(sim, Tv)
    off = _db_exact(sim, Tv, law=False)
    # the fixture is sensitive: the law changes the equilibrium a lot ...
    assert 0.5 * sum(abs(exact[k] - off[k]) for k in exact) > 0.15
    # ... and the segment term alone changes P(AB and CD bonded) several-fold
    both = [k for k in exact if (0, 1) in k and (2, 3) in k]
    p_both = sum(exact[k] for k in both)
    noseg = _db_exact(sim, Tv, seg=False)
    p_both_noseg = sum(noseg[k] for k in both)
    assert p_both_noseg > 1.5 * p_both
    nsamp = 100000
    series = np.zeros(nsamp, dtype=np.int64)
    keys = sorted(exact, key=lambda k: -exact[k])
    index = {k: n for n, k in enumerate(keys)}
    n0 = numba.get_num_threads()
    numba.set_num_threads(1)
    try:
        sim.advance(2500, do_move=False)
        for t in range(nsamp):
            sim.advance(5, do_move=False)
            s = frozenset((i, int(j)) for i in range(sim.N) for j in sim.bonds[i] if j > i)
            assert s in index, s
            series[t] = index[s]
    finally:
        numba.set_num_threads(n0)
    freq = np.bincount(series, minlength=len(keys)) / nsamp
    tvd = 0.5 * sum(abs(freq[n] - exact[k]) for n, k in enumerate(keys))
    assert tvd < 0.02, tvd
    for n, k in enumerate(keys[:6]):
        z = _batch_z(series == n, exact[k])
        assert abs(z) < 5, (sorted(k), freq[n], exact[k], z)
    xb = np.isin(series, [index[k] for k in both])
    assert abs(_batch_z(xb, p_both)) < 5, (xb.mean(), p_both)
    assert _batch_z(xb, p_both_noseg) < -5               # the no-segment-term value is rejected
    assert sim.totals[3] > 0                              # Swaps accepted too
    c = sim.ledger_check()
    assert c["ledger_ok"], c
