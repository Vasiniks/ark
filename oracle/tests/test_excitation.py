"""ADR-0022 proposed law (spec v0.3-draft): excited-state carrier, §6.7 excitation channel.
Validation steps 1–4 of ADR-0022 plus the R4 ledger test and determinism.

  1. nesting: law off, and law on with p_x = 0, are v0.2.3 bit for bit (hashes recorded from the
     v0.2.3 code at commit 52c90cc, darwin-arm64); CHEM groups 0–3 unchanged (R2);
  2. exact detailed balance: per-visit kernels of the §6.2 sweep and the §6.7 channel built by
     enumeration (oracle primitives for N_b, ΔE, Λ, Λ̂, T), π K = π for Boltzmann on U_total, and
     the stationary law of the full step is π; plus a sampling test of the real oracle kernel;
  3. dead universe: excited fraction per type -> 1/(1 + e^{E*/T}), zero net flux, ledger closes;
  4. rates: (a) flip decay = k_att·½·e^{−G_x}, unchanged by catalysts; (b) catalysed loss follows
     Λ̂ = max and does not saturate with crowd size (the §6.3 sum would); (c) coupled rate lowered
     by Λ̂, clamped at 0;
  R4: ledger over coupled-Form-then-plain-Break cycles; determinism with the law on.
Small G_x and E* are used where a test needs speed; the formulas are general.
"""
import hashlib
import itertools
import json
import math
import pathlib
import sys

import numba
import numpy as np
import pytest

from ark_oracle.chemistry import Chemistry
from ark_oracle.config import SPEC_VERSION, SPEC_VERSION_EXCITATION, RunConfig
from ark_oracle.energy import u_b, u_nb
from ark_oracle.excitation import X_CBREAK, X_CFORM, catalysis_max
from ark_oracle.reactions import (T_BREAK, T_FORM, T_SWAP, acceptance, catalysis_pair, form_delta,
                                  gather_neighbors, pair_midpoint, swap_centroid, swap_lambda)
from ark_oracle.rng import Purpose, derive_key, philox_py
from ark_oracle.simulation import Simulation
from ark_oracle.temperature import temp_and_class
from conftest import full_state, small_sim


def _xsim(N=None, chem=None, L=None, run_seed=1, vents=(), positions=None, density=0.4, **phys):
    """Simulation with the ADR-0022 law on; optional hand-placed (type-block order) positions."""
    if positions is not None:
        N = len(positions)
    cfg = RunConfig(N=N, L=L, density=density, run_seed=run_seed, chemistry=chem or {"seed": 1},
                    vents=list(vents), physics_overrides=phys, law_excitation=True)
    sim = Simulation(cfg)
    if positions is not None:
        sim.pos[:] = np.asarray(positions, dtype=np.float64)
        sim._refresh()
        sim.U0 = sim.recompute_U()
    return sim


def _reset_U0(sim):
    sim.U0 = sim.recompute_U()


def _one_thread():
    class _C:
        def __enter__(self):
            self.n0 = numba.get_num_threads()
            numba.set_num_threads(1)

        def __exit__(self, *a):
            numba.set_num_threads(self.n0)
    return _C()


def _hash(*arrs):
    m = hashlib.sha256()
    for a in arrs:
        m.update(np.ascontiguousarray(a).tobytes())
    return m.hexdigest()


def _full_hash(sim):
    st = full_state(sim)
    m = hashlib.sha256()
    for k in sorted(st):
        m.update(k.encode())
        m.update(np.ascontiguousarray(st[k]).tobytes())
    return m.hexdigest()


# =============================================================== 1. nesting (§6.8, R2)

DRIVEN = dict(N=400, chem={"seed": 2}, run_seed=11, vents=[{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}])
# v0.2.3 code (commit 52c90cc), 2000 steps of the driven K = 6 run above
V023_POS_BONDS = "d5654514a1def7096cc768fe21bb65a646af1aef6035f6c892ed88071114bf37"
V023_FULL = "3274ee90711654b58352007bcc1459d8d777903a87d59c8d2f29bb1a64a2fb3d"
V023_CHEM = "b94eb2fc715ac87468db245281f3b1e91783bea16f524ca05a5accb4017c551b"
CHEM_SEEDS = (1, 2, 3, 7, 42, 1001, 1004)


def test_nesting_law_off_and_px0_bit_identical_to_v023():
    a = small_sim(**DRIVEN)
    assert not a.law_x and a.p_x == 0.0
    a.advance(2000)
    assert a.chem.K >= 3 and a.Q[1] != 0.0                       # multi-type and driven
    assert _hash(a.pos, a.bonds) == V023_POS_BONDS
    assert _full_hash(a) == V023_FULL                            # no new state keys with the law off
    cfg = RunConfig(N=DRIVEN["N"], run_seed=DRIVEN["run_seed"], chemistry=DRIVEN["chem"], vents=DRIVEN["vents"],
                    law_excitation=True, physics_overrides={"p_x": 0.0})
    b = Simulation(cfg)
    assert b.law_x and b.p_x == 0.0
    b.advance(2000)
    assert _hash(b.pos, b.bonds) == V023_POS_BONDS
    assert not b.e.any() and b.xtotals.sum() == 0


def test_chem_groups_0_to_3_unchanged_and_estar_draw():
    """R2: K, valences, fractions and the ε, B, λ tables hash identically to v0.2.3, also after
    the group-4 E* draw; E*_t = E*_lo + (E*_hi − E*_lo)·u53 at CHEM counter (4, t, 0, 0)."""
    m = hashlib.sha256()
    for seed in CHEM_SEEDS:
        c = Chemistry.from_seed(seed)
        es = c.excitation_energies()
        for a in (np.int64(c.K), c.valence.astype(np.int64), c.fractions, c.eps, c.B, c.lam):
            m.update(np.ascontiguousarray(a).tobytes())
        key = derive_key(seed, int(Purpose.CHEM))
        for t in range(c.K):
            w = philox_py([4, t, 0, 0], key)
            u = ((w[0] >> 5) * 67108864.0 + (w[1] >> 6)) / 9007199254740992.0
            assert es[t] == 3.0 + 4.0 * u
        assert np.all((es >= 3.0) & (es < 7.0))
    assert m.hexdigest() == V023_CHEM
    with pytest.raises(ValueError):                              # Track A must give E*
        Chemistry.designed([1], eps=[[0.0]], B=[[0.0]]).excitation_energies()
    assert list(Chemistry.designed([1], eps=[[0.0]], B=[[0.0]], Estar=[2.5]).excitation_energies()) == [2.5]


def test_spec_version_recorded_and_engine_export_refused(tmp_path):
    from ark_oracle.run import execute
    for law, want in ((False, SPEC_VERSION), (True, SPEC_VERSION_EXCITATION)):
        cfg = RunConfig(run_id=f"x{int(law)}", N=100, steps=20, n_obs=10, n_check=10, chemistry={"seed": 2},
                        law_excitation=law, snapshot_every=10)
        d = execute(cfg, out_root=tmp_path, quiet=True)
        conf = json.loads((d / "config.json").read_text())
        assert conf["spec_version"] == want
        head = (d / "metrics.csv").read_text().splitlines()[0].split(",")
        assert ("n_excited_t0" in head) == law and ("flip_up_events" in head) == law
        assert (d / "snapshots" / "e_10.i8").exists() == law
        z = np.load(d / "final_state.npz")
        assert ("e" in z) == law
    assert want == "v0.3-draft"
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "engine" / "tools"))
    import ark_export
    with pytest.raises(NotImplementedError):
        ark_export.export_meta(_xsim(N=100, chem={"seed": 2}), 2, [], {})


# =============================================================== 2. detailed balance (enumeration)

# 4 atoms: three type-0 (valence 2) and one type-1 (valence 1); every pair within r_react, and every
# pair midpoint has two other atoms within r_cat, so Λ̂ (max) and Λ (sum) differ.
POS4 = [[3.0, 3.0], [4.0, 3.0], [4.1, 4.05], [2.95, 4.0]]
CHEM4 = {"designed": {
    "valence": [2, 1], "counts": [3, 1], "Estar": [1.2, 0.7],
    "traits": {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [0.8, 0.8]},
    "label": "ADR-0022 detailed-balance test"}}


def _pairs(sim):
    out = []
    for i, j in itertools.combinations(range(sim.N), 2):
        r = float(np.hypot(*(sim.pos[i] - sim.pos[j])))
        if r < sim.phys.r_c:
            out.append((i, j, r))
    return out


def _enumerate_states(sim):
    """Every valence-respecting bond set (pairs within r_react) × every e vector, with an
    independent U_total = Σ pair terms + Σ e E*."""
    P = sim.P
    pairs = _pairs(sim)
    rpairs = [(i, j) for i, j, r in pairs if r < sim.phys.r_react]
    states, U = [], []
    for mask in range(1 << len(rpairs)):
        bs = frozenset(p for k, p in enumerate(rpairs) if mask >> k & 1)
        deg = np.zeros(sim.N, int)
        for i, j in bs:
            deg[i] += 1
            deg[j] += 1
        if np.any(deg > sim.valence[sim.types]):
            continue
        Ub = 0.0
        for i, j, r in pairs:
            ti, tj = sim.types[i], sim.types[j]
            Ub += (u_b(r, sim.Btab[ti, tj], P[2], P[3])[0] if (i, j) in bs
                   else u_nb(r, sim.eps[ti, tj], P[0], P[1], P[13])[0])
        for e in itertools.product((0, 1), repeat=sim.N):
            states.append((bs, e))
            U.append(Ub + sum(e[i] * sim.Estar[sim.types[i]] for i in range(sim.N)))
    return states, np.array(U)


def _set_state(sim, st):
    bs, e = st
    sim.bonds[:] = -1
    for i, j in sorted(bs):
        for a, b in ((i, j), (j, i)):
            row = [x for x in sim.bonds[a] if x >= 0] + [b]
            row.sort()
            sim.bonds[a, :len(row)] = row
    sim.e[:] = e


def _nb(sim, b):
    c = sim.cells
    n = gather_neighbors(b, sim.pos, sim.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms, sim.phys.r_react, sim.buf)
    return [int(x) for x in sim.buf[:n]]


def _T(sim, x, y):
    return temp_and_class(x, y, sim.vents, sim.vent_class, sim.phys.T0, sim.phys.hot_threshold, sim.L)[0]


def _deg(bs, i):
    return sum(1 for p in bs if i in p)


def _kernel_x(sim, states, index, U, b):
    """§6.7 per-visit kernel of atom b (given that b attempts), from the oracle's primitives."""
    n = len(states)
    K = np.zeros((n, n))
    c = sim.cells
    Gx = sim.phys.G_x
    NB = _nb(sim, b)
    tb = sim.types[b]
    for s, (bs, e) in enumerate(states):
        # flip (prob ½): G_x, no Λ, T(x_b)
        e2 = list(e)
        e2[b] = 1 - e[b]
        t = index[(bs, tuple(e2))]
        dE = sim.Estar[tb] if e[b] == 0 else -sim.Estar[tb]
        assert abs(dE - (U[t] - U[s])) < 1e-12
        a = acceptance(dE, Gx, _T(sim, *sim.pos[b]))
        K[s, t] += 0.5 * a
        K[s, s] += 0.5 * (1 - a)
        # coupled (prob ½): j uniform in N_b; null rule otherwise
        if not NB:
            K[s, s] += 0.5
            continue
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            r = float(np.hypot(*(sim.pos[b] - sim.pos[j])))
            tj = sim.types[j]
            if pr in bs and e[b] == 0:
                bs2 = bs - {pr}
                dE = -form_delta(r, tb, tj, sim.eps, sim.Btab, sim.P) + sim.Estar[tb]
            elif pr not in bs and e[b] == 1 and _deg(bs, b) < sim.valence[tb] and _deg(bs, j) < sim.valence[tj]:
                bs2 = bs | {pr}
                dE = form_delta(r, tb, tj, sim.eps, sim.Btab, sim.P) - sim.Estar[tb]
            else:
                K[s, s] += w
                continue
            e2 = list(e)
            e2[b] = 1 - e[b]
            t = index[(bs2, tuple(e2))]
            assert abs(dE - (U[t] - U[s])) < 1e-12
            lh = catalysis_max(b, j, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms,
                               sim.phys.r_cat)
            assert lh == catalysis_max(j, b, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start,
                                       c.cell_atoms, sim.phys.r_cat)
            mx, my = pair_midpoint(b, j, sim.pos, sim.L)
            a = acceptance(dE, max(0.0, Gx - lh), _T(sim, mx, my))
            K[s, t] += w * a
            K[s, s] += w * (1 - a)
    return K


def _kernel_r(sim, states, index, U, b):
    """§6.2 per-visit kernel of atom b (given that b proposes): pair move / Swap, e unchanged."""
    n = len(states)
    K = np.zeros((n, n))
    c = sim.cells
    NB = _nb(sim, b)
    tb = sim.types[b]
    for s, (bs, e) in enumerate(states):
        # pair move (prob ½)
        if not NB:
            K[s, s] += 0.5
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            tj = sim.types[j]
            if pr in bs:
                bs2 = bs - {pr}
            elif _deg(bs, b) < sim.valence[tb] and _deg(bs, j) < sim.valence[tj]:
                bs2 = bs | {pr}
            else:
                K[s, s] += w
                continue
            t = index[(bs2, e)]
            lam = catalysis_pair(b, j, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms,
                                 sim.phys.r_cat, -1)
            mx, my = pair_midpoint(b, j, sim.pos, sim.L)
            a = acceptance(U[t] - U[s], max(0.0, sim.phys.G0 - lam), _T(sim, mx, my))
            K[s, t] += w * a
            K[s, s] += w * (1 - a)
        # Swap a–b + c -> a + b–c (prob ½)
        D = sorted(q for p in bs if b in p for q in p if q != b)
        if not D or not NB:
            K[s, s] += 0.5
            continue
        for a_ in D:
            for c_ in NB:
                w = 0.5 / (len(D) * len(NB))
                pbc = (min(b, c_), max(b, c_))
                rab = float(np.hypot(*(sim.pos[a_] - sim.pos[b])))
                if (c_ == a_ or pbc in bs or _deg(bs, c_) >= sim.valence[sim.types[c_]]
                        or rab >= sim.phys.r_react):
                    K[s, s] += w
                    continue
                bs2 = (bs - {(min(a_, b), max(a_, b))}) | {pbc}
                t = index[(bs2, e)]
                lam = swap_lambda(a_, b, c_, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start,
                                  c.cell_atoms, sim.phys.r_cat)
                cx, cy = swap_centroid(a_, b, c_, sim.pos, sim.L)
                acc = acceptance(U[t] - U[s], max(0.0, sim.phys.G0s - lam), _T(sim, cx, cy))
                K[s, t] += w * acc
                K[s, s] += w * (1 - acc)
    return K


@pytest.mark.parametrize("Tv", [1.0, 2.5])
def test_exact_detailed_balance_enumerated(Tv):
    vents = [] if Tv == 1.0 else [{"x": 5.0, "y": 5.0, "R": 50.0, "T": Tv}]   # uniform T = Tv
    sim = _xsim(positions=POS4, chem=CHEM4, L=12.0, vents=vents, p_att=0.2, p_x=0.2, G0=1.5, G0s=1.0, G_x=2.0)
    c = sim.cells
    # the max really differs from the sum here (two catalysts per pair midpoint)
    lmax = catalysis_max(0, 1, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms, 2.0)
    lsum = catalysis_pair(0, 1, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms, 2.0, -1)
    assert 0.0 < lmax < lsum
    states, U = _enumerate_states(sim)
    index = {s: k for k, s in enumerate(states)}
    # the oracle's U_total agrees with the independent enumeration
    for k in range(0, len(states), 7):
        _set_state(sim, states[k])
        assert abs(sim.recompute_U() - U[k]) < 1e-12
    pi = np.exp(-(U - U.min()) / Tv)
    pi /= pi.sum()
    n = len(states)
    I = np.eye(n)
    step = I.copy()
    px, pa = sim.p_x, sim.phys.p_att_eff
    Kx = [_kernel_x(sim, states, index, U, b) for b in range(sim.N)]
    Kr = [_kernel_r(sim, states, index, U, b) for b in range(sim.N)]
    for K in Kx + Kr:
        assert np.allclose(K.sum(1), 1.0, atol=1e-14)
        F = pi[:, None] * K
        assert np.max(np.abs(F - F.T)) < 1e-15                   # per-visit detailed balance
        assert np.max(np.abs(pi @ K - pi)) < 1e-15
    assert sum(np.count_nonzero(K - np.diag(np.diag(K))) for K in Kx) > 0
    # one full step: §6.2 visits then §6.7 visits, each lazy with its attempt probability
    for b in (2, 0, 3, 1):
        step = step @ ((1 - pa) * I + pa * Kr[b])
    for b in (1, 3, 0, 2):
        step = step @ ((1 - px) * I + px * Kx[b])
    assert np.max(np.abs(pi @ step - pi)) < 1e-14
    # and π is THE stationary law (the step kernel is irreducible on the enumerated states)
    w, v = np.linalg.eig(step.T)
    k = int(np.argmin(np.abs(w - 1.0)))
    st = np.real(v[:, k])
    st /= st.sum()
    assert np.sum(np.abs(w - 1.0) < 1e-9) == 1
    assert np.max(np.abs(st - pi)) < 1e-10


def test_sampled_oracle_kernel_matches_boltzmann():
    """The real oracle kernel (Philox draws, §6.2 sweep + §6.7 channel, frozen positions): the joint
    (bonds, e) histogram matches Boltzmann on U_total. Tolerance: the expected TVD of n i.i.d.
    samples, E0 = Σ_k ½·sqrt(2 p_k(1−p_k)/(π n)), times 3 (allows an autocorrelation factor of ~9
    between samples taken 5 steps apart)."""
    sim = _xsim(positions=POS4, chem=CHEM4, L=12.0, p_att=0.2, p_x=0.2, G0=1.5, G0s=1.0, G_x=1.0)
    states, U = _enumerate_states(sim)
    pi = np.exp(-(U - U.min()))
    pi /= pi.sum()
    exact = {s: p for s, p in zip(states, pi)}
    nsamp = 150000
    counts = {}
    with _one_thread():
        sim.advance(2500, do_move=False)
        for _ in range(nsamp):
            sim.advance(5, do_move=False)
            s = (frozenset((i, int(j)) for i in range(sim.N) for j in sim.bonds[i] if j > i), tuple(int(x) for x in sim.e))
            counts[s] = counts.get(s, 0) + 1
    assert set(counts) <= set(exact)
    tvd = 0.5 * sum(abs(counts.get(k, 0) / nsamp - p) for k, p in exact.items())
    E0 = sum(0.5 * math.sqrt(2 * p * (1 - p) / (math.pi * nsamp)) for p in pi)
    print(f"sampled TVD = {tvd:.4f}, iid expectation E0 = {E0:.4f}, states = {len(states)}")
    assert tvd < 3 * E0, (tvd, E0)
    # ledger closes; both channels and Swaps were active
    assert sim.ledger_check()["ledger_ok"]
    assert sim.xtotals[X_CFORM] > 1000 and sim.xtotals[X_CBREAK] > 1000 and sim.totals[T_SWAP] > 0


# =============================================================== 3. dead universe

def test_dead_universe_excited_fraction_flux_ledger():
    """Uniform T = 2 (a vent covering the whole box), Track B chemistry seed 5 (K = 3, drawn E*),
    G_x = 3 for speed. Excited fraction per type -> 1/(1 + e^{E*/T}); SE from 20 batch means."""
    T = 2.0
    sim = _xsim(N=300, chem={"seed": 5}, run_seed=3, vents=[{"x": 0.0, "y": 0.0, "R": 50.0, "T": T}], G_x=3.0)
    assert sim.L / math.sqrt(2) < 0.8 * 50                       # T(x) = T everywhere
    sim.advance(3000)
    x0, f0, b0 = sim.xflip_cnt.copy(), (sim.xform_cnt.sum(), sim.xbreak_cnt.sum()), (sim.form_cnt.sum(), sim.break_cnt.sum())
    K = sim.chem.K
    nb_, per = 20, 50
    fr = np.zeros((nb_, K))
    cnt = np.bincount(sim.types, minlength=K)
    for bi in range(nb_):
        acc = np.zeros(K)
        for _ in range(per):
            sim.advance(20)
            acc += np.bincount(sim.types[sim.e == 1], minlength=K)
        fr[bi] = acc / (per * cnt)
        if bi % 5 == 4:
            chk = sim.ledger_check()
            assert chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"], chk
    want = 1.0 / (1.0 + np.exp(sim.Estar / T))
    got = fr.mean(0)
    se = fr.std(0, ddof=1) / math.sqrt(nb_)
    print("E*", sim.Estar, "f_eq", want, "measured", got, "SE", se)
    for t in range(K):
        assert abs(got[t] - want[t]) < 4 * se[t] + 0.003, (t, got[t], want[t], se[t])
    # zero mean flux in every channel (|net| within 5 sqrt(total) of Poisson noise)
    up, dn = (sim.xflip_cnt - x0).sum(0)
    cf, cb = sim.xform_cnt.sum() - f0[0], sim.xbreak_cnt.sum() - f0[1]
    pf, pb = sim.form_cnt.sum() - b0[0], sim.break_cnt.sum() - b0[1]
    print(f"flips up/down {up}/{dn}, coupled form/break {cf}/{cb}, plain form/break {pf}/{pb}")
    for a, b in ((up, dn), (cf, cb), (pf, pb)):
        assert a + b > 200
        assert abs(int(a) - int(b)) < 5 * math.sqrt(a + b), (a, b)
    assert sim.ledger_check()["ledger_ok"]


# =============================================================== 4a. flip decay rate

def _grid(n_side, spacing, offset=(0.0, 0.0)):
    return [[(i + 0.5) * spacing + offset[0], (j + 0.5) * spacing + offset[1]]
            for j in range(n_side) for i in range(n_side)]


def _hazard(sim, atoms, nsteps, cond):
    """Exact per-step hazard exposure: Σ_steps (number of `atoms` satisfying `cond` at step start)."""
    expo = 0
    with _one_thread():
        for _ in range(nsteps):
            expo += int(np.count_nonzero(cond(sim)[atoms]))
            sim.advance(1, do_move=False)
    return expo


@pytest.mark.parametrize("with_catalysts", [False, True])
def test_flip_decay_rate_uncatalysed(with_catalysts):
    """Per excited atom per τ: k_att·½·e^{−G_x} (down) and k_att·½·e^{−(G_x+E*)} (up), measured with
    the exact exposure; identical when a maximal catalyst (λ = κ0 = 3 for every pair) sits at 1σ."""
    Gx, Es, n_side = 2.0, 1.0, 24
    if with_catalysts:
        carr = _grid(n_side, 3.0)
        cats = [[x + 1.0, y] for x, y in carr]
        lam = np.full((2, 2, 2), 3.0)
        chem = {"designed": {"valence": [1, 1], "counts": [len(carr), len(cats)], "eps": [[0.0] * 2] * 2,
                             "B": [[0.0] * 2] * 2, "lam": lam.tolist(), "Estar": [Es, 50.0], "label": "4a cat"}}
        sim = _xsim(positions=carr + cats, chem=chem, L=n_side * 3.0, p_att=0.0, G_x=Gx)
    else:
        carr = _grid(n_side, 2.1)
        chem = {"designed": {"valence": [1], "eps": [[0.0]], "B": [[0.0]], "Estar": [Es], "label": "4a"}}
        sim = _xsim(positions=carr, chem=chem, L=n_side * 2.1, p_att=0.0, G_x=Gx)
    car = np.arange(len(carr))
    sim.e[car[::3]] = 1
    _reset_U0(sim)
    nsteps = 12000
    expo_ex = _hazard(sim, car, nsteps, lambda s: s.e == 1)
    expo_gr = len(carr) * nsteps - expo_ex
    dt, katt = sim.phys.dt, sim.phys.k_att
    down, up = int(sim.xflip_cnt[0, 1]), int(sim.xflip_cnt[0, 0])
    lam_dn = katt * 0.5 * math.exp(-Gx) * dt * expo_ex          # expected events
    lam_up = katt * 0.5 * math.exp(-(Gx + Es)) * dt * expo_gr
    print(f"cat={with_catalysts}: down {down} vs {lam_dn:.0f}, up {up} vs {lam_up:.0f}; rate/τ "
          f"{down / (expo_ex * dt):.4f} vs k_att·½·e^-Gx = {katt * 0.5 * math.exp(-Gx):.4f}; "
          f"coupled forms {sim.xtotals[X_CFORM]}")
    assert abs(down - lam_dn) < 4 * math.sqrt(lam_dn)
    assert abs(up - lam_up) < 4 * math.sqrt(lam_up)
    if with_catalysts:
        assert sim.xtotals[X_CFORM] > 100                       # the catalysts were active (coupled)
    assert sim.ledger_check()["ledger_ok"]


# =============================================================== 4b/4c. catalysed loss, Λ̂ = max

def _motif_sim(n_weak, strong, M=300, Gx=4.0, lam_w=1.0, lam_s=3.0, Es=12.0):
    """M copies of: carrier b (type 0, excited) at (0,0), partner j (type 1) at (1,0); n_weak weak
    catalysts (type 2, λ = lam_w) and optionally one strong (type 3, λ = lam_s) within r_cat of the b–j
    midpoint but ≥ r_react from b, so N_b = {j}. ε = B = 0 and r = r0, so ΔE_Form = −E*; E* = 12
    makes every return path negligible (each carrier is lost once)."""
    side = int(math.ceil(math.sqrt(M)))
    sp = 7.0
    ang = np.radians(np.linspace(-100.0, 100.0, max(n_weak + strong, 1)))
    cpos = [[0.5 + 1.6 * math.cos(a), 1.6 * math.sin(a)] for a in ang][: n_weak + strong]
    base = [((k % side) * sp + 2.0, (k // side) * sp + 3.5) for k in range(M)]
    pos = ([[x, y] for x, y in base] + [[x + 1.0, y] for x, y in base]
           + [[x + cx, y + cy] for x, y in base for cx, cy in cpos[:n_weak]]
           + [[x + cx, y + cy] for x, y in base for cx, cy in cpos[n_weak:n_weak + strong]])
    lam = np.zeros((4, 4, 4))
    lam[2, 0, 1] = lam[2, 1, 0] = lam_w
    lam[3, 0, 1] = lam[3, 1, 0] = lam_s
    counts = [M, M, M * n_weak, M * strong]
    chem = {"designed": {"valence": [1, 1, 1, 1], "counts": counts, "eps": np.zeros((4, 4)).tolist(),
                         "B": np.zeros((4, 4)).tolist(), "lam": lam.tolist(), "Estar": [Es] * 4,
                         "label": "4b catalysed-loss motifs"}}
    sim = _xsim(positions=pos, chem=chem, L=side * sp, p_att=0.0, G_x=Gx)
    car = np.arange(M)
    for b in car[:5]:
        assert _nb(sim, b) == [M + b]
    sim.e[car] = 1
    _reset_U0(sim)
    return sim, car


def _cform_hazard(sim, car, nsteps):
    unb = lambda s: (s.e == 1) & (s.bonds[:, 0] < 0)
    expo = _hazard(sim, car, nsteps, unb)
    return int(sim.xform_cnt[0, 1].sum()), expo


@pytest.mark.parametrize("n_weak", [0, 1, 2, 4, 8])
def test_catalysed_loss_follows_max_not_sum(n_weak):
    """4b: coupled-Form hazard per excited, unbonded carrier per step = p_x·½·(1/|N_b|)·e^{−G‡} with
    G‡ = max(0, G_x − Λ̂), Λ̂ = λ_w for any n_weak ≥ 1 (no saturation). The §6.3 sum would give
    G‡ = max(0, G_x − n_weak·λ_w): 20× faster at n_weak ≥ 4."""
    Gx, lw = 4.0, 1.0
    sim, car = _motif_sim(n_weak, 0, Gx=Gx, lam_w=lw)
    ev, expo = _cform_hazard(sim, car, 3000)
    px = sim.p_x
    g_max = max(0.0, Gx - (lw if n_weak else 0.0))
    g_sum = max(0.0, Gx - n_weak * lw)
    lam_max = px * 0.5 * math.exp(-g_max) * expo
    lam_sum = px * 0.5 * math.exp(-g_sum) * expo
    life = 1.0 / ((px * 0.5 * (math.exp(-g_max) + math.exp(-Gx))) / sim.phys.dt)
    print(f"n_weak={n_weak}: coupled Forms {ev}, max-pred {lam_max:.0f}, sum-pred {lam_sum:.0f}; "
          f"predicted carrier lifetime {life:.1f} τ; flips down {sim.xflip_cnt[0, 1]}")
    assert ev > 50
    assert abs(ev - lam_max) < 4 * math.sqrt(lam_max), (ev, lam_max)
    if n_weak >= 2:
        assert abs(ev - lam_sum) > 8 * math.sqrt(lam_sum)       # the sum rule is excluded
    assert sim.ledger_check()["ledger_ok"]


@pytest.mark.parametrize("case", ["strong", "strong+8weak", "clamp"])
def test_coupled_rate_lowered_by_lambda_hat(case):
    """4c: one strongly aligned catalyst (λ = κ0 = 3) lowers G‡ to G_x − 3; adding 8 weak ones does
    not lower it further (max); with G_x = 2.5 < Λ̂ the barrier clamps at 0."""
    Gx = 2.5 if case == "clamp" else 4.0
    n_weak = 8 if case == "strong+8weak" else 0
    sim, car = _motif_sim(n_weak, 1, Gx=Gx, lam_s=3.0)
    ev, expo = _cform_hazard(sim, car, 1500)
    g = max(0.0, Gx - 3.0)
    lam_pred = sim.p_x * 0.5 * math.exp(-g) * expo
    print(f"{case}: coupled Forms {ev} vs predicted {lam_pred:.0f} (G‡ = {g})")
    assert abs(ev - lam_pred) < 4 * math.sqrt(lam_pred), (ev, lam_pred)
    flip_dn = sim.xflip_cnt[0, 1]
    flip_pred = sim.p_x * 0.5 * math.exp(-Gx) * expo
    assert abs(flip_dn - flip_pred) < 4 * math.sqrt(flip_pred) + 3


# =============================================================== R4. ledger over cycles

def test_ledger_over_coupled_form_then_plain_break_cycles():
    """R4. (a) Frozen pair b (excited) + j: the first cycle coupled Form -> plain §6.2 Break returns
    the bonds to the start with e_b = 0; the two heat bookings sum to −E*_b exactly (|err| < 1e-12)
    and Σ_env changes by +E*_b/T. (b) A moving, vent-driven run with many such cycles: the §8.3
    identity on U_total closes at every check."""
    chem = {"designed": {"valence": [1, 1], "counts": [1, 1], "eps": [[0.0, 0.5], [0.5, 0.0]],
                         "B": [[0.0, -0.8], [-0.8, 0.0]], "Estar": [3.0, 20.0], "label": "R4 pair"}}
    found = 0
    for seed in range(1, 40):
        sim = _xsim(positions=[[3.0, 3.0], [4.05, 3.0]], chem=chem, L=10.0, run_seed=seed, p_att=0.2, G0=0.0,
                    G_x=1.0)
        sim.e[0] = 1
        _reset_U0(sim)
        q0, s0 = float(sim.Q.sum()), float(sim.S[0])
        with _one_thread():
            for _ in range(20000):
                sim.advance(1, do_move=False)
                if sim.e[0] == 0 and sim.bonds[0, 0] < 0:
                    break
        ev = (int(sim.xtotals[X_CFORM]), int(sim.totals[T_BREAK]), int(sim.xflip_cnt.sum()),
              int(sim.totals[T_FORM]), int(sim.xtotals[X_CBREAK]))
        if ev != (1, 1, 0, 0, 0):
            continue                                            # another path (e.g. a flip): next seed
        found += 1
        assert abs((float(sim.Q.sum()) - q0) - (-3.0)) < 1e-12
        assert abs((float(sim.S[0]) - s0) - 3.0) < 1e-12        # T = T0 = 1
        assert sim.ledger_check()["ledger_ok"]
        if found >= 3:
            break
    assert found >= 3
    # (b) driven, moving, many cycles
    chem2 = {"designed": {"valence": [2, 2], "counts": [150, 150], "Estar": [2.0, 2.5],
                          "traits": {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [1.7, 1.7]},
                          "label": "R4 driven"}}
    sim = _xsim(N=300, chem=chem2, run_seed=5, vents=[{"x": 13.0, "y": 13.0, "R": 7.0, "T": 3.0}], G_x=3.0)
    for _ in range(10):
        sim.advance(400)
        chk = sim.ledger_check()
        assert chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"], chk
    print("driven R4: coupled forms", sim.xtotals[X_CFORM], "plain breaks", sim.totals[T_BREAK],
          "ledger error", chk["ledger_error"])
    assert sim.xtotals[X_CFORM] > 100 and sim.totals[T_BREAK] > 100


# =============================================================== determinism

def test_determinism_with_excitation(tmp_path):
    kw = dict(N=400, chem={"seed": 2}, run_seed=7, vents=[{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}], G_x=4.0)
    a = _xsim(**kw)
    b = _xsim(**kw)
    a.advance(600)
    b.advance(600)
    assert a.xtotals[X_CFORM] + a.xflip_cnt.sum() > 0
    sa, sb = full_state(a), full_state(b)
    assert "e" in sa and all(np.array_equal(sa[k], sb[k]) for k in sa)
    # threads and chunking
    n0 = numba.get_num_threads()
    try:
        numba.set_num_threads(1)
        c = _xsim(**kw)
        for n in (1, 99, 200, 300):
            c.advance(n)
    finally:
        numba.set_num_threads(n0)
    sc = full_state(c)
    assert all(np.array_equal(sa[k], sc[k]) for k in sa)
    # checkpoint / resume (e restored, not reset)
    a.save(str(tmp_path / "ck.npz"))
    a.advance(400)
    d = _xsim(**kw)
    d.load(str(tmp_path / "ck.npz"))
    assert np.array_equal(d.e, b.e)
    d.advance(400)
    assert all(np.array_equal(full_state(a)[k], full_state(d)[k]) for k in sa)
    # a different run seed differs
    e = _xsim(**{**kw, "run_seed": 8})
    e.advance(600)
    assert not np.array_equal(e.e, b.e) or not np.array_equal(e.bonds, b.bonds)
    # law-on checkpoints refuse to load into a law-off simulation with excited atoms
    a.e[0] = 1
    a.save(str(tmp_path / "ck2.npz"))
    with pytest.raises(ValueError):
        small_sim(N=400, chem={"seed": 2}, run_seed=7).load(str(tmp_path / "ck2.npz"))
