"""ADR-0022 proposed law (spec v0.3-draft): excited-state carrier, §6.7 excitation channel.
Validation steps 1–4 of ADR-0022 plus the R4 ledger test and determinism.

  1. nesting: law off, and law on with p_x = 0, are v0.2.3 bit for bit (hashes recorded from the
     v0.2.3 code at commit 52c90cc, darwin-arm64); CHEM groups 0–3 unchanged (R2);
  2. exact detailed balance: per-visit kernels of the §6.2 sweep and the §6.7 channel built by
     enumeration twice, from oracle primitives and from an independent plain-Python reference
     written from the spec (oracle code review R3); every transition (target, ΔE, G‡, T) agrees to
     1e-12, π K = π for Boltzmann on the reference U_total, and the stationary law of the full step
     is π; a negative control shows a perturbed reference fails; plus a sampling test of the real
     oracle kernel. R5: N_b is sorted by index, by position only;
  3. dead universe: excited fraction per type -> 1/(1 + e^{E*/T}), zero net flux, ledger closes;
  4. rates: (a) flip decay = k_att·½·e^{−G_x}, unchanged by catalysts; (b) catalysed loss follows
     Λ̂ = max and does not saturate with crowd size (the §6.3 sum would); (c) coupled rate lowered
     by Λ̂, clamped at 0 (reversible motifs, exact exposures, power to see a 5 % bias);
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
from ark_oracle.excitation import X_CBREAK, X_CFORM, catalysis_max
from ark_oracle.reactions import (T_BREAK, T_FORM, T_SWAP, acceptance, catalysis_pair, form_delta,
                                  gather_neighbors, pair_dist, pair_midpoint, swap_centroid, swap_delta,
                                  swap_lambda)
from ark_oracle.rng import Purpose, derive_key, philox_py
from ark_oracle.simulation import Simulation
from ark_oracle.temperature import temp_and_class
from conftest import full_state, here, small_sim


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
    assert _hash(a.pos, a.bonds) == here(V023_POS_BONDS)
    assert _full_hash(a) == here(V023_FULL)                            # no new state keys with the law off
    cfg = RunConfig(N=DRIVEN["N"], run_seed=DRIVEN["run_seed"], chemistry=DRIVEN["chem"], vents=DRIVEN["vents"],
                    law_excitation=True, physics_overrides={"p_x": 0.0})
    b = Simulation(cfg)
    assert b.law_x and b.p_x == 0.0
    b.advance(2000)
    assert _hash(b.pos, b.bonds) == here(V023_POS_BONDS)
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
    assert m.hexdigest() == here(V023_CHEM)
    with pytest.raises(ValueError):                              # Track A must give E*
        Chemistry.designed([1], eps=[[0.0]], B=[[0.0]]).excitation_energies()
    assert list(Chemistry.designed([1], eps=[[0.0]], B=[[0.0]], Estar=[2.5]).excitation_energies()) == [2.5]


def test_spec_version_recorded_and_engine_export_carries_e_and_estar(tmp_path):
    from ark_oracle.run import execute
    for law, want in ((False, SPEC_VERSION), (True, SPEC_VERSION_EXCITATION)):
        cfg = RunConfig(run_id=f"x{int(law)}", N=100, steps=20, n_obs=10, n_check=10, chemistry={"seed": 2},
                        law_excitation=law, snapshot_every=10)
        d = execute(cfg, out_root=tmp_path, quiet=True)
        conf = json.loads((d / "config.json").read_text())
        assert conf["spec_version"] == want
        assert ("excitation" in conf) == law
        if law:
            assert conf["excitation"]["engine_support"] is True
        head = (d / "metrics.csv").read_text().splitlines()[0].split(",")
        assert ("n_excited_t0" in head) == law and ("flip_up_events" in head) == law
        assert (d / "snapshots" / "e_10.i8").exists() == law
        z = np.load(d / "final_state.npz")
        assert ("e" in z) == law
    assert want == "v0.3-draft"
    # the engine export (engine/tools/ark_export.py) carries e (e.i8) and E* (meta "Estar") with the
    # law on, round-trips them into a Simulation, and leaves law-off exports as v0.2.3 (no e.i8)
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "engine" / "tools"))
    import ark_export
    for law in (False, True):
        sim = _xsim(N=100, chem={"seed": 2}, run_seed=4) if law else small_sim(N=100, chem={"seed": 2}, run_seed=4)
        if law:
            sim.e[::7] = 1
            _reset_U0(sim)
        out = tmp_path / f"export{int(law)}"
        out.mkdir()
        ark_export.write_bin(out / "pos.f64", sim.pos, "<f8")
        ark_export.write_bin(out / "types.i32", sim.types, "<i4")
        ark_export.write_bin(out / "bonds.i32", sim.bonds, "<i4")
        ark_export.write_excited(out, sim)
        meta = ark_export.export_meta(sim, 2, [], {})
        ark_export.write_meta(out / "meta.json", meta)
        assert meta["spec_version"] == (SPEC_VERSION_EXCITATION if law else SPEC_VERSION)
        assert meta["Estar"] == [float(x) for x in Chemistry.from_seed(2).excitation_energies()]
        assert (out / "e.i8").exists() == law and meta.get("law_excitation", False) == law
        ex = ark_export.read_export(out)
        assert np.array_equal(ex["e"], sim.e if law else np.zeros(sim.N))
        back = ark_export.sim_from_export(out)
        assert back.law_x == law
        if law:
            assert meta["n_excited"] == int(sim.e.sum()) > 0
            assert np.array_equal(back.e, sim.e) and np.array_equal(back.Estar, sim.Estar)
            assert abs(back.recompute_U() - sim.recompute_U()) < 1e-9


# =============================================================== 2. detailed balance (enumeration)

# 4 atoms: three type-0 (valence 2) and one type-1 (valence 1); every pair within r_react, and every
# pair midpoint has two other atoms within r_cat, so Λ̂ (max) and Λ (sum) differ.
POS4 = [[3.0, 3.0], [4.0, 3.0], [4.1, 4.05], [2.95, 4.0]]
# the same configuration translated by (−3.5, −3.5) mod L = 12: it straddles the corner of the torus,
# so every distance, midpoint, catalyst distance and centroid needs the minimum image (§1.2)
POS4_WRAPPED = [[(x - 3.5) % 12.0, (y - 3.5) % 12.0] for x, y in POS4]
CHEM4 = {"designed": {
    "valence": [2, 1], "counts": [3, 1], "Estar": [1.2, 0.7],
    "traits": {"theta": [0.3, 2.0], "phi": [0.4, 1.3], "psi": [0.8, 0.8]},
    "label": "ADR-0022 detailed-balance test"}}


def _bond_states(N, rpairs, valence):
    """Every valence-respecting bond set over `rpairs` × every e vector (pure combinatorics)."""
    states = []
    for mask in range(1 << len(rpairs)):
        bs = frozenset(p for k, p in enumerate(rpairs) if mask >> k & 1)
        if any(_deg(bs, i) > valence[i] for i in range(N)):
            continue
        for e in itertools.product((0, 1), repeat=N):
            states.append((bs, e))
    return states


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


# ---- kernel side: per-visit kernels built from the oracle's own primitives

def _kernel_rpairs(sim):
    return [(i, j) for i, j in itertools.combinations(range(sim.N), 2)
            if pair_dist(i, j, sim.pos, sim.L)[2] < sim.phys.r_react]


def _kernel_x(sim, states, index, U, b, rec):
    """§6.7 per-visit kernel of atom b (given that b attempts), from the oracle's primitives.
    rec[(b, s, move)] = (t, ΔE, G‡, T) for every proposed valid transition."""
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
        T = _T(sim, *sim.pos[b])
        rec[(b, s, "flip")] = (t, dE, Gx, T)
        a = acceptance(dE, Gx, T)
        K[s, t] += 0.5 * a
        K[s, s] += 0.5 * (1 - a)
        # coupled (prob ½): j uniform in N_b; null rule otherwise
        if not NB:
            K[s, s] += 0.5
            continue
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            r = pair_dist(b, j, sim.pos, sim.L)[2]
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
            G, T = max(0.0, Gx - lh), _T(sim, mx, my)
            rec[(b, s, "coupled", j)] = (t, dE, G, T)
            a = acceptance(dE, G, T)
            K[s, t] += w * a
            K[s, s] += w * (1 - a)
    return K


def _kernel_r(sim, states, index, U, b, rec):
    """§6.2 per-visit kernel of atom b (given that b proposes): pair move / Swap, e unchanged.
    From the oracle's primitives; rec as in _kernel_x."""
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
            r = pair_dist(b, j, sim.pos, sim.L)[2]
            if pr in bs:
                bs2 = bs - {pr}
                dE = -form_delta(r, tb, tj, sim.eps, sim.Btab, sim.P)
            elif _deg(bs, b) < sim.valence[tb] and _deg(bs, j) < sim.valence[tj]:
                bs2 = bs | {pr}
                dE = form_delta(r, tb, tj, sim.eps, sim.Btab, sim.P)
            else:
                K[s, s] += w
                continue
            t = index[(bs2, e)]
            assert abs(dE - (U[t] - U[s])) < 1e-12
            lam = catalysis_pair(b, j, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start, c.cell_atoms,
                                 sim.phys.r_cat, -1)
            mx, my = pair_midpoint(b, j, sim.pos, sim.L)
            G, T = max(0.0, sim.phys.G0 - lam), _T(sim, mx, my)
            rec[(b, s, "pair", j)] = (t, dE, G, T)
            a = acceptance(dE, G, T)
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
                rab = pair_dist(a_, b, sim.pos, sim.L)[2]
                if (c_ == a_ or pbc in bs or _deg(bs, c_) >= sim.valence[sim.types[c_]]
                        or rab >= sim.phys.r_react):
                    K[s, s] += w
                    continue
                bs2 = (bs - {(min(a_, b), max(a_, b))}) | {pbc}
                t = index[(bs2, e)]
                dE = swap_delta(a_, b, c_, sim.pos, sim.types, sim.eps, sim.Btab, sim.P, sim.L)
                assert abs(dE - (U[t] - U[s])) < 1e-12
                lam = swap_lambda(a_, b, c_, sim.pos, sim.types, sim.lam, sim.L, c.nc, c.cell_start,
                                  c.cell_atoms, sim.phys.r_cat)
                cx, cy = swap_centroid(a_, b, c_, sim.pos, sim.L)
                G, T = max(0.0, sim.phys.G0s - lam), _T(sim, cx, cy)
                rec[(b, s, "swap", a_, c_)] = (t, dE, G, T)
                acc = acceptance(dE, G, T)
                K[s, t] += w * acc
                K[s, s] += w * (1 - acc)
    return K


# ---- reference side (review R3): plain Python written directly from spec v0.2 §1.2, §4, §6.1–6.5,
# §7.1 and ADR-0022 §4.4/§6.7. It reads only the positions, types and the chemistry tables
# (ε, B, λ, E*, valence) and constants; it calls none of the oracle's kernel functions
# (no form_delta, catalysis_*, acceptance, pair_midpoint, gather_neighbors, temp_and_class, u_b, u_nb).

class _Ref:
    PERTURBATIONS = ("sum_not_max", "drop_estar_dE", "drop_estar_U", "naive_midpoint")

    def __init__(self, sim, perturb=None):
        assert perturb is None or perturb in self.PERTURBATIONS
        ph = sim.phys
        self.perturb = perturb
        self.N, self.L = int(sim.N), float(sim.L)
        self.x = [(float(p[0]), float(p[1])) for p in sim.pos]
        self.t = [int(v) for v in sim.types]
        self.eps, self.B, self.lam = sim.eps.tolist(), sim.Btab.tolist(), sim.lam.tolist()
        self.Es = [float(v) for v in sim.Estar]
        self.val = [int(sim.valence[t]) for t in self.t]           # per atom
        self.A, self.rc, self.sig, self.ks, self.r0 = ph.A, ph.r_c, ph.sigma, ph.k_s, ph.r0
        self.rr, self.rcat = ph.r_react, ph.r_cat
        self.G0, self.G0s, self.Gx, self.T0 = ph.G0, ph.G0s, ph.G_x, ph.T0
        self.vents = [tuple(float(v) for v in row) for row in sim.vents]

    # §1.2 minimum image on the torus
    def mi(self, d):
        return d - self.L * math.floor(d / self.L + 0.5)

    def dist_pt(self, p, q):
        return math.hypot(self.mi(q[0] - p[0]), self.mi(q[1] - p[1]))

    def dist(self, i, j):
        return self.dist_pt(self.x[i], self.x[j])

    # §4.1 non-bonded: core + contact −ε φ(r)
    def u_nb(self, r, i, j):
        core = 0.5 * self.A * (1.0 - r / self.sig) ** 2 if r < self.sig else 0.0
        if r <= self.sig:
            phi = 1.0
        elif r < self.rc:
            phi = (1.0 - ((r - self.sig) / (self.rc - self.sig)) ** 2) ** 2
        else:
            phi = 0.0
        return core - self.eps[self.t[i]][self.t[j]] * phi

    # §4.2 bond: B + (k_s/2)(r − r0)²
    def u_b(self, r, i, j):
        return self.B[self.t[i]][self.t[j]] + 0.5 * self.ks * (r - self.r0) ** 2

    # §4 + §4.4: U_total of a state, every pair (terms vanish beyond r_c), plus Σ e E*
    def U(self, bs, e):
        u = 0.0
        for i in range(self.N):
            for j in range(i + 1, self.N):
                r = self.dist(i, j)
                u += self.u_b(r, i, j) if (i, j) in bs else self.u_nb(r, i, j)
        if self.perturb != "drop_estar_U":
            u += sum(self.Es[self.t[i]] for i in range(self.N) if e[i])
        return u

    def form_dE(self, i, j):                                     # §6.5 Form: U_b − U_nb
        r = self.dist(i, j)
        return self.u_b(r, i, j) - self.u_nb(r, i, j)

    def rpairs(self):
        return [(i, j) for i in range(self.N) for j in range(i + 1, self.N) if self.dist(i, j) < self.rr]

    def nbrs(self, b):                                           # §6.2 N_b: position only, sorted
        return [j for j in range(self.N) if j != b and self.dist(b, j) < self.rr]

    def midpoint(self, i, j):
        (xi, yi), (xj, yj) = self.x[i], self.x[j]
        if self.perturb == "naive_midpoint":
            return (0.5 * (xi + xj), 0.5 * (yi + yj))
        return ((xi + 0.5 * self.mi(xj - xi)) % self.L, (yi + 0.5 * self.mi(yj - yi)) % self.L)

    def centroid(self, a, b, c):
        xb, yb = self.x[b]
        return ((xb + (self.mi(self.x[a][0] - xb) + self.mi(self.x[c][0] - xb)) / 3.0) % self.L,
                (yb + (self.mi(self.x[a][1] - yb) + self.mi(self.x[c][1] - yb)) / 3.0) % self.L)

    def catalysts(self, i, j, excl=()):
        m = self.midpoint(i, j)
        return [self.lam[self.t[c]][self.t[i]][self.t[j]] for c in range(self.N)
                if c not in (i, j) + tuple(excl) and self.dist_pt(self.x[c], m) < self.rcat]

    def lam_sum(self, i, j, excl=()):                            # §6.3 Λ
        return sum(self.catalysts(i, j, excl))

    def lam_hat(self, i, j):                                     # ADR-0022 §6.7 Λ̂ (single best)
        if self.perturb == "sum_not_max":
            return self.lam_sum(i, j)
        return max(self.catalysts(i, j), default=0.0)

    def T(self, p):                                              # §7.1
        T = self.T0
        for cx, cy, R, Tv in self.vents:
            q = self.dist_pt(p, (cx, cy)) / R
            if q <= 0.8:
                s = 1.0
            elif q >= 1.2:
                s = 0.0
            else:
                u = (q - 0.8) / 0.4
                s = 1.0 - (3.0 * u * u - 2.0 * u ** 3)
            T += (Tv - self.T0) * s
        return T

    @staticmethod
    def acc(Ei, Ef, G, T):                                       # §6.4
        return math.exp(-(max(Ei, Ef) + G - Ei) / T)


def _ref_kernels(ref, states, index, U, b, rec):
    """Reference per-visit kernels (§6.7 channel, §6.2 sweep) of atom b; rec as in _kernel_x.
    Acceptance uses the reference local ΔE with E_i = U[s], E_f = U[s] + ΔE."""
    n = len(states)
    Kx, Kr = np.zeros((n, n)), np.zeros((n, n))
    NB = ref.nbrs(b)
    Eb = ref.Es[ref.t[b]]

    def add(K, s, t, w, key, dE, G, T):
        rec[key] = (t, dE, G, T)
        a = ref.acc(U[s], U[s] + dE, G, T)
        K[s, t] += w * a
        K[s, s] += w * (1.0 - a)

    for s, (bs, e) in enumerate(states):
        e2 = list(e)
        e2[b] = 1 - e[b]
        e2 = tuple(e2)
        # §6.7 flip (½): ΔE = ±E*_b, barrier G_x, T(x_b)
        add(Kx, s, index[(bs, e2)], 0.5, (b, s, "flip"), Eb if e[b] == 0 else -Eb, ref.Gx, ref.T(ref.x[b]))
        # §6.7 coupled (½)
        if not NB:
            Kx[s, s] += 0.5
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            if pr in bs and e[b] == 0:                           # coupled Break, b excited
                bs2, dE = bs - {pr}, -ref.form_dE(b, j) + (0.0 if ref.perturb == "drop_estar_dE" else Eb)
            elif pr not in bs and e[b] == 1 and _deg(bs, b) < ref.val[b] and _deg(bs, j) < ref.val[j]:
                bs2, dE = bs | {pr}, ref.form_dE(b, j) - (0.0 if ref.perturb == "drop_estar_dE" else Eb)
            else:
                Kx[s, s] += w
                continue
            add(Kx, s, index[(bs2, e2)], w, (b, s, "coupled", j), dE,
                max(0.0, ref.Gx - ref.lam_hat(b, j)), ref.T(ref.midpoint(b, j)))
        # §6.2 pair move (½)
        if not NB:
            Kr[s, s] += 0.5
        for j in NB:
            w = 0.5 / len(NB)
            pr = (min(b, j), max(b, j))
            if pr in bs:
                bs2, dE = bs - {pr}, -ref.form_dE(b, j)
            elif _deg(bs, b) < ref.val[b] and _deg(bs, j) < ref.val[j]:
                bs2, dE = bs | {pr}, ref.form_dE(b, j)
            else:
                Kr[s, s] += w
                continue
            add(Kr, s, index[(bs2, e)], w, (b, s, "pair", j), dE,
                max(0.0, ref.G0 - ref.lam_sum(b, j)), ref.T(ref.midpoint(b, j)))
        # §6.2 Swap a–b + c -> a + b–c (½)
        D = sorted(q for p in bs if b in p for q in p if q != b)
        if not D or not NB:
            Kr[s, s] += 0.5
            continue
        for a in D:
            for c in NB:
                w = 0.5 / (len(D) * len(NB))
                pbc = (min(b, c), max(b, c))
                if c == a or pbc in bs or _deg(bs, c) >= ref.val[c] or ref.dist(a, b) >= ref.rr:
                    Kr[s, s] += w
                    continue
                bs2 = (bs - {(min(a, b), max(a, b))}) | {pbc}
                dE = -ref.form_dE(a, b) + ref.form_dE(b, c)
                G = max(0.0, ref.G0s - 0.5 * (ref.lam_sum(a, b, (c,)) + ref.lam_sum(b, c, (a,))))
                add(Kr, s, index[(bs2, e)], w, (b, s, "swap", a, c), dE, G, ref.T(ref.centroid(a, b, c)))
    return Kx, Kr


def _step(Kx, Kr, px, pa):
    """One full step: §6.2 visits then §6.7 visits, each lazy with its attempt probability (the
    visit order does not matter for stationarity; a fixed scrambled order is used)."""
    I = np.eye(Kx[0].shape[0])
    step = I.copy()
    for b in (2, 0, 3, 1):
        step = step @ ((1 - pa) * I + pa * Kr[b])
    for b in (1, 3, 0, 2):
        step = step @ ((1 - px) * I + px * Kx[b])
    return step


def _db_sim(geometry, Tv):
    vents = [] if Tv == 1.0 else [{"x": 5.0, "y": 5.0, "R": 50.0, "T": Tv}]   # uniform T = Tv
    pos = POS4 if geometry == "plain" else POS4_WRAPPED
    return _xsim(positions=pos, chem=CHEM4, L=12.0, vents=vents, p_att=0.2, p_x=0.2, G0=1.5, G0s=1.0, G_x=2.0)


def _reference_check(sim, Tv, perturb=None):
    """Compare the kernel built from oracle primitives with the independent reference, and run the
    detailed-balance / stationarity checks with π from the REFERENCE energies. Returns discrepancies."""
    ref = _Ref(sim, perturb)
    out = {}
    states = _bond_states(sim.N, ref.rpairs(), ref.val)
    out["states_equal"] = set(states) == set(_bond_states(sim.N, _kernel_rpairs(sim), list(sim.valence[sim.types])))
    out["nb_equal"] = all(ref.nbrs(b) == _nb(sim, b) for b in range(sim.N))
    if not out["states_equal"]:
        return out
    index = {s: k for k, s in enumerate(states)}
    U = np.array([ref.U(*st) for st in states])
    U_orc = np.empty(len(states))
    for k, st in enumerate(states):
        _set_state(sim, st)
        U_orc[k] = sim.recompute_U()
    out["U"] = float(np.max(np.abs(U - U_orc)))
    rk, rr = {}, {}
    Kx_k = [_kernel_x(sim, states, index, U_orc, b, rk) for b in range(sim.N)]
    Kr_k = [_kernel_r(sim, states, index, U_orc, b, rk) for b in range(sim.N)]
    KK = [_ref_kernels(ref, states, index, U, b, rr) for b in range(sim.N)]
    Kx_r, Kr_r = [k[0] for k in KK], [k[1] for k in KK]
    out["n_transitions"] = len(rr)
    out["keys_equal"] = set(rk) == set(rr)
    common = set(rk) & set(rr)
    out["target_equal"] = all(rk[k][0] == rr[k][0] for k in common)
    for q, name in ((1, "dE"), (2, "G"), (3, "T")):
        out[name] = max(abs(rk[k][q] - rr[k][q]) for k in common)
    out["G_coupled"] = max(abs(rk[k][2] - rr[k][2]) for k in common if k[2] == "coupled")
    # the reference local ΔE agrees with the reference total energies
    out["dE_vs_U"] = max(abs(rr[k][1] - (U[rr[k][0]] - U[k[1]])) for k in rr)
    out["K"] = max(float(np.max(np.abs(a - b))) for a, b in zip(Kx_k + Kr_k, Kx_r + Kr_r))
    # detailed balance and stationarity with π = Boltzmann on the reference U_total
    pi = np.exp(-(U - U.min()) / Tv)
    pi /= pi.sum()
    px, pa = sim.p_x, sim.phys.p_att_eff
    for tag, Kx, Kr in (("ref", Kx_r, Kr_r), ("kernel", Kx_k, Kr_k)):
        out[f"rowsum_{tag}"] = max(float(np.max(np.abs(K.sum(1) - 1.0))) for K in Kx + Kr)
        out[f"db_{tag}"] = max(float(np.max(np.abs(pi[:, None] * K - (pi[:, None] * K).T))) for K in Kx + Kr)
        step = _step(Kx, Kr, px, pa)
        out[f"stat_{tag}"] = float(np.max(np.abs(pi @ step - pi)))
        w, v = np.linalg.eig(step.T)
        k = int(np.argmin(np.abs(w - 1.0)))
        st = np.real(v[:, k])
        st /= st.sum()
        out[f"n_unit_{tag}"] = int(np.sum(np.abs(w - 1.0) < 1e-9))
        out[f"eig_{tag}"] = float(np.max(np.abs(st - pi)))
    out["x_offdiag"] = sum(np.count_nonzero(K - np.diag(np.diag(K))) for K in Kx_r)
    out["lam_hat_01"], out["lam_sum_01"] = ref.lam_hat(0, 1), ref.lam_sum(0, 1)
    return out


@pytest.mark.parametrize("geometry", ["plain", "wrapped"])
@pytest.mark.parametrize("Tv", [1.0, 2.5])
def test_exact_detailed_balance_enumerated(Tv, geometry):
    """Exact enumeration (4 atoms, every (bonds, e) state). R3: an independent reference written from
    the spec (energies, minimum image, Λ, Λ̂ = max, §6.4 acceptance, coupled ΔE) reproduces every
    enumerated transition of the kernel built from oracle primitives (target, ΔE, G‡, T) to 1e-12;
    π = Boltzmann on the reference U_total is then stationary for both, per visit and per step."""
    sim = _db_sim(geometry, Tv)
    out = _reference_check(sim, Tv)
    print(geometry, Tv, {k: v for k, v in out.items()})
    assert out["states_equal"] and out["nb_equal"]
    assert 0.0 < out["lam_hat_01"] < out["lam_sum_01"]         # max and sum really differ here
    assert out["U"] < 1e-12                                     # oracle recompute_U = reference U_total
    assert out["keys_equal"] and out["target_equal"] and out["n_transitions"] > 1000
    assert out["dE"] < 1e-12 and out["G"] < 1e-12 and out["T"] < 1e-12 and out["K"] < 1e-12
    assert out["dE_vs_U"] < 1e-12
    assert out["x_offdiag"] > 0
    for tag in ("ref", "kernel"):
        assert out[f"rowsum_{tag}"] < 1e-14
        assert out[f"db_{tag}"] < 1e-15                         # per-visit detailed balance
        assert out[f"stat_{tag}"] < 1e-14                       # π is stationary for one full step
        assert out[f"n_unit_{tag}"] == 1                        # ... and it is THE stationary law
        assert out[f"eig_{tag}"] < 1e-10


@pytest.mark.parametrize("perturb", _Ref.PERTURBATIONS)
def test_reference_check_is_not_vacuous(perturb):
    """R3: one deliberately wrong reference quantity makes the check fail.
      sum_not_max:    Λ̂ as the §6.3 sum. Catalysis changes rates, never equilibria, so detailed
                      balance still holds; the coupled-barrier agreement check is what catches it.
      drop_estar_dE:  the coupled ΔE without E*: ΔE disagrees by E*, and the reference kernel then
                      violates detailed balance with respect to π.
      drop_estar_U:   U_total without Σ e E*: π from the reference energies is then NOT stationary
                      under the oracle kernel (and U disagrees with recompute_U).
      naive_midpoint: midpoint without the minimum image (torus-straddling geometry): Λ, Λ̂ wrong.
    The agreement tolerance is 1e-12; every perturbation misses it by ≥ 1e-2."""
    geometry = "wrapped" if perturb == "naive_midpoint" else "plain"
    sim = _db_sim(geometry, 1.0)
    out = _reference_check(sim, 1.0, perturb)
    print(perturb, out)
    assert out["states_equal"] and out["keys_equal"]
    if perturb == "sum_not_max":
        assert out["G_coupled"] > 1e-2 and out["K"] > 1e-3        # (G_x = 2 clamps most pairs at 0 either way)
        assert out["dE"] < 1e-12 and out["db_ref"] < 1e-15 and out["stat_ref"] < 1e-14
    elif perturb == "drop_estar_dE":
        assert out["dE"] > 0.5 and out["dE_vs_U"] > 0.5
        assert out["db_ref"] > 1e-3 and out["stat_ref"] > 1e-4
    elif perturb == "drop_estar_U":
        assert out["U"] > 0.5
        assert out["stat_kernel"] > 1e-4 and out["eig_kernel"] > 1e-3
    elif perturb == "naive_midpoint":
        assert out["G"] > 0.1 and out["K"] > 1e-3


# =============================================================== R5. neighbour list N_b

def _brute_nb(sim, b):
    L, r2 = float(sim.L), sim.phys.r_react ** 2
    out = []
    for j in range(sim.N):
        if j != b:
            dx, dy = (float(sim.pos[j, k] - sim.pos[b, k]) for k in (0, 1))
            dx -= L * math.floor(dx / L + 0.5)
            dy -= L * math.floor(dy / L + 0.5)
            if dx * dx + dy * dy < r2:
                out.append(j)
    return out


def test_neighbour_list_sorted_by_index_position_only():
    """R5 (§6.2 / ADR-0022 §6.7 N_b): gather_neighbors returns every j ≠ b with minimum-image
    r_bj < r_react, by position only (bonded partners included; a bonded partner beyond r_react
    excluded; r = r_react exactly excluded), strictly ascending by atom index, whatever the cell
    traversal order. Both the coupled pick and the reverse-move symmetry (review R3) rely on this."""
    # (a) a driven, bonded K = 6 run (type-block indices scattered over the cells), law on
    sim = _xsim(N=400, chem={"seed": 2}, run_seed=11, vents=[{"x": 8.0, "y": 8.0, "R": 6.0, "T": 3.0}], G_x=4.0)
    sim.advance(1500)
    assert sim.cells.nc >= 3
    n_bonded_in = 0
    for b in range(sim.N):
        nb = _nb(sim, b)
        assert nb == _brute_nb(sim, b)
        assert all(x < y for x, y in zip(nb, nb[1:]))
        n_bonded_in += sum(1 for j in sim.bonds[b] if j >= 0 and j in nb)
    assert n_bonded_in > 100, n_bonded_in                        # bonded atoms are in N_b
    # (b) hand-placed: periodic neighbour, exact cut-off, bonded partner beyond r_react
    chem = {"designed": {"valence": [2], "eps": [[0.0]], "B": [[0.0]], "Estar": [1.0], "label": "R5"}}
    pos = [[0.5, 6.25],   # 0: r = 1.25 from atom 3            -> in
           [2.0, 5.0],    # 1: r = 1.5 exactly                 -> out
           [0.5, 3.25],   # 2: r = 1.75, bonded to 3 below     -> out
           [0.5, 5.0],    # 3: b
           [9.75, 5.5],   # 4: across x = 0, r = hypot(0.75, 0.5) -> in
           [1.5, 5.0],    # 5: r = 1.0, bonded to 3 below      -> in
           [5.0, 5.0]]    # 6: far                             -> out
    sim = _xsim(positions=pos, chem=chem, L=10.0)
    _set_state(sim, (frozenset({(2, 3), (3, 5)}), (0,) * 7))
    assert sim.cells.nc >= 3
    assert _nb(sim, 3) == _brute_nb(sim, 3) == [0, 4, 5]
    for b in range(sim.N):
        assert _nb(sim, b) == _brute_nb(sim, b)
    # (c) a single-cell world (nc < 3: no stencil) gives the same sorted list
    rng = np.random.default_rng(5)
    sim = _xsim(positions=rng.uniform(0.0, 5.0, size=(30, 2)).tolist(), chem=chem, L=5.0)
    assert sim.cells.nc == 1
    for b in range(sim.N):
        nb = _nb(sim, b)
        assert nb == _brute_nb(sim, b) and nb == sorted(nb) and len(set(nb)) == len(nb)


def test_sampled_oracle_kernel_matches_boltzmann():
    """The real oracle kernel (Philox draws, §6.2 sweep + §6.7 channel, frozen positions): the joint
    (bonds, e) histogram matches Boltzmann on U_total. Tolerance: the expected TVD of n i.i.d.
    samples, E0 = Σ_k ½·sqrt(2 p_k(1−p_k)/(π n)), times 3 (allows an autocorrelation factor of ~9
    between samples taken 5 steps apart)."""
    sim = _xsim(positions=POS4, chem=CHEM4, L=12.0, p_att=0.2, p_x=0.2, G0=1.5, G0s=1.0, G_x=1.0)
    ref = _Ref(sim)
    states = _bond_states(sim.N, ref.rpairs(), ref.val)
    U = np.array([ref.U(*st) for st in states])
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

def _motif_sim(n_weak, strong, M=300, Gx=4.0, lam_w=1.0, lam_s=3.0, Es=12.0, Es_other=None):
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
                         "B": np.zeros((4, 4)).tolist(), "lam": lam.tolist(),
                         "Estar": [Es] + [Es if Es_other is None else Es_other] * 3,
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
    not lower it further (max); with G_x = 2.5 < Λ̂ the barrier clamps at 0.
    Reversible motifs: carrier E* = 1, every other type E* = 50 (only carriers change state), so each
    carrier cycles coupled Form <-> coupled Break many times (ΔE_Form = −E*, ΔE_Break = +E*,
    |N_b| = 1, p_att = 0). Exact exposures, counted at the start of each step (b is visited at most
    once per step and nothing else changes b, j or e_b):
      coupled Form   e_b = 1, b and j unbonded (valid, downhill)  hazard p_x·½·e^{−G‡}
      coupled Break  e_b = 0, b–j bonded                         hazard p_x·½·e^{−(G‡ + E*)}
      flip down/up   e_b = 1 / e_b = 0                           hazard p_x·½·e^{−G_x} / ·e^{−(G_x + E*)}
    ≥ 1.5·10⁴ expected coupled events per direction, so a 5 % rate bias is ≥ 6σ (asserted).
    (The earlier version used E* = 12: each of the 300 carriers was consumed once, so the count was
    capped near 300 and the test could not resolve a bias below ~20 %.)"""
    Gx = 2.5 if case == "clamp" else 4.0
    n_weak = 8 if case == "strong+8weak" else 0
    Es = 1.0
    sim, car = _motif_sim(n_weak, 1, Gx=Gx, lam_s=3.0, Es=Es, Es_other=50.0)
    jj = car + len(car)
    g = max(0.0, Gx - 3.0)
    nsteps = 8000 if case == "clamp" else 20000
    ex = np.zeros(4, dtype=np.int64)                            # Form, Break, flip down, flip up
    with _one_thread():
        for _ in range(nsteps):
            e = sim.e[car] == 1
            bb = sim.bonds[car, 0]
            free = (bb < 0) & (sim.bonds[jj, 0] < 0)
            ex += (np.count_nonzero(e & free), np.count_nonzero(~e & (bb == jj)),
                   np.count_nonzero(e), np.count_nonzero(~e))
            sim.advance(1, do_move=False)
    h = sim.p_x * 0.5
    pred = (h * math.exp(-g) * ex[0], h * math.exp(-(g + Es)) * ex[1],
            h * math.exp(-Gx) * ex[2], h * math.exp(-(Gx + Es)) * ex[3])
    got = (int(sim.xform_cnt[0, 1].sum()), int(sim.xbreak_cnt[0, 1].sum()),
           int(sim.xflip_cnt[0, 1]), int(sim.xflip_cnt[0, 0]))
    print(f"{case} (G‡ = {g}): " + ", ".join(f"{k} {n} vs {p:.0f} ({(n - p) / math.sqrt(p):+.2f}σ)"
                                            for k, n, p in zip(("form", "break", "down", "up"), got, pred)))
    assert int(sim.xform_cnt.sum()) == got[0] and int(sim.xbreak_cnt.sum()) == got[1]
    assert not sim.e[len(car):].any()                           # only carriers changed state
    for n, p in zip(got, pred):
        assert abs(n - p) < 4 * math.sqrt(p), (got, pred)
    for p in pred[:2]:
        assert 0.05 * p >= 6 * math.sqrt(p)                     # power: a 5 % bias would be ≥ 6σ
    assert sim.ledger_check()["ledger_ok"]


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
