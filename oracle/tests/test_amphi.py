"""exp-007: prebuilt linear molecules (world.initial_molecules, RunConfig.init) and the read-only
amphiphile observables (ark_oracle.amphi)."""
import hashlib
import math

import numpy as np
import pytest

from ark_oracle.amphi import bilayer_order, clusters, vesicles
from ark_oracle.config import RunConfig
from ark_oracle.simulation import Simulation
from ark_oracle.world import initial_molecules

CHEM = {"designed": {"valence": [1, 2], "counts": [100, 200],
                     "traits": {"theta": [math.pi / 2, 0.0], "phi": [0.0, 0.0], "psi": [0.0, 0.0]},
                     "kappa": [0.0, 10.0], "psi0": [math.pi, math.pi], "label": "test amphiphile"}}


def _mi(d, L):
    return d - L * np.rint(d / L)


def test_initial_molecules_geometry_and_determinism():
    L = math.sqrt(3000 / 0.4)
    p1, t1, b1 = initial_molecules([0, 1, 1], 1000, L, 3)
    p2, t2, b2 = initial_molecules([0, 1, 1], 1000, L, 3)
    assert np.array_equal(p1, p2) and np.array_equal(b1, b2)
    p3, _, _ = initial_molecules([0, 1, 1], 1000, L, 4)
    assert not np.array_equal(p1, p3)
    assert list(t1[:6]) == [0, 1, 1, 0, 1, 1] and np.all((p1 >= 0) & (p1 < L))
    m = np.arange(1000)
    for a, b in ((3 * m, 3 * m + 1), (3 * m + 1, 3 * m + 2)):
        assert np.allclose(np.linalg.norm(_mi(p1[a] - p1[b], L), axis=1), 1.0)
        assert all(b_ in b1[a_] for a_, b_ in zip(a, b))
    assert list(b1[0]) == [1, -1, -1, -1] and list(b1[1]) == [0, 2, -1, -1]
    # straight: the end-to-end distance is 2
    assert np.allclose(np.linalg.norm(_mi(p1[3 * m] - p1[3 * m + 2], L), axis=1), 2.0)
    # no two atoms closer than σ (bonded ones are exactly σ)
    d = np.sqrt(((_mi(p1[:, None, :] - p1[None, :, :], L)) ** 2).sum(-1))
    np.fill_diagonal(d, 9.0)
    assert d.min() >= 1.0 - 1e-9


def test_simulation_with_prebuilt_trimers_ledger_and_checks():
    cfg = RunConfig(N=300, density=0.3, run_seed=2, chemistry=CHEM, law_bend_noncross=True,
                    init={"kind": "linear", "template": [0, 1, 1], "n_mol": 100},
                    physics_overrides={"p_att": 0.0, "A_s": 0.0})
    sim = Simulation(cfg)
    b0 = sim.bonds.copy()
    assert sim.extra_U() == (pytest.approx(0.0, abs=1e-9), 0.0)        # straight trimers, ψ0 = π
    sim.advance(1500)
    chk = sim.ledger_check()
    assert chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"]
    assert np.array_equal(sim.bonds, b0)                                   # p_att = 0: no reactions
    assert sim.form_cnt.sum() == 0 and sim.break_cnt.sum() == 0 and sim.swap_cnt.sum() == 0
    assert sim.extra_U()[0] > 0.0 and sim.extra_U()[1] == 0.0


def test_init_validation():
    bad = {"designed": dict(CHEM["designed"], valence=[1, 1])}
    with pytest.raises(ValueError):
        Simulation(RunConfig(N=300, chemistry=bad, init={"kind": "linear", "template": [0, 1, 1], "n_mol": 100}))
    with pytest.raises(ValueError):
        Simulation(RunConfig(N=300, chemistry=CHEM, init={"kind": "linear", "template": [0, 1, 1], "n_mol": 99}))


# ------------------------------------------------------------------ synthetic structures

def _ring_vesicle(L=60.0, R1=5.0, heads_in=True):
    """Two-leaflet ring of radial trimers centred at (L/2, L/2): inner leaflet with its first
    bead at R1, outer leaflet ending at R1 + 5. heads_in=False swaps H and T roles."""
    c = np.array([L / 2, L / 2])
    pos, types, mols = [], [], []
    for rads, n in (((R1, R1 + 1, R1 + 2), int(math.ceil(2 * math.pi * R1 / 0.9))),
                    ((R1 + 5, R1 + 4, R1 + 3), int(math.ceil(2 * math.pi * (R1 + 5) / 0.9)))):
        for k in range(n):
            a = 2 * math.pi * (k + 0.5) / n
            u = np.array([math.cos(a), math.sin(a)])
            rr = rads if heads_in else rads[::-1]
            base = len(pos)
            for r in rr:
                pos.append(c + r * u)
            types += [0, 1, 1]
            mols.append(base)
    pos = np.array(pos) % L
    N = len(pos)
    bonds = -np.ones((N, 4), dtype=np.int32)
    for b in mols:
        bonds[b] = [b + 1, -1, -1, -1]
        bonds[b + 1] = [b, b + 2, -1, -1]
        bonds[b + 2] = [b + 1, -1, -1, -1]
    return pos, np.array(types, dtype=np.int32), bonds, L


def _ids(N):
    m = np.arange(N // 3)
    return 3 * m, 3 * m + 1, 3 * m + 2


def test_vesicle_head_lined_and_tail_lined():
    pos, types, bonds, L = _ring_vesicle()
    h0 = hashlib.sha256(pos.tobytes() + types.tobytes() + bonds.tobytes()).hexdigest()
    v = vesicles(pos, types, bonds, L)
    assert hashlib.sha256(pos.tobytes() + types.tobytes() + bonds.tobytes()).hexdigest() == h0
    assert len(v["vesicle_idx"]) == 1
    c = v["det"]["compartments"][v["vesicle_idx"][0]]
    assert c["head_fraction"] >= 0.95 and c["area"] >= 30.0
    assert abs(c["centroid"][0] - L / 2) < 0.5 and abs(c["centroid"][1] - L / 2) < 0.5
    # swap roles: the lumen is lined by tails -> enclosed but not a vesicle
    pos2, types2, bonds2, _ = _ring_vesicle(heads_in=False)
    v2 = vesicles(pos2, types2, bonds2, L)
    lumen = [q for q, c in enumerate(v2["det"]["compartments"])
             if abs(c["centroid"][0] - L / 2) < 0.5 and abs(c["centroid"][1] - L / 2) < 0.5 and c["area"] > 30]
    assert len(lumen) == 1 and v2["lining"][lumen[0]]["head_fraction"] < 0.1
    assert lumen[0] not in v2["vesicle_idx"]
    # cluster class "closed" when facing a vesicle
    head, mid, end = _ids(len(pos))
    fv = v["facing"][:, v["vesicle_idx"]].any(1).astype(bool)
    cl, nfree = clusters(pos, head, mid, end, L, fv)
    assert nfree == 0 and [c["cls"] for c in cl] == ["closed"] and not cl[0]["wraps"]


def test_bilayer_order_flat_bilayer_micelle_and_gas():
    L = 30.0
    pos, types = [], []
    for x in np.arange(30) + 0.5:
        for ys in ((10, 11, 12), (15, 14, 13)):
            pos += [[x, y] for y in ys]
            types += [0, 1, 1]
    pos = np.array(pos, dtype=float)
    N = len(pos)
    head, mid, end = _ids(N)
    tails = np.sort(np.concatenate([mid, end]))
    p0 = pos.copy()
    f, ordered, S2, nn = bilayer_order(pos, head, mid, end, tails, L)
    assert np.array_equal(pos, p0)
    assert f == 1.0
    cl, nfree = clusters(pos, head, mid, end, L)
    assert len(cl) == 1 and cl[0]["wraps"] and cl[0]["cls"] == "strip" and nfree == 0
    # 2D micelle: 8 radial trimers, heads out
    c = np.array([15.0, 15.0])
    mp = []
    for k in range(8):
        u = np.array([math.cos(2 * math.pi * k / 8), math.sin(2 * math.pi * k / 8)])
        mp += [c + 3.2 * u, c + 2.2 * u, c + 1.2 * u]
    mp = np.array(mp)
    h, m_, e = _ids(24)
    f, ordered, S2, nn = bilayer_order(mp, h, m_, e, np.sort(np.concatenate([m_, e])), L)
    assert f == 0.0
    cl, nfree = clusters(mp, h, m_, e, L)
    assert len(cl) == 1 and cl[0]["cls"] == "micelle" and cl[0]["asphericity"] < 0.1
    # dilute random gas of trimers: little order, mostly free
    g, _, _ = initial_molecules([0, 1, 1], 100, 40.0, 1)
    h, m_, e = _ids(300)
    f, *_ = bilayer_order(g, h, m_, e, np.sort(np.concatenate([m_, e])), 40.0)
    assert f < 0.1


def test_prebuilt_vesicle_init_geometry_and_detection():
    from ark_oracle.world import vesicle_ring
    chem = {"designed": dict(CHEM["designed"], counts=[1000, 2000],
                             traits={"theta": [3 * math.pi / 4, 0.0], "phi": [0.0, 0.0], "psi": [0.0, 0.0]})}
    cfg = RunConfig(N=3000, density=0.4, run_seed=1, chemistry=chem,
                    init={"kind": "vesicle", "template": [0, 1, 1], "n_mol": 1000, "lumen_radius": 6.0, "spacing": 1.0})
    sim = Simulation(cfg)
    info = sim.init_info
    assert info["n_inner"] == 40 and info["n_outer"] == 59
    L = sim.L
    c = np.array([L / 2, L / 2])
    ring, _ = vesicle_ring(c)
    nm = info["n_membrane"]
    assert np.allclose(sim.pos[:3 * nm], ring % L)
    r = np.linalg.norm(_mi(sim.pos - c, L), axis=1)
    assert np.all(r[3 * nm:] > info["outer_radius"] + 1.0)              # random trimers outside
    assert np.all(r > 6.0)                                               # empty lumen
    # inner leaflet: heads innermost; outer leaflet: heads outermost
    m_in = np.arange(info["n_inner"])
    assert np.allclose(r[3 * m_in], 6.5) and np.allclose(r[3 * m_in + 2], 8.5)
    m_out = np.arange(info["n_inner"], nm)
    assert np.allclose(r[3 * m_out], 11.5) and np.allclose(r[3 * m_out + 2], 9.5)
    d = np.sqrt((_mi(sim.pos[:, None, :] - sim.pos[None, :, :], L) ** 2).sum(-1))
    np.fill_diagonal(d, 9.0)
    assert d.min() >= 1.0 - 1e-9
    v = vesicles(sim.pos, sim.types, sim.bonds, L)
    assert len(v["vesicle_idx"]) == 1
    cc = v["det"]["compartments"][v["vesicle_idx"][0]]
    assert cc["head_fraction"] == 1.0 and 100.0 < cc["area"] < 113.1
    # clusters with labels: the 99 membrane trimers form one cluster
    head, mid, end = _ids(3000)
    cl, nfree, lab = clusters(sim.pos, head, mid, end, L, return_labels=True)
    assert len(set(lab[:nm].tolist())) == 1 and lab[0] >= 0 and cl[lab[0]]["n_trimers"] >= nm
    # linear init unchanged by the new optional arguments
    p1, _, _ = initial_molecules([0, 1, 1], 200, 40.0, 5)
    p2, _, _ = initial_molecules([0, 1, 1], 200, 40.0, 5, fixed=None, exclude=None)
    assert np.array_equal(p1, p2)


def test_prebuilt_rings_init():
    """exp-008: 40 regular rings of one type, bond length 1, far apart; ledger closes."""
    for n in (12, 24):
        N = 40 * n
        chem = {"designed": {"valence": [2], "counts": [N], "eps": [[0.0]], "B": [[-4.0]], "lam": [[[0.0]]],
                             "label": "rings"}}
        cfg = RunConfig(N=N, density=0.1, run_seed=1, chemistry=chem, physics_overrides={"G0": 4.0, "G0s": 8.0},
                        init={"kind": "rings", "n_ring": 40, "ring_size": n, "bond_length": 1.0})
        sim = Simulation(cfg)
        L = sim.L
        i = np.arange(N)
        j = (i // n) * n + (i % n + 1) % n
        assert np.allclose(np.linalg.norm(_mi(sim.pos[i] - sim.pos[j], L), axis=1), 1.0)
        assert np.all((sim.bonds >= 0).sum(1) == 2) and all(j_ in sim.bonds[i_] for i_, j_ in zip(i, j))
        d = np.sqrt((_mi(sim.pos[:, None, :] - sim.pos[None, :, :], L) ** 2).sum(-1))
        same = (i[:, None] // n) == (i[None, :] // n)
        assert d[~same].min() > 5.0                                      # rings far apart
        R = 1.0 / (2 * math.sin(math.pi / n))
        c = sim.pos[:n].mean(0)
        assert np.allclose(np.linalg.norm(sim.pos[:n] - c, axis=1), R)
    sim.advance(1000)
    chk = sim.ledger_check()
    assert chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"]
