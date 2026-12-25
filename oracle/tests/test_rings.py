"""exp-006 ring tracker (ark_oracle.rings, read-only observation) and the Track A′ energy
scalings (RunConfig.scale_B / scale_eps; 1.0 = v0.2.3 bit-identical)."""
import hashlib
import itertools
import math
import time

import numpy as np
import pytest

from ark_oracle.config import RunConfig
from ark_oracle.rings import _mcb_block, find_rings, track_rings
from ark_oracle.simulation import Simulation
from conftest import full_state, here, small_sim


def _bonds_from_edges(N, edges):
    b = -np.ones((N, 4), dtype=np.int32)
    for i, j in edges:
        for a, c in ((i, j), (j, i)):
            row = sorted([x for x in b[a] if x >= 0] + [c])
            b[a, :len(row)] = row
    return b


def _ring_positions(n, centre, R, N_total, L, rng):
    pos = rng.uniform(0, L, size=(N_total, 2))
    for k in range(n):
        a = 2 * math.pi * k / n
        pos[k] = [(centre[0] + R * math.cos(a)) % L, (centre[1] + R * math.sin(a)) % L]
    return pos


def test_synthetic_ring_detected_tracked_and_broken():
    L = 40.0
    n = 24
    rng = np.random.default_rng(0)
    R = n / (2 * math.pi)
    pos = _ring_positions(n, (39.0, 20.0), R, 60, L, rng)          # crosses the x boundary
    pos[n:n + 5] = [[(39.0 + 0.5 * k) % L, 20.0 + 0.3 * k] for k in range(5)]   # 5 atoms inside
    edges = [(k, (k + 1) % n) for k in range(n)] + [(30, 31), (31, 32)]    # + a chain elsewhere
    bonds = _bonds_from_edges(60, edges)
    pos0, b0 = pos.copy(), bonds.copy()
    r = find_rings(pos, bonds, L)
    assert np.array_equal(pos, pos0) and np.array_equal(bonds, b0)        # inputs not mutated
    assert len(r["rings"]) == 1 and r["n_wrapping"] == 0
    ring = r["rings"][0]
    assert ring["length"] == n and sorted(ring["atoms"]) == list(range(n))
    assert abs(ring["area"] - 0.5 * n * R * R * math.sin(2 * math.pi / n)) < 1e-9
    inside_expected = sum(1 for i in range(n, 60)
                          if np.hypot(*(((pos[i] - [39.0, 20.0] + L / 2) % L) - L / 2)) < R * math.cos(math.pi / n))
    assert ring["n_inside"] == inside_expected >= 5
    # tracking: present 3 snapshots, then one bond breaks -> track ends, a new chain is no ring
    broken = _bonds_from_edges(60, edges[1:])
    frames = [(s, find_rings(pos, bonds, L)) for s in (0, 1, 2)] + [(3, find_rings(pos, broken, L))]
    tr = track_rings(frames)
    assert len(tr) == 1 and tr[0]["n_snapshots"] == 3 and tr[0]["lifetime"] == 3.0
    assert tr[0]["censored_start"] and not tr[0]["censored_end"]
    # re-formed later: a new track, right-censored at the window end
    frames.append((4, find_rings(pos, bonds, L)))
    tr = track_rings(frames)
    assert len(tr) == 2 and tr[1]["censored_end"] and tr[1]["n_snapshots"] == 1


def test_short_rings_ignored_and_min_len():
    L = 30.0
    rng = np.random.default_rng(1)
    pos = _ring_positions(12, (15, 15), 12 / (2 * math.pi), 12, L, rng)
    bonds = _bonds_from_edges(12, [(k, (k + 1) % 12) for k in range(12)])
    assert find_rings(pos, bonds, L)["rings"] == []
    assert len(find_rings(pos, bonds, L, min_len=12)["rings"]) == 1


def test_wrapping_chain_gives_no_ring():
    L = 20.0
    n = 20                                    # a closed chain of 20 bonds of length 1 along x
    pos = np.array([[k * 1.0 + 0.5, 7.0] for k in range(n)])
    bonds = _bonds_from_edges(n, [(k, (k + 1) % n) for k in range(n)])
    r = find_rings(pos, bonds, L)
    assert r["rings"] == [] and r["n_wrapping"] == 1


def _all_cycles(nv, edges):
    """Every simple cycle (as an edge-index set) of a small graph, by DFS."""
    adj = {v: [] for v in range(nv)}
    for k, (a, b) in enumerate(edges):
        adj[a].append((b, k))
        adj[b].append((a, k))
    out = set()

    def dfs(start, v, vis, es):
        for w, k in adj[v]:
            if w == start and len(es) >= 2 and k not in es:
                out.add(frozenset(es + [k]))
            elif w > start and w not in vis:
                dfs(start, w, vis | {w}, es + [k])
    for s in range(nv):
        dfs(s, s, {s}, [])
    return out


def test_mcb_weight_matches_bruteforce():
    """Horton MCB total length = brute-force greedy MCB on random small biconnected graphs."""
    rng = np.random.default_rng(3)
    tested = 0
    for trial in range(300):
        nv = int(rng.integers(5, 9))
        cyc = [(k, (k + 1) % nv) for k in range(nv)]                     # Hamiltonian cycle → 2-connected
        extra = [e for e in itertools.combinations(range(nv), 2) if e not in cyc and (e[1], e[0]) not in cyc
                 and not (e[0] == 0 and e[1] == nv - 1)]
        rng.shuffle(extra)
        edges = sorted({(min(a, b), max(a, b)) for a, b in cyc + extra[:int(rng.integers(1, 4))]})
        mcb = _mcb_block(edges)
        need = len(edges) - nv + 1
        assert len(mcb) == need
        # brute force: greedy over all cycles by length
        cycles = sorted(_all_cycles(nv, edges), key=lambda c: (len(c), sorted(c)))
        piv, w = {}, 0
        for c in cycles:
            r = sum(1 << k for k in c)
            while r:
                hb = r.bit_length() - 1
                if hb in piv:
                    r ^= piv[hb]
                else:
                    piv[hb] = r
                    w += len(c)
                    break
        assert sum(len(c) for c in mcb) == w, (edges, mcb)
        # every basis cycle is a simple chordless cycle
        es = set(edges)
        for c in mcb:
            vs = {a for e in c for a in e}
            assert len(vs) == len(c)
            assert not any((a, b) in es and (a, b) not in set(c) for a, b in itertools.combinations(sorted(vs), 2))
        tested += 1
    assert tested == 300


def test_ring_inside_polycyclic_block():
    """A big ring sharing an edge with a small ring: both are MCB cycles; the 3-ring is ignored."""
    L = 50.0
    n = 20
    rng = np.random.default_rng(4)
    R = n / (2 * math.pi)
    pos = _ring_positions(n, (25, 25), R, n + 1, L, rng)
    pos[n] = pos[0] + (pos[1] - pos[0]) * 0.5 + [0.8, 0.0]
    edges = [(k, (k + 1) % n) for k in range(n)] + [(0, n), (1, n)]
    r = find_rings(pos, _bonds_from_edges(n + 1, edges), L)
    assert [x["length"] for x in r["rings"]] == [n] and r["cyclomatic"] == 2


def test_tracker_on_simulation_state_is_read_only_and_fast():
    sim = small_sim(N=2000, chem={"seed": 1002}, run_seed=1)
    sim.Btab = sim.Btab * 2.0
    sim._refresh()
    sim.advance(3000)
    before = {k: v.copy() for k, v in full_state(sim).items()}
    find_rings(sim.pos, sim.bonds, sim.L)               # compile
    t = time.time()
    r = find_rings(sim.pos, sim.bonds, sim.L)
    assert time.time() - t < 2.0
    after = full_state(sim)
    assert all(np.array_equal(before[k], after[k]) for k in before)
    assert r["n_chorded"] == 0 and r["n_mcb_cycles"] == r["cyclomatic"]


# ---------------------------------------------------------------- energy scalings

def _hash(sim):
    st = full_state(sim)
    m = hashlib.sha256()
    for k in sorted(st):
        m.update(k.encode())
        m.update(np.ascontiguousarray(st[k]).tobytes())
    return m.hexdigest()


def test_scaling_one_is_v023_bit_identical():
    """scale_B = scale_eps = 1: the v0.2.3 hash recorded before any exp-005/006 code existed."""
    cfg = RunConfig(N=500, run_seed=7, chemistry={"seed": 2}, scale_B=1.0, scale_eps=1.0)
    sim = Simulation(cfg)
    sim.advance(1000)
    assert _hash(sim) == here("9d2875a8cdbb06240481de24789971044953830e601b9b6934db3aac999f04ca")


def test_scaling_applies_to_tables_and_is_recorded(tmp_path):
    from ark_oracle.chemistry import Chemistry
    from ark_oracle.run import execute
    c = Chemistry.from_seed(1003)
    sim = Simulation(RunConfig(N=300, chemistry={"seed": 1003}, scale_B=2.0, scale_eps=0.0))
    assert np.array_equal(sim.Btab, 2.0 * c.B) and np.all(sim.eps == 0.0)
    assert np.array_equal(sim.lam, c.lam) and np.array_equal(sim.valence, c.valence)
    cfg = RunConfig(run_id="scal", N=300, steps=200, n_obs=100, n_check=100, chemistry={"seed": 1003},
                    scale_B=2.0, scale_eps=0.0, snapshot_every=50, snapshot_start=100)
    d = execute(cfg, tmp_path, quiet=True)
    import json
    j = json.loads((d / "config.json").read_text())
    assert j["scale_B"] == 2.0 and j["scale_eps"] == 0.0 and j["energy_scaling"]["scale_B"] == 2.0
    snaps = sorted(int(p.stem.split("_")[1]) for p in (d / "snapshots").glob("pos_*.f32"))
    assert snaps == [100, 150, 200]
    for row in open(d / "ledger.csv").read().splitlines()[1:]:
        assert row.split(",")[5] == "1"


def test_barrier_overrides_base_bit_identical_and_recorded(tmp_path):
    """exp-009 arms: explicit G0 = 4, G0s = 3 overrides (the §9 defaults) reproduce the v0.2.3 hash;
    G0 = 7, G0s = 6 changes the trajectory and is recorded in config.json (physics + overrides)."""
    import json
    from ark_oracle.run import execute
    sim = Simulation(RunConfig(N=500, run_seed=7, chemistry={"seed": 2}, physics_overrides={"G0": 4.0, "G0s": 3.0}))
    sim.advance(1000)
    assert _hash(sim) == here("9d2875a8cdbb06240481de24789971044953830e601b9b6934db3aac999f04ca")
    sim = Simulation(RunConfig(N=500, run_seed=7, chemistry={"seed": 2}, physics_overrides={"G0": 7.0, "G0s": 6.0}))
    sim.advance(1000)
    assert _hash(sim) != here("9d2875a8cdbb06240481de24789971044953830e601b9b6934db3aac999f04ca")
    cfg = RunConfig(run_id="g7", N=300, steps=100, n_obs=100, n_check=100, chemistry={"seed": 1003}, scale_B=2.0,
                    physics_overrides={"G0": 7.0, "G0s": 6.0})
    j = json.loads((execute(cfg, tmp_path, quiet=True) / "config.json").read_text())
    assert j["physics"]["G0"] == 7.0 and j["physics"]["G0s"] == 6.0
    assert j["physics_overrides"] == {"G0": 7.0, "G0s": 6.0} and j["scale_B"] == 2.0
