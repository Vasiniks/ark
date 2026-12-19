"""§11.3 compartment detector on synthetic configurations, and §11.4 read-only."""
import hashlib
import time

import numpy as np
import pytest

from ark_oracle.compartments import chi2_sf, detect, detect_both, grid_size, to_json, track


# ---------------------------------------------------------------- builders

class System:
    """Positions, types and bond edges assembled from pieces; `arrays(L)` gives the state."""

    def __init__(self):
        self.pos = []
        self.types = []
        self.edges = []

    def add(self, pts, t=0, edges=()):
        off = len(self.pos)
        pts = np.atleast_2d(np.asarray(pts, dtype=float))
        self.pos.extend(pts.tolist())
        tt = np.broadcast_to(np.asarray(t), (len(pts),))
        self.types.extend(int(x) for x in tt)
        self.edges.extend((off + i, off + j) for i, j in edges)
        return np.arange(off, off + len(pts))

    def ring(self, n, centre, phase=0.0, t=0, bond=1.0, drop=()):
        R = bond / (2 * np.sin(np.pi / n))
        th = phase + 2 * np.pi * np.arange(n) / n
        pts = np.c_[centre[0] + R * np.cos(th), centre[1] + R * np.sin(th)]
        edges = [(i, (i + 1) % n) for i in range(n) if i not in drop]
        return self.add(pts, t, edges)

    def chain(self, pts, t=0, closed=False):
        k = len(pts)
        edges = [(i, i + 1) for i in range(k - 1)] + ([(k - 1, 0)] if closed else [])
        return self.add(pts, t, edges)

    def arrays(self, L):
        N = len(self.pos)
        pos = np.mod(np.asarray(self.pos, dtype=np.float64), L)
        bonds = -np.ones((N, 4), dtype=np.int32)
        for i, j in self.edges:
            for x, y in ((i, j), (j, i)):
                k = int((bonds[x] >= 0).sum())
                bonds[x, k] = y
                bonds[x, :k + 1] = np.sort(bonds[x, :k + 1])
        return pos, np.asarray(self.types, dtype=np.int32), bonds


def polygon_area(n, bond=1.0):
    R = bond / (2 * np.sin(np.pi / n))
    return 0.5 * n * R * R * np.sin(2 * np.pi / n)


def rect_ring(x0, y0, w, hgt):
    """Perimeter points of a w×hgt rectangle with unit spacing, in order."""
    pts = [(x0 + i, y0) for i in range(w)] + [(x0 + w, y0 + j) for j in range(hgt)]
    pts += [(x0 + w - i, y0 + hgt) for i in range(w)] + [(x0, y0 + hgt - j) for j in range(hgt)]
    return np.array(pts, dtype=float)


RNG = np.random.default_rng(7)
ORIENTATIONS = [(RNG.uniform(0, 2 * np.pi), RNG.uniform(10, 20, size=2)) for _ in range(40)]
ORIENTATIONS += [(np.pi / 4, np.array([15.0, 15.0])), (0.0, np.array([15.0, 15.0])),
                 (np.pi / 24, np.array([15.25, 15.25]))]


# ---------------------------------------------------------------- single configurations

@pytest.mark.parametrize("phase,centre", ORIENTATIONS)
def test_closed_ring_is_one_compartment(phase, centre):
    s = System()
    s.ring(24, centre, phase)
    L = 30.0
    for conn in (4, 8):
        for sp in (0.5, 0.25):
            assert detect(*s.arrays(L), L, connectivity=conn, spacing=sp)["n_compartments"] == 1
    r = detect(*s.arrays(L), L)
    assert r["n_compartments"] == 1
    c = r["compartments"][0]
    A = polygon_area(24)
    h = r["params"]["h"]
    # walls are 1–2 cells thick: interior loses at most perimeter·h
    assert A - 24 * h <= c["area"] <= A
    assert abs(c["area_est"] - A) <= 0.5 * 24 * h
    assert np.allclose(c["centroid"], np.mod(centre, L), atol=0.3)
    assert c["boundary_atom_ids"] == list(range(24))
    assert c["boundary_molecules"][0]["size"] == 24


def test_ring_area_converges_with_grid():
    s = System()
    s.ring(24, (15, 15), 0.3)
    A = polygon_area(24)
    errs = [abs(detect(*s.arrays(30.0), 30.0, spacing=sp)["compartments"][0]["area_est"] - A)
            for sp in (0.5, 0.25, 0.125)]
    assert errs[2] < 0.6 and errs[2] <= errs[0]


def gap_ring(n, gap, centre, phase):
    """n atoms on a circle: n−1 consecutive chords of length 1 (bonded) and one of length
    `gap` (not bonded)."""
    lo, hi = 0.5, 50.0
    for _ in range(200):
        R = 0.5 * (lo + hi)
        tot = (n - 1) * 2 * np.arcsin(0.5 / R) + 2 * np.arcsin(min(1.0, gap / (2 * R)))
        lo, hi = (lo, R) if tot < 2 * np.pi else (R, hi)
    th = phase + 2 * np.arcsin(0.5 / R) * np.arange(n)
    return np.c_[centre[0] + R * np.cos(th), centre[1] + R * np.sin(th)]


@pytest.mark.parametrize("phase,centre", ORIENTATIONS)
def test_ring_with_one_bond_removed_leaks(phase, centre):
    """Leak check. Guaranteed: a gap ≥ h·√5 always leaks (1.118σ at h = 0.5σ, 0.56σ at
    h = 0.25σ), so a 1σ gap always leaks at h = 0.25σ and a 1.15σ gap at h = 0.5σ."""
    for drop in (0, 7):
        s = System()
        s.ring(24, centre, phase, drop=(drop,))
        r = detect(*s.arrays(30.0), 30.0, spacing=0.25)
        assert r["n_compartments"] == 0 and r["n_enclosed"] == 0
    s = System()
    s.chain(gap_ring(24, 1.15, centre, phase))
    r = detect(*s.arrays(30.0), 30.0)
    assert r["n_compartments"] == 0 and r["n_enclosed"] == 0


def test_one_sigma_gap_at_spec_grid_mostly_leaks():
    """At the spec grid (0.5σ) an exactly 1σ gap is at the resolution limit: it may be sealed
    when both ends fall in 4-adjacent cells. Measured ≈1.6% of orientations; require ≤ 4%."""
    rng = np.random.default_rng(11)
    sealed = 0
    for _ in range(300):
        s = System()
        s.ring(24, rng.uniform(5, 25, 2), rng.uniform(0, 2 * np.pi), drop=(int(rng.integers(24)),))
        sealed += detect(*s.arrays(30.0), 30.0, molecules=False)["n_enclosed"] > 0
    assert sealed <= 12


def test_open_chain_gives_zero():
    s = System()
    s.chain(np.c_[5 + np.arange(15), 10 + 0.3 * np.sin(np.arange(15))])
    s.chain(np.c_[20 + 3 * np.cos(np.linspace(0, 5, 12)), 20 + 3 * np.sin(np.linspace(0, 5, 12))])
    r = detect(*s.arrays(30.0), 30.0)
    assert r["n_compartments"] == 0 and r["n_enclosed"] == 0


@pytest.mark.parametrize("off", [0.0, 0.13, 0.25, 0.37])
def test_diagonal_diamond(off):
    """A square ring rotated 45°: every bond is diagonal to the grid."""
    k = 8
    a = 1 / np.sqrt(2)
    side = [np.array([i * a, i * a]) for i in range(k)]
    pts = []
    for d in (np.array([a, a]), np.array([-a, a]), np.array([-a, -a]), np.array([a, -a])):
        start = pts[-1] + d if pts else np.array([10.0 + off, 15.0 + off])
        for i in range(k):
            pts.append(start + i * d)
    pts = np.array(pts)
    s = System()
    s.chain(pts, closed=True)
    assert detect(*s.arrays(30.0), 30.0)["n_compartments"] == 1
    for conn in (4, 8):
        assert detect(*s.arrays(30.0), 30.0, connectivity=conn)["n_compartments"] == 1
    # a missing bond on a diagonal side: a 1σ diagonal gap spans 1.41 cells per axis, so for
    # atoms off the grid lines its end cells are never 4-adjacent and it leaks with 8-connected
    # empty space. An atom exactly on a grid corner (off = 0) lies in four closed cells; then
    # only the h·√5 bound holds, which a 1σ gap at h = 0.5σ does not meet.
    for gap_at in (len(pts) - 1, 11, 3):
        s2 = System()
        s2.add(pts, 0, [(i, (i + 1) % len(pts)) for i in range(len(pts)) if i != gap_at])
        if off != 0.0:
            assert detect(*s2.arrays(30.0), 30.0)["n_enclosed"] == 0
        assert detect(*s2.arrays(30.0), 30.0, spacing=0.25)["n_enclosed"] == 0


def test_nested_rings_give_two():
    s = System()
    s.ring(80, (20, 20))
    s.ring(24, (20, 20), 0.1)
    r = detect(*s.arrays(40.0), 40.0)
    assert r["n_compartments"] == 2
    areas = sorted(c["area"] for c in r["compartments"])
    assert areas[0] == pytest.approx(polygon_area(24), abs=12)
    assert areas[1] == pytest.approx(polygon_area(80) - polygon_area(24), abs=60)


def test_ring_across_periodic_boundary():
    L = 30.0
    base = System()
    base.ring(24, (15, 15), 0.2)
    a0 = detect(*base.arrays(L), L)["compartments"][0]["area"]
    for centre in [(0.0, 15.0), (15.0, 29.9), (0.2, 0.1), (29.5, 29.5)]:
        s = System()
        s.ring(24, centre, 0.2)
        r = detect(*s.arrays(L), L)
        assert r["n_compartments"] == 1
        c = r["compartments"][0]
        assert abs(c["area"] - a0) <= 2.0          # grid phase changes only
        d = (np.asarray(c["centroid"]) - np.asarray(centre) + L / 2) % L - L / 2
        assert np.all(np.abs(d) < 0.3)


def test_wrapping_chain_is_not_an_enclosure():
    L = 20.0
    s = System()
    s.chain(np.c_[np.arange(20) + 0.3, np.full(20, 7.2)], closed=True)          # straight, along x
    r = detect(*s.arrays(L), L)
    assert r["n_compartments"] == 0 and r["n_enclosed"] == 0 and r["n_wrapping"] == 1
    # two parallel wrapping chains cut the torus into two bands: both wrap, neither is enclosed
    s.chain(np.c_[np.arange(20) + 0.6, np.full(20, 14.1)], closed=True)
    r = detect(*s.arrays(L), L)
    assert r["n_regions"] == 2 and r["n_wrapping"] == 2 and r["n_compartments"] == 0
    # a diagonal wrapping chain (direction (1,1), 28 bonds of length 1.01)
    k = 28
    t = np.arange(k) / k
    s = System()
    s.chain(np.c_[t * L + 0.1, t * L + 3.3], closed=True)
    r = detect(*s.arrays(L), L)
    assert r["n_compartments"] == 0 and r["n_enclosed"] == 0 and r["n_wrapping"] >= 1


def test_largest_region_is_exterior_when_nothing_wraps():
    """Walls percolating in x and y (a cross of wrapping chains) leave no wrapping region;
    the largest region is then the exterior."""
    L = 20.0
    s = System()
    s.chain(np.c_[np.arange(20) + 0.3, np.full(20, 5.2)], closed=True)
    s.chain(np.c_[np.full(20, 5.2), np.arange(20) + 0.7], closed=True)
    s.ring(24, (14, 14))
    r = detect(*s.arrays(L), L)
    assert r["n_wrapping"] == 0
    assert r["n_compartments"] == 1
    assert r["compartments"][0]["area"] < 50


def test_composition_inside_vs_outside():
    L = 40.0
    s = System()
    ring = s.ring(48, (20, 20), t=2)
    g = np.array([(x, y) for x in np.arange(16, 24.1, 1.4) for y in np.arange(16, 24.1, 1.4)])
    inside = s.add(g, t=1)                                   # 49 type-1 atoms inside
    dangling = s.chain(np.array([[21.0, 18.0], [22.0, 18.5], [23.0, 18.0]]), t=0)   # chain inside
    out = []
    for x in np.arange(1, 40, 2.0):
        for y in (2.0, 5.0, 35.0, 38.0):
            out.append((x, y))
    outside = s.add(np.array(out), t=0)
    pos, types, bonds = s.arrays(L)
    r = detect(pos, types, bonds, L, K=3)
    assert r["n_compartments"] == 1
    c = r["compartments"][0]
    assert c["boundary_atom_ids"] == ring.tolist()
    assert c["interior_atom_ids"] == sorted(inside.tolist() + dangling.tolist())
    assert c["interior_counts"] == [3, len(inside), 0]
    assert r["exterior_counts"] == [len(outside), 0, 0]
    assert c["composition_test"]["p"] < 1e-10
    assert r["pooled_interior_counts"] == c["interior_counts"]
    # same composition inside and out -> no difference
    s2 = System()
    s2.ring(48, (20, 20), t=2)
    s2.add(g, t=np.arange(len(g)) % 2)
    s2.add(np.array(out), t=np.arange(len(out)) % 2)
    c2 = detect(*s2.arrays(L), L, K=3)["compartments"][0]
    assert c2["composition_test"]["p"] > 0.5


def test_chi2_sf():
    assert chi2_sf(3.841458820694124, 1) == pytest.approx(0.05, rel=1e-6)
    assert chi2_sf(11.070497693516351, 5) == pytest.approx(0.05, rel=1e-6)
    assert chi2_sf(0.0, 3) == 1.0
    assert chi2_sf(200.0, 2) < 1e-40


def test_atoms_as_walls_closes_a_one_bond_gap():
    """Near-closed indicator: the 1σ gap of a ring missing one bond is sealed by the two
    (touching) atom disks."""
    for phase, centre in ORIENTATIONS[:10]:
        s = System()
        s.ring(24, centre, phase, drop=(3,))
        both = detect_both(*s.arrays(30.0), 30.0, spacing=0.25)
        assert both["bonds"]["n_compartments"] == 0
        assert both["bonds+atoms"]["n_compartments"] == 1
        assert both["near_closed"] == 1


# ---------------------------------------------------------------- tracking

def _rect_split_frames():
    L = 40.0
    pts = rect_ring(10, 10, 16, 8)
    s1 = System()
    s1.chain(pts, closed=True)
    s2 = System()
    idx = s2.chain(pts, closed=True)
    # dividing wall at x = 18 from y = 10 to y = 18 (bottom atom index 8, top atom 16+8+8 = 32)
    mid = s2.add(np.c_[np.full(7, 18.0), 11 + np.arange(7)], 0,
                 [(i, i + 1) for i in range(6)])
    s2.edges += [(int(idx[8]), int(mid[0])), (int(mid[-1]), int(idx[32]))]
    assert np.allclose(np.asarray(s2.pos)[idx[32]], (18, 18))
    return L, s1, s2


def test_tracking_moved_ring_is_same_compartment():
    L = 30.0
    frames = []
    for k, shift in enumerate([(0, 0), (0.3, 0.2), (0.6, 0.1), (0.8, 0.5)]):
        s = System()
        s.ring(24, (15 + shift[0], 15 + shift[1]), 0.1 * k)
        frames.append((1000 * k, detect(*s.arrays(L), L)))
    lin = track(frames)
    assert len(lin["tracks"]) == 1
    t = lin["tracks"][0]
    assert t["n_snapshots"] == 4 and t["lifetime"] == 3000 and t["end"] == "censored"
    assert [e for e in lin["events"] if e["type"] in ("split", "merge")] == []


def test_tracking_split_and_merge():
    L, s1, s2 = _rect_split_frames()
    r1 = detect(*s1.arrays(L), L)
    r2 = detect(*s2.arrays(L), L)
    assert r1["n_compartments"] == 1 and r2["n_compartments"] == 2
    lin = track([(0, r1), (100, r2)])
    splits = [e for e in lin["events"] if e["type"] == "split"]
    assert len(splits) == 1 and len(splits[0]["children"]) == 2
    assert lin["tracks"][0]["end"] == "split"
    assert sorted(lin["tracks"][0]["children"]) == [1, 2]
    assert all(t["start"] == "split" and t["parents"] == [0] for t in lin["tracks"][1:])
    # reversed in time: a merge
    lin = track([(0, r2), (100, r1)])
    merges = [e for e in lin["events"] if e["type"] == "merge"]
    assert len(merges) == 1 and len(merges[0]["parents"]) == 2
    assert lin["tracks"][-1]["start"] == "merge"
    # a ring replaced by two separate smaller rings inside its footprint is also a split
    s3 = System()
    s3.chain(rect_ring(10, 10, 7, 7), closed=True)
    s3.chain(rect_ring(18, 10, 7, 7), closed=True)
    lin = track([(0, r1), (100, detect(*s3.arrays(L), L))])
    assert [e["type"] for e in lin["events"]] == ["split"]


def test_tracking_birth_and_death():
    L = 30.0
    s = System()
    s.ring(24, (8, 8))
    t = System()
    t.ring(24, (22, 22))
    lin = track([(0, detect(*s.arrays(L), L)), (10, detect(*t.arrays(L), L))])
    kinds = sorted(e["type"] for e in lin["events"])
    assert kinds == ["birth", "death"]
    assert lin["tracks"][0]["end"] == "death" and lin["tracks"][1]["start"] == "birth"


# ---------------------------------------------------------------- §11.4 read-only

def _h(*arrs):
    return [hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest() for a in arrs]


def test_detector_never_mutates_inputs():
    L, s1, s2 = _rect_split_frames()
    states = []
    for s in (s1, s2):
        pos, types, bonds = s.arrays(L)
        pos[0, 0] = L + 0.25                # out-of-box coordinate: the detector must wrap a copy
        states.append((pos, types, bonds))
    before = [_h(*st) for st in states]
    flags = [[a.flags.writeable for a in st] for st in states]
    res = [detect(*st, L) for st in states]
    both = [detect_both(*st, L) for st in states]
    track([(0, res[0]), (1, res[1])])
    track([(0, both[0]["bonds+atoms"]), (1, both[1]["bonds+atoms"])])
    to_json(both)
    assert [_h(*st) for st in states] == before
    assert [[a.flags.writeable for a in st] for st in states] == flags
    assert states[0][0][0, 0] == L + 0.25


def test_detector_on_simulation_state_is_read_only():
    from conftest import full_state, small_sim
    sim = small_sim(N=500, chem={"seed": 2})
    sim.advance(500)
    before = full_state(sim)
    detect_both(sim.pos, sim.types, sim.bonds, sim.L)
    after = full_state(sim)
    for k in before:
        assert np.array_equal(before[k], after[k]), k


# ---------------------------------------------------------------- performance

def test_performance_n10k():
    rng = np.random.default_rng(1)
    N = 10000
    L = float(np.sqrt(N / 0.4))
    # 2500 random 4-atom chains, bond length 1, random orientation
    base = rng.uniform(0, L, size=(2500, 2))
    ang = rng.uniform(0, 2 * np.pi, size=2500)
    d = np.c_[np.cos(ang), np.sin(ang)]
    pos = (base[:, None, :] + np.arange(4)[None, :, None] * d[:, None, :]).reshape(N, 2) % L
    types = rng.integers(0, 6, N).astype(np.int32)
    bonds = -np.ones((N, 4), dtype=np.int32)
    for c in range(2500):
        a = 4 * c
        for k in range(3):
            bonds[a + k, (bonds[a + k] >= 0).sum()] = a + k + 1
            bonds[a + k + 1, 0] = a + k
    for b in range(N):
        bonds[b, :(bonds[b] >= 0).sum()] = np.sort(bonds[b, :(bonds[b] >= 0).sum()])
    detect(pos, types, bonds, L, atoms_block=True)           # compile
    for ab in (False, True):
        t = time.perf_counter()
        r = detect(pos, types, bonds, L, atoms_block=ab)
        dt = time.perf_counter() - t
        assert dt < 0.5, (ab, dt)
        assert r["n_regions"] >= 1


def test_grid_tiles_torus():
    n, h = grid_size(158.11387634277344)
    assert n * h == pytest.approx(158.11387634277344) and h <= 0.5


def test_bonded_atoms_mode_and_percolation_flag():
    L = 30.0
    s = System()
    s.ring(24, (15, 15), 0.2, drop=(5,))
    s.add(np.array([[3.0, 3.0], [3.9, 3.0], [3.0, 3.9]]), t=1)            # free atoms
    pos, types, bonds = s.arrays(L)
    ra = detect(pos, types, bonds, L, atoms_block="bonded", spacing=0.25)
    assert ra["n_compartments"] == 1 and ra["exterior_percolates"]
    assert ra["exterior_counts"] == [0, 3]                                  # free atoms stay outside, not walls
    assert ra["params"]["atoms_block"] == "bonded"
    # walls percolating in x and y: nothing wraps, flag is False
    s = System()
    s.chain(np.c_[np.arange(20) + 0.3, np.full(20, 5.2)], closed=True)
    s.chain(np.c_[np.full(20, 5.2), np.arange(20) + 0.7], closed=True)
    assert not detect(*s.arrays(20.0), 20.0)["exterior_percolates"]


def test_scanner_engine_run_with_snapshots(tmp_path, capsys):
    """End to end: an engine-format run dir with snapshots (ring, moved ring, split ring)."""
    import json as _json
    import sys as _sys
    import pathlib as _pl
    _sys.path.insert(0, str(_pl.Path(__file__).resolve().parents[1] / "scripts"))
    import scan_compartments as sc

    L, s1, s2 = _rect_split_frames()
    N = len(s2.pos)
    pad = N - len(s1.pos)
    states = []
    for s, shift in ((s1, 0.0), (s1, 0.3), (s2, 0.3)):
        pos, types, bonds = s.arrays(L)
        if len(pos) < N:                    # same atom count in every frame: park spare atoms
            pos = np.vstack([pos, np.c_[np.full(pad, 2.0), 2.0 + np.arange(pad)]])
            types = np.r_[types, np.ones(pad, np.int32)]
            bonds = np.vstack([bonds, -np.ones((pad, 4), np.int32)])
        states.append(((pos + shift) % L, types, bonds))
    run = tmp_path / "run"
    (run / "final_state").mkdir(parents=True)
    (run / "snapshots").mkdir()
    for k, (pos, types, bonds) in enumerate(states):
        pos.astype("<f4").tofile(run / "snapshots" / f"pos_{1000 * k}.f32")
        bonds.astype("<i4").tofile(run / "snapshots" / f"bonds_{1000 * k}.i32")
    pos, types, bonds = states[-1]
    (run / "final_state" / "meta.json").write_text(_json.dumps({"n": N, "l": L, "k": 2, "step": 2000}))
    pos.astype("<f8").tofile(run / "final_state" / "pos.f64")
    types.astype("<i4").tofile(run / "final_state" / "types.i32")
    bonds.astype("<i4").tofile(run / "final_state" / "bonds.i32")
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in run.rglob("*") if p.is_file()}
    _sys.argv = ["scan", str(run)]
    sc.main()
    out = _json.loads((run / "compartments.json").read_text())
    assert out["n_snapshots"] == 3
    assert [f["bonds"]["n_compartments"] for f in out["frames"]] == [1, 1, 2]
    tr = out["tracking"]["bonds"]
    assert tr["tracks"][0]["n_snapshots"] == 2 and tr["tracks"][0]["end"] == "split"
    assert [e["type"] for e in tr["events"]] == ["split"]
    after = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in run.rglob("*")
             if p.is_file() and p.name != "compartments.json"}
    assert after == before                  # run files untouched
    assert "splits 1" in capsys.readouterr().out
