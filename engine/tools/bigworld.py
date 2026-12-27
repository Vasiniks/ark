"""Larger worlds under the frozen v0.6 laws, lit against dark.

  exp-024: chemistry 1007, 9 x 10^4 atoms, 33,000 τ, two seeds   (lab/experiments/exp-024-open-lead/README.md)
  exp-025: four chemistries, 10^6 atoms, 3000 τ                  (lab/experiments/exp-025-larger-worlds/README.md)
  exp-027: new chemistries with a large stock and self-catalysis  (lab/experiments/exp-027-stock-and-feedback/README.md; analysis: exp027.py)

Same route as exp-021/022: 700 τ under the v0.2.3 laws with hot vents, then v0.6. "dark" is the same state and laws with
every source at T = 1. Vent spacing and density are those of the 10^4 worlds; the start lattice is drawn for the whole world.
  $PY engine/tools/bigworld.py selftest
  $PY engine/tools/bigworld.py --exp 024|025 smoke | run [--jobs J] [--chems ...] [--seeds ...] | status | measure | analyze
"""
import argparse
import concurrent.futures as cf
import json
import os
import pathlib
import shutil
import subprocess
import sys

os.environ.setdefault("NUMBA_NUM_THREADS", "2")
import numpy as np

import ark_export as ax
import exp003 as A
import exp021 as P

BIN = pathlib.Path(os.environ.get("ARK_BIN", P.BIN))
SELF_PAIR = {int(c): r[0]["pair"] for c, r in json.loads((P.REPO / "lab/experiments/exp-027-stock-and-feedback/screen.json").read_text())["chemistries"].items()}
SCREEN = tuple(SELF_PAIR)
EXPS = {"024": dict(chems=(1007,), tiles=3, seeds=(21, 22), piece=1000, pieces=33, dir="exp-024-open-lead"),
        "025": dict(chems=(1095, 1007, 1115, 1016), tiles=10, seeds=(31,), piece=500, pieces=6, dir="exp-025-larger-worlds"),
        # exp-027: a = every chemistry of the screen in small worlds, b = the ones chosen from them, nine times larger
        "027a": dict(chems=SCREEN, tiles=1, seeds=(41,), piece=2000, pieces=1, snap=25, arms=("lit", "dark", "nohelp"), dir="exp-027-stock-and-feedback"),
        "027b": dict(chems=SCREEN, tiles=3, seeds=(51,), piece=1000, pieces=3, dir="exp-027-stock-and-feedback")}
# A world runs in pieces of `piece` τ, each from the last one's final state (exact, see smoke), so a stop costs one piece.
ARMS, START, OBS, SNAP = ("lit", "dark"), 700_000, 10_000, 100_000           # steps; 1 τ = 1000 steps
T_HOT, T_LIGHT, R_FAR, LEAST = 3.0, 3.0, 14.3, 8                             # far zone from a vent centre (exp-018 D3); "large" molecule
NEAR = 20.0                                                                  # σ: two molecules this close are neighbours
BANDS = ((160.0, np.inf), (80.0, 160.0), (40.0, 80.0))                       # wavelengths, σ
GRID, REGIONS = 512, 5


class World:
    def __init__(self, exp, chem, arm, seed, tiles=None):
        self.exp, self.chem, self.arm, self.seed = exp, chem, arm, seed
        self.tiles = tiles or EXPS[exp]["tiles"]
        self.N, self.root = 10_000 * self.tiles ** 2, P.RUNS / f"exp-{exp}"
        self.L = ax.f32_box(self.N, A.DENSITY)
        self.snap = 1000 * EXPS.get(exp, {}).get("snap", SNAP // 1000)
        self.name = f"exp-{exp}-c{chem}-{arm}-s{seed}"

    def vents(self, hot):
        k = 2 * self.tiles
        return [{"x": (i + 0.5) / k * self.L, "y": (j + 0.5) / k * self.L, "R": A.R_VENT, "T": hot} for j in range(k) for i in range(k)]

    def config(self, v06):
        lit = self.arm != "dark"
        kw = dict(overrides={"G_x": 10.0, "T_L": T_LIGHT if lit else 1.0}, law_excitation=True, law_kinetic_lock=True,
                  kinetic_lock_arm="F", law_light=True) if v06 else {}
        return ax.make_config(self.N, self.L, self.chem, self.seed, self.vents(T_HOT if lit else 1.0), dt=A.DT, **kw)

    @property
    def early(self):
        return self.root / f"exp-{self.exp}-c{self.chem}-D-s{self.seed}"      # the 700 τ stage, shared by lit and dark

    @property
    def start(self):
        return self.root / "starts" / self.name

    def piece(self, k):
        return self.root / self.name / f"p{k:02d}"

    def state_for(self, k):
        return self.start if k == 0 else self.piece(k - 1) / "final_state"


# ------------------------------------------------------------------------------------------------------------ states
def write_state(d, sim, w, pos, bonds, step, e=None):
    d.mkdir(parents=True, exist_ok=True)
    sim.pos[:], sim.bonds[:], sim.step = pos, bonds, step
    ax.write_bin(d / "pos.f64", sim.pos, "<f8")
    ax.write_bin(d / "types.i32", sim.types, "<i4")
    ax.write_bin(d / "bonds.i32", sim.bonds, "<i4")
    if e is not None:
        ax.write_bin(d / "e.i8", e, "i1")
    m = ax.export_meta(sim, w.chem, sim.cfg.vents, {"density": A.DENSITY, "pre_steps": 0, "has_forces": False, "traj": [],
                                                    "experiment": f"exp-{w.exp}", "condition": w.arm if e is not None else "D"})
    ax.write_meta(d / "meta.json", m)
    return m


def build_lattice(w):
    from ark_oracle.simulation import Simulation
    sim = Simulation(World(w.exp, w.chem, "lit", w.seed, w.tiles).config(False))
    d = w.root / "init" / f"c{w.chem}-s{w.seed}"
    write_state(d, sim, w, ax.to_f32_positions(sim.pos, sim.L), sim.bonds.copy(), 0)
    return d


def build_start(w):
    """v0.6 switched on in the 700 τ state, nothing excited (the route of exp-019/022)."""
    from ark_oracle.simulation import Simulation
    src = w.early / "final_state"
    pos, bonds = np.fromfile(src / "pos.f64", "<f8").reshape(-1, 2), np.fromfile(src / "bonds.i32", "<i4").reshape(-1, 4)
    sim = Simulation(w.config(True))
    assert np.array_equal(sim.types, np.fromfile(src / "types.i32", "<i4")), "atom order"
    m = write_state(w.start, sim, w, pos, bonds, START, np.zeros(w.N, np.int8))
    if w.arm == "nohelp":                                                      # exp-027's control: the storage pair is not catalysed by its own two types
        (a, b), lam = SELF_PAIR[w.chem], np.array(m["lam"])
        assert max(lam[a, a, b], lam[b, a, b]) >= 1.5 and np.array_equal(lam, lam.transpose(0, 2, 1)), "catalysis table"
        for c in (a, b):
            lam[c, a, b] = lam[c, b, a] = 0.0
        m["lam"] = lam.tolist()
        ax.write_meta(w.start / "meta.json", m)
    ph, t = m["physics"], (T_LIGHT, T_HOT) if w.arm != "dark" else (1.0, 1.0)
    assert (m["law_light"], m["law_kinetic_lock"], m["kinetic_lock_arm"], m["law_excitation"]) == (True, True, "F", True)
    assert (ph["G1"], ph["G_x"], ph["T_L"], max(m["class_t"]), m["spec_version"]) == (9, 10, *t, "v0.6")
    return w.start


# -------------------------------------------------------------------------------------------------------------- runs
def engine(w, state, d, steps, extra=(), run_seed=None):
    (w.root / "logs").mkdir(parents=True, exist_ok=True)
    cmd = [*P.AWAKE, str(BIN), "run", "--state", str(state), "--steps", str(steps), "--n-obs", str(min(OBS, steps)), "--run-seed",
           str(run_seed or w.seed), "--run-id", d.name, "--experiment", f"exp-{w.exp}", "--out", str(d.parent), "--no-molecules", *extra]
    with open(w.root / "logs" / f"{d.parent.name}-{d.name}.log", "w") as lf:
        return subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode


def ok(d):
    return (d / "ok.json").exists()


def finish(d, er):
    if not er:
        (d / "ok.json").write_text(json.dumps({"finished": P.now(), "git": P.git(), "engine": P.hashlib.sha256(BIN.read_bytes()).hexdigest()}))
    print(P.now(), d.parent.name, d.name, er or "ok", flush=True)
    return not er


def run_early(w):
    if ok(w.early):
        return True
    rc = engine(w, build_lattice(w), w.early, START)
    er = [f"engine exit {rc}"] if rc else []
    if not er:
        led = A.read_metrics(w.early / "ledger.csv")
        if not all(led[k].all() for k in ("ledger_ok", "atoms_ok", "bonds_ok")) or led["step"][-1] != START:
            er.append("ledger, atoms or bonds")
    return finish(w.early, er)


def run_piece(w, k):
    d = w.piece(k)
    if ok(d):
        return True
    if k == 0 and not (w.start / "meta.json").exists():
        build_start(w)
    shutil.rmtree(d, ignore_errors=True)                                      # a piece that was cut off starts over
    steps = EXPS[w.exp]["piece"] * 1000
    rc = engine(w, w.state_for(k), d, steps, ["--snapshot-every", str(w.snap)])
    return finish(d, [f"engine exit {rc}"] if rc else P.check(d, w.state_for(k), steps))


def pool(f, jobs, n):
    with cf.ThreadPoolExecutor(n) as ex:
        return all(list(ex.map(lambda j: f(*j), jobs)))


def cmd_run(exp, chems, seeds, jobs):
    root = P.RUNS / f"exp-{exp}"
    if not json.loads((root / "smoke.json").read_text())["pass"]:
        raise SystemExit("smoke has not passed")
    print(P.now(), "chems", chems, "seeds", seeds, "git", P.git(), flush=True)
    good = pool(run_early, [(World(exp, c, "lit", s),) for c in chems for s in seeds], jobs)
    for k in range(EXPS[exp]["pieces"]):                                      # every world gets a piece before any gets the next
        good = good and pool(run_piece, [(World(exp, c, a, s), k) for c in chems for s in seeds for a in EXPS[exp].get("arms", ARMS)], jobs)
    print(P.now(), "batch ok" if good else "FAILED", flush=True)
    return good


def cmd_smoke(exp):
    """At full size: 2 τ of the early stage, then lit and dark for 2 τ, one in two halves, checks, speed."""
    c, s = EXPS[exp]["chems"][0], 99
    w = {a: World(exp, c, a, s) for a in ARMS}
    q = {"engine": P.hashlib.sha256(BIN.read_bytes()).hexdigest(), "git": P.git(), "N": w["lit"].N, "vents": len(w["lit"].vents(1.0))}
    t = w["lit"].root / "smoke"
    q["exit"] = [engine(w["lit"], build_lattice(w["lit"]), w["lit"].early, 2000)]
    er = {}
    for a in ARMS:
        build_start(w[a])
        q["exit"].append(engine(w[a], w[a].start, t / a, 2000, ["--snapshot-every", "1000"]))
        er[a] = P.check(t / a, w[a].start, 2000)
    q["exit"] += [engine(w["lit"], w["lit"].start, t / "half1", 1000), engine(w["lit"], t / "half1/final_state", t / "half2", 1000)]
    q["continues_exactly"] = P.sha(t / "lit/final_state") == P.sha(t / "half2/final_state")
    q["errors"], q["steps_per_sec"] = er, {a: json.loads((t / a / "progress.json").read_text())["steps_per_sec"] for a in ARMS}
    q["pass"] = not any(q["exit"]) and not any(er.values()) and q["continues_exactly"]
    (w["lit"].root / "smoke.json").write_text(json.dumps(q, indent=1))
    print(json.dumps(q, indent=1))
    return q["pass"]


def cmd_status(exp, chems, seeds):
    n = EXPS[exp]["pieces"]
    for w in (World(exp, c, a, s) for c in chems for s in seeds for a in EXPS[exp].get("arms", ARMS)):
        done = [k for k in range(n) if ok(w.piece(k))]
        sps = [json.loads((w.piece(k) / "progress.json").read_text())["steps_per_sec"] for k in done[-1:]]
        print(f"{w.name:30s} early {'ok' if ok(w.early) else '-':3s} {len(done)} of {n} pieces  {sps[0] if sps else '-'} steps/s")
    return True


# ------------------------------------------------------------------------------------------------------ measurements
def molecules(pos, b, ty, L):
    """Per molecule: atoms, bonds, kind (graph hash), centre."""
    from ark_oracle import observe as O
    n = len(ty)
    comp = np.arange(n)
    i, k = np.nonzero(b >= 0)
    j = b[i, k]
    while True:                                                                # smallest label spreads through each molecule
        new = comp.copy()
        np.minimum.at(new, i, comp[j])
        new = new[new]
        if np.array_equal(new, comp):
            break
        comp = new
    root, size, h = O.molecule_hashes(ty.astype(np.int64), np.sort(b, 1)[:, ::-1].astype(np.int64), comp.astype(np.int64))
    idx = np.zeros(n, np.int64)
    idx[root] = np.arange(len(root))
    m = idx[comp]
    off = pos - pos[comp]                                                      # nearest image of every atom to the molecule's first one
    off -= L * np.round(off / L)
    cen = pos[root] + np.stack([np.bincount(m, off[:, q], len(root)) for q in (0, 1)], 1) / size[:, None]
    return size, np.bincount(m[i], minlength=len(root)) // 2, h, cen % L, m


def spectrum(pts, L, tiles):
    """Mean power S(k) = |Σ exp(ikx)|² / n in each wavelength band (1 for random points). The vent lattice's own waves are left out."""
    g = np.floor(pts / L * GRID).astype(int) % GRID
    f = np.bincount(g[:, 0] * GRID + g[:, 1], minlength=GRID ** 2).reshape(GRID, GRID).astype(float)
    p = np.abs(np.fft.fft2(f)) ** 2 / max(len(pts), 1)
    q = np.fft.fftfreq(GRID, 1 / GRID)
    r = np.hypot(q[:, None], q[None, :])
    keep = ~((q[:, None] % (2 * tiles) == 0) & (q[None, :] % (2 * tiles) == 0))
    lam = L / np.where(r > 0, r, np.nan)
    return [p[keep & (lam > lo) & (lam <= hi)].mean() if (keep & (lam > lo) & (lam <= hi)).any() else np.nan for lo, hi in BANDS]


def n_waves(L, tiles):
    """Independent waves per band (half the plane)."""
    q = np.arange(-GRID // 2, GRID // 2)
    r = np.hypot(q[:, None], q[None, :])
    keep = ~((q[:, None] % (2 * tiles) == 0) & (q[None, :] % (2 * tiles) == 0))
    lam = L / np.where(r > 0, r, np.nan)
    return np.array([(keep & (lam > lo) & (lam <= hi)).sum() / 2 for lo, hi in BANDS])


def snapshot(d, step, w, ty, pairs):
    import exp019 as X
    pos = np.fromfile(d / f"snapshots/pos_{step}.f32", "<f4").astype(float).reshape(-1, 2)
    b = np.fromfile(d / f"snapshots/bonds_{step}.i32", "<i4").reshape(-1, 4).astype(np.int64)
    L, k = w.L, 2 * w.tiles
    size, nb, h, cen, mol = molecules(pos, b, ty, L)
    v = (cen * k / L) % 1.0 - 0.5                                              # the nearest vent sits in the middle of its square
    far = np.hypot(v[:, 0], v[:, 1]) * L / k >= R_FAR
    big = size >= LEAST

    def same_kind(m):                                                          # chance that two molecules drawn from m are of one kind
        cnt = np.unique(h[m], return_counts=True)[1]
        return float((cnt * (cnt - 1)).sum() / max(m.sum() * (m.sum() - 1), 1))
    i, j = X.edges(b)
    lo, hi = np.minimum(ty[i], ty[j]), np.maximum(ty[i], ty[j])
    st = np.zeros(len(i), bool)
    for x, y in pairs:
        st |= (lo == x) & (hi == y)
    half = pos[j[st]] - pos[i[st]]
    mid = (pos[i[st]] + 0.5 * (half - L * np.round(half / L))) % L
    moved = np.random.default_rng([step, w.seed]).random((len(size), 2)) * L    # the same molecules, each at a random place
    bf = big & far
    hb, cb = h[bf], cen[bf]                                                    # copies: far zone only, so vents cannot sort the kinds
    p, q = X.close_pairs(cb, L, NEAR)
    reg = np.floor(cb[p] / L * REGIONS).astype(int) % REGIONS
    reg = reg[:, 0] * REGIONS + reg[:, 1]
    same = hb[p] == hb[q]
    top = np.unique(hb[p[same]], return_counts=True) if same.any() else (np.zeros(1), np.zeros(1))
    return {"t": (step - START) / 1000, "size": (nb * size)[far].sum() / nb[far].sum(), "kinds": len(np.unique(h)), "large": int(big.sum()),
            "repeats": same_kind(big), "repeats_far": same_kind(bf), "largest": int(size.max()), "stored": int(st.sum()), "bonds": len(i),
            "near_all": np.bincount(reg, minlength=REGIONS ** 2).tolist(), "near_same": np.bincount(reg[same], minlength=REGIONS ** 2).tolist(),
            "top_local": int(top[1].max()), "s_large": spectrum(cen[big], L, w.tiles), "s_large_null": spectrum(moved[big], L, w.tiles),
            "s_stored": spectrum(mid, L, w.tiles), "s_stored_null": spectrum((mid + moved[mol[i[st]]]) % L, L, w.tiles)}


def storage_pairs(chem):
    import exp014 as W
    return [tuple(int(x) for x in p) for p in W.ci_full(chem)["pairs"]]


def measure(job):
    exp, chem, arm, seed, k, steps = job
    w = World(exp, chem, arm, seed)
    d = w.piece(k)
    ty, pairs = np.fromfile(d / "final_state/types.i32", "<i4"), storage_pairs(chem)
    return job, [snapshot(d, s, w, ty, pairs) for s in steps]


def cmd_measure(exp, chems, seeds, jobs):
    """Every snapshot of every finished piece, one series file each."""
    out, todo = P.RUNS / f"exp-{exp}/series", []
    out.mkdir(exist_ok=True)
    for c in chems:
        for a in ARMS:
            for s in seeds:
                w, n = World(exp, c, a, s), EXPS[exp]["piece"] * 1000
                for k in range(EXPS[exp]["pieces"]):
                    if ok(w.piece(k)) and not (out / f"{w.name}-p{k:02d}.json").exists():
                        todo.append((exp, c, a, s, k, tuple(range(START + k * n + SNAP, START + (k + 1) * n + 1, SNAP))))
    with cf.ProcessPoolExecutor(jobs) as ex:
        for (e, c, a, s, k, _), rows in ex.map(measure, todo):
            (out / f"{World(e, c, a, s).name}-p{k:02d}.json").write_text(json.dumps(rows, default=float))
    print(P.now(), "measured", len(todo), "pieces")
    return True


def series(w, pieces):
    """The snapshots of these pieces in order; stops if any is missing."""
    rows = [r for k in pieces for r in json.loads((w.root / "series" / f"{w.name}-p{k:02d}.json").read_text())]
    tau, step = EXPS[w.exp]["piece"], SNAP // 1000
    assert [r["t"] for r in rows] == list(range(pieces[0] * tau + step, (pieces[-1] + 1) * tau + 1, step)), "snapshots missing"
    return rows


# ---------------------------------------------------------------------------------------------------------- exp-024
SEGMENTS = (range(3), range(3, 13), range(13, 23), range(23, 33))             # pieces of 1000 τ: before exp-021's span, then its p1, p2, p3
GROW, AHEAD, Z_MIN = P.GROW, P.AHEAD, P.Z_MIN                                 # exp-021's bar, unchanged


def growth(p2, p3):
    """Last segment against the one before: ratio - 1 and z from ten blocks of 1000 τ each (exp-021's rule)."""
    import exp013 as M
    a, b = (M.ar1_sample(np.array(q).reshape(10, -1).mean(1)) for q in (p2, p3))
    se = float(np.hypot(a["se"], b["se"]))
    return {"p2": a["mean"], "p3": b["mean"], "growth": b["mean"] / a["mean"] - 1, "z": (b["mean"] - a["mean"]) / se,
            "least_that_could_pass": max(GROW, Z_MIN * se / a["mean"])}


def row_024(g):
    """g[seed][arm] -> outcome row 2..5 of the README."""
    lit = [g[s]["lit"]["growth"] >= GROW and g[s]["lit"]["z"] >= Z_MIN for s in g]
    ahead = min(g[s]["lit"]["growth"] for s in g) >= max(g[s]["dark"]["growth"] for s in g) + AHEAD
    if all(lit):
        return 2 if ahead else 3
    if any(lit):
        return 4
    return 5


def analyze_024(chems, seeds):
    res = {"created": P.now(), "git": P.git(), "worlds": {}}
    g = {}
    for s in seeds:
        g[s] = {}
        for a in ARMS:
            w = World("024", 1007, a, s)
            seg = [series(w, k) for k in SEGMENTS]
            col = lambda n, k: [r[n] for r in seg[k]]
            g[s][a] = growth(col("size", 2), col("size", 3))
            res["worlds"][f"{a}-s{s}"] = {n: [float(np.mean(col(n, k))) for k in range(4)] for n in
                                          ("size", "kinds", "large", "repeats", "largest", "stored", "bonds")}
            res["worlds"][f"{a}-s{s}"]["size_growth"] = g[s][a]
            print(f"{a:4s} s{s}  size {np.round(res['worlds'][f'{a}-s{s}']['size'], 1)}  growth {g[s][a]['growth']:+.1%} z {g[s][a]['z']:.1f}"
                  f"  could pass from {g[s][a]['least_that_could_pass']:.1%}  largest {np.round(res['worlds'][f'{a}-s{s}']['largest'])}")
    res["row"] = row_024(g)
    print("row", res["row"])
    return res


# ---------------------------------------------------------------------------------------------------------- exp-025
RATIO, LIT_WAVE, Z_WAVE, Z_COPY, MIN_SAME = 1.5, 1.2, 3.5, 5.0, 30
WINDOW = 1500                                                                  # τ: the last half of 3000


def compare_waves(lit, dark, waves, name):
    """Power per band over that of the same molecules at random places (so larger molecules alone do not count), lit over dark;
    z from the number of independent waves, all snapshots of a world counted as one."""
    l, d = (np.mean([r[name] for r in q], 0) / np.mean([r[name + "_null"] for r in q], 0) for q in (lit, dark))
    z = np.log(l / d) / np.sqrt(2 / waves)
    return [{"wavelengths": f"{lo:g}-{hi:g}", "lit": float(l[i]), "dark": float(d[i]), "ratio": float(l[i] / d[i]), "z": float(z[i]),
             "pass": bool(l[i] >= LIT_WAVE and l[i] / d[i] >= RATIO and z[i] >= Z_WAVE)} for i, (lo, hi) in enumerate(BANDS)]


def compare_copies(lit, dark):
    """Same-kind neighbours among large molecules, over the number expected if kinds were dealt out at random; lit over dark.
    z from leaving out each of the 25 regions in turn."""
    def excess(rows, skip=None):
        keep = np.arange(REGIONS ** 2) != skip
        same = sum(np.array(r["near_same"])[keep].sum() for r in rows)
        want = sum(np.array(r["near_all"])[keep].sum() * r["repeats_far"] for r in rows)
        return same / want if want else np.nan
    a, b = excess(lit), excess(dark)
    jk = np.array([np.log(excess(lit, q) / excess(dark, q)) for q in range(REGIONS ** 2)])
    se = float(np.sqrt((len(jk) - 1) * jk.var()))
    n = float(np.mean([sum(r["near_same"]) for r in lit]))
    z = float(np.log(a / b) / se) if se else 0.0
    return {"lit": float(a), "dark": float(b), "ratio": float(a / b), "z": z, "same_pairs_per_snapshot": n,
            "pass": bool(a >= 2 and a / b >= 2 and z >= Z_COPY and n >= MIN_SAME)}


def row_025(tests):
    """Outcome row 2..4 of the README (first match), and what passed where."""
    copies = [k for k, t in tests.items() if t["copies"]["pass"]]
    waves = [(k, f, q["wavelengths"]) for k, t in tests.items() for f in ("s_large", "s_stored") for q in t[f] if q["pass"]]
    return 2 if copies else 3 if waves else 4, {"copies": copies, "patterns": waves}


def analyze_025(chems, seeds):
    res = {"created": P.now(), "git": P.git(), "worlds": {}, "tests": {}}
    waves = n_waves(World("025", chems[0], "lit", seeds[0]).L, EXPS["025"]["tiles"])
    for c in chems:
        for s in seeds:
            S = {a: [r for r in series(World("025", c, a, s), range(EXPS["025"]["pieces"])) if r["t"] > WINDOW] for a in ARMS}
            for a in ARMS:
                res["worlds"][f"{c}-{a}-s{s}"] = {n: float(np.mean([r[n] for r in S[a]])) for n in
                                                  ("size", "kinds", "large", "repeats", "largest", "stored", "bonds", "top_local")}
            t = {f: compare_waves(S["lit"], S["dark"], waves, f) for f in ("s_large", "s_stored")}
            t["copies"] = compare_copies(S["lit"], S["dark"])
            res["tests"][f"{c}-s{s}"] = t
            print(c, "seed", s, {a: {k: round(v, 5) for k, v in res["worlds"][f"{c}-{a}-s{s}"].items()} for a in ARMS})
            print("   copies near each other:", {k: round(v, 2) for k, v in t["copies"].items()})
            for f in ("s_large", "s_stored"):
                print("  ", f, " | ".join(f"{q['wavelengths']}: {q['ratio']:.2f} (z {q['z']:.1f}){' PASS' if q['pass'] else ''}" for q in t[f]))
    res["row"], res["hits"] = row_025(res["tests"])
    print("row", res["row"], res["hits"])
    return res


def cmd_analyze(exp, chems, seeds):
    res = {"024": analyze_024, "025": analyze_025}[exp](chems, seeds)
    (P.REPO / "lab/experiments" / EXPS[exp]["dir"] / "result.json").write_text(json.dumps(res, indent=1, default=float))
    return True


# ---------------------------------------------------------------------------------------------------------- self-test
def cmd_selftest():
    """Start states and measures against the old code, and the rules against made-up data."""
    import exp023 as Y
    import swap_null as Q
    out = {}
    # 1. the start states equal those of exp-022's builder (exp-023's smoke made them here), field by field
    c, s = 1001, 99
    src = Y.d_dir(c, s) / "final_state"
    for a in ARMS:
        w = World("selftest", c, a, s, tiles=1)
        w.early.mkdir(parents=True, exist_ok=True)
        if not (w.early / "final_state").exists():
            shutil.copytree(src, w.early / "final_state")
        m, old = P.meta(build_start(w)), P.meta(Y.B.start_dir(c, a, s))
        skip = {"experiment", "condition", "source_state", "source_export", "track", "observables", "chemistry_cfg", "density", "pre_steps", "has_forces", "traj"}
        diff = [k for k in set(m) | set(old) if k not in skip | {"physics", "physics_overrides"} and m.get(k) != old.get(k)]
        diff += [f"physics.{k}" for k in old["physics"] if m["physics"].get(k) != old["physics"][k]]
        diff += [f for f in ("pos.f64", "bonds.i32", "types.i32", "e.i8") if (w.start / f).read_bytes() != (Y.B.start_dir(c, a, s) / f).read_bytes()]
        # the old route keeps the tables of the 700 τ export (they can differ in the last digit of a 64-bit number) and writes p_att out;
        # what counts is that the engine, which works in 32 bits, runs both states identically
        close = all(np.array_equal(np.float32(m[k]), np.float32(old[k])) for k in ("eps", "b", "lam"))
        engine(w, w.start, w.root / f"run-{a}", 25_000)
        diff = [k for k in diff if k not in (("eps", "b", "lam") if close else ()) and k != "physics.p_att"]
        if P.sha(w.root / f"run-{a}/final_state") != P.sha(Y.ROOT / Y.B.rid(c, a, s) / "final_state"):
            diff.append("25 τ from here differs from exp-023's run")
        out[f"start state {a}"] = diff or "same, and 25 τ from it gives the same bits"
    # 2. molecule size, kinds, large and repeats against exp-021/022's code, on real snapshots
    d = Y.ROOT / Y.B.rid(c, "lit", s)
    ctx, w = Q.X.Z.RunCtx(d), World("selftest", c, "lit", s, tiles=1)
    worst = 0.0
    steps = sorted(int(f.stem[4:]) for f in (d / "snapshots").glob("pos_*.f32"))
    for step in {steps[0], steps[-1]}:
        p, b = ctx.load(step)
        r = snapshot(d, step, w, ctx.types, storage_pairs(c))
        size, h = P.molecules(p, b, ctx.types)
        old = (Q.o2(p, b, ctx), len(np.unique(h)), (size >= 8).sum(), P.repeats(size, h), size.max())
        worst = max(worst, *(abs(x / y - 1) for x, y in zip((r["size"], r["kinds"], r["large"], r["repeats"], r["largest"]), old)))
    out["measures, largest relative difference"] = worst
    # 3. made-up worlds: molecules of 1-30 stored bonds, a few σ wide. Random ones pass nothing, also when the lit ones are three times larger;
    #    a planted wave and planted copies are found
    rng, L = np.random.default_rng(5), 1581.0
    waves = n_waves(L, 10)

    def made_up(big, wave=0.0, n=20_000):
        def one():
            c = rng.random((4 * n, 2)) * L
            c = c[rng.random(4 * n) < 0.5 * (1 + wave * np.sin(2 * np.pi * 6 * c[:, 0] / L))][:n]
            k = np.repeat(np.arange(n), rng.integers(1, 10 * big, n))
            off = rng.normal(0, 2.0 * big ** 0.5, (len(k), 2))
            new = rng.random((n, 2)) * L
            return {"s_stored": spectrum((c[k] + off) % L, L, 10), "s_stored_null": spectrum((new[k] + off) % L, L, 10)}
        return [one() for _ in range(2)]
    hits = lambda a, b: [q["pass"] for q in compare_waves(a, b, waves, "s_stored")]
    out["false waves in 20 random pairs"] = sum(any(hits(made_up(1), made_up(1))) for _ in range(20))
    out["false waves in 20 random pairs, lit molecules 3 times larger"] = sum(any(hits(made_up(3), made_up(1))) for _ in range(20))
    out["planted wave (264 σ) found, per band"] = hits(made_up(1, 0.35), made_up(1))
    base = lambda same: [{"near_same": rng.poisson(same, 25), "near_all": rng.poisson(4000, 25), "repeats_far": 4e-4} for _ in range(15)]
    out["false copies in 40"] = sum(compare_copies(base(1.6), base(1.6))["pass"] for _ in range(40))
    out["planted copies (4 times) found"] = compare_copies(base(6.4), base(1.6))["pass"]
    # 4. every outcome row can be reached, and the first match wins
    t = lambda copy, wave: {"copies": {"pass": copy}, "s_large": [{"pass": False, "wavelengths": "a"}], "s_stored": [{"pass": wave, "wavelengths": "a"}]}
    g = lambda *q: {s: {"lit": {"growth": l, "z": z}, "dark": {"growth": d, "z": 0}} for s, (l, z, d) in enumerate(q)}
    rows = [row_025({"a": t(*q), "b": t(False, True)})[0] for q in ((True, True), (True, False), (False, True))] + [row_025({"a": t(False, False)})[0]]
    rows += [row_024(g(*q)) for q in (((.2, 5, 0), (.1, 4, 0)), ((.2, 5, .1), (.1, 4, 0)), ((.2, 5, 0), (.1, 2, 0)), ((.04, 9, 0), (.1, 2, 0)))]
    out["outcome rows"] = rows
    assert rows == [2, 2, 3, 4, 2, 3, 4, 5], rows
    print(json.dumps(out, indent=1, default=float))
    return all(isinstance(v, str) for k, v in out.items() if k.startswith("start")) and worst < 1e-6


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("selftest", "smoke", "run", "status", "measure", "analyze"))
    ap.add_argument("--exp", choices=tuple(EXPS))
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--chems")
    ap.add_argument("--seeds")
    a = ap.parse_args()
    e = EXPS.get(a.exp, {})
    ints = lambda q, dflt: tuple(int(x) for x in q.split(",")) if q else dflt
    ch, sd = ints(a.chems, e.get("chems")), ints(a.seeds, e.get("seeds"))
    good = {"selftest": cmd_selftest, "smoke": lambda: cmd_smoke(a.exp), "run": lambda: cmd_run(a.exp, ch, sd, a.jobs),
            "status": lambda: cmd_status(a.exp, ch, sd), "measure": lambda: cmd_measure(a.exp, ch, sd, a.jobs),
            "analyze": lambda: cmd_analyze(a.exp, ch, sd)}[a.cmd]()
    sys.exit(0 if good else 1)
