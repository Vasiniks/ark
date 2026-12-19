"""exp-006 "Do persistent rings need only a strong-bond / weak-contact regime?" — runs and analysis
as preregistered in lab/experiments/exp-006-strong-bond-rings/README.md (choices in Deviations D1).

    python scripts/exp006.py run [--workers 8] [--quick]   # 96 oracle runs, 1 numba thread each, resumable
    python scripts/exp006.py status [--quick]
    python scripts/exp006.py analyze [--workers 8] [--quick]   # result.json + media/

Setup: chemistry seeds 1001–1024 (§3.5 prior draws, as exp-003) × (s_B, s_ε) ∈ {1, 2} × {1, 0}
(RunConfig.scale_B / scale_eps multiply every drawn B_ab / ε_ab; Track A′, labelled). N = 2000,
density 0.4, no vents (uniform T = 1), Δt = 0.001, 3×10⁵ steps (300 τ), run seed 1, snapshots
every 1 τ from 150 τ to 300 τ (151), metrics + ledger every 1 τ, checkpoints every 50 τ.
Run ids exp-006-c<seed>-B<s_B>-e<s_ε>.

Analysis per run (read-only on the snapshot files; sha256 checks around every tracker and
detector call):
  rings: ark_oracle.rings.find_rings (chordless MCB cycles ≥ 18, wrapping excluded) per snapshot;
    track_rings (identity = exact bond set; lifetime = consecutive snapshots × 1 τ; censored at
    the window ends). Ring-persistent chemistry (per condition): some ring track ≥ 50 τ.
  compartments (secondary): ADR-0016 detector (bond walls, 0.25σ, 8-connected, ≥ 20σ²), Jaccard
    ≥ 0.3 tracking, lifetime = n_snapshots × 1 τ.
  bonded-atom fraction and molecule sizes: means over the window snapshots.
H1: ring-persistent at (2, 0) ≥ 6/24. H2: ring-persistent at (1, 1) ≤ 1/24. H3: counts at (2, 1)
and (1, 0) (exploratory). Intervals: Wilson score 95%.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import sys
import time
import traceback

HERE = pathlib.Path(__file__).resolve().parent
ORACLE = HERE.parent
REPO = ORACLE.parent
sys.path.insert(0, str(ORACLE))
sys.path.insert(0, str(HERE))

EXP_DIR = REPO / "lab" / "experiments" / "exp-006-strong-bond-rings"
RUNS = REPO / "runs"
DT = 0.001
SEEDS = tuple(range(1001, 1025))
CONDS = ((1.0, 1.0), (2.0, 1.0), (1.0, 0.0), (2.0, 0.0))     # (s_B, s_ε)
PERSIST_TAU = 50.0
MIN_LEN = 18


def cond_name(c):
    return f"B{c[0]:g}-e{c[1]:g}"


class Plan:
    def __init__(self, quick=False):
        self.quick = quick
        self.N = 2000
        self.steps = 12_000 if quick else 300_000
        self.snap = 1000
        self.snap_start = self.steps // 2
        self.prefix = "exp-006-quick" if quick else "exp-006"
        self.seeds = SEEDS[:2] if quick else SEEDS

    def run_id(self, seed, c):
        return f"{self.prefix}-c{seed}-{cond_name(c)}"

    def runs(self):
        return [{"id": self.run_id(s, c), "seed": s, "cond": c} for s in self.seeds for c in CONDS]


def cfg_for(plan: Plan, r):
    from ark_oracle.config import RunConfig
    return RunConfig(run_id=r["id"], experiment="exp-006" + ("-quick" if plan.quick else ""), N=plan.N, density=0.4,
                     steps=plan.steps, run_seed=1, chemistry={"seed": r["seed"]}, vents=[], dt=DT, integrator="lm",
                     n_obs=1000, n_check=1000, snapshot_every=plan.snap, snapshot_start=plan.snap_start,
                     checkpoint_every=50_000, threads=1, scale_B=r["cond"][0], scale_eps=r["cond"][1],
                     notes="[Track A′, labelled prior-edge scan] exp-006: random chemistry with globally scaled "
                           f"energies s_B = {r['cond'][0]:g}, s_eps = {r['cond'][1]:g}")


def run_done(rdir, steps):
    p = rdir / "progress.json"
    if not p.exists() or not (rdir / "final_state.npz").exists():
        return False
    d = json.loads(p.read_text())
    return d.get("status") == "done" and int(d.get("step", 0)) >= steps


def worker(args):
    plan, r = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    from ark_oracle.run import execute
    t0 = time.time()
    try:
        execute(cfg_for(plan, r), RUNS, quiet=True)
        return r["id"], "done", time.time() - t0
    except Exception as e:  # noqa: BLE001
        return r["id"], f"failed: {type(e).__name__}: {e}", time.time() - t0


def cmd_run(plan: Plan, workers: int):
    import multiprocessing as mp
    todo = [r for r in plan.runs() if not run_done(RUNS / r["id"], plan.steps)]
    print(f"{len(todo)} runs to do, {workers} workers", flush=True)
    with mp.get_context("spawn").Pool(workers) as pool:
        for rid, st, el in pool.imap_unordered(worker, [(plan, r) for r in todo]):
            print(time.strftime("%H:%M:%S"), rid, st, f"{el:.0f}s", flush=True)


def cmd_status(plan: Plan):
    n = {"done": 0, "running": 0, "failed": 0, "missing": 0}
    for r in plan.runs():
        p = RUNS / r["id"] / "progress.json"
        if not p.exists():
            n["missing"] += 1
            continue
        d = json.loads(p.read_text())
        st = d.get("status")
        n[st if st in n else "running"] += 1
        if st == "running":
            print(r["id"], d["step"], "/", d["total_steps"], d.get("steps_per_sec"))
        if st == "failed":
            print(r["id"], "FAILED", d.get("error"))
    print(n)


# ------------------------------------------------------------------ analysis

def _sha(*arrs):
    import hashlib
    import numpy as np
    h = hashlib.sha256()
    for a in arrs:
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def analyze_run(args):
    rid, steps = args
    os.environ["NUMBA_NUM_THREADS"] = "1"
    import csv
    import hashlib
    import numpy as np
    from scan_compartments import load_run
    from ark_oracle.compartments import detect, track
    from ark_oracle.observe import components
    from ark_oracle.rings import find_rings, track_rings
    rdir = RUNS / rid
    try:
        files = sorted(p for p in (rdir / "snapshots").glob("*") if p.is_file())
        fh0 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        info, frames = load_run(rdir)
        frames = [f for f in frames if f[1].startswith("snapshots/")]
        L, K, types = info["L"], info["K"], info["types"]
        ro_fail = []
        ring_frames, comp_frames = [], []
        per_snap = []
        for step, src, pos, bonds in frames:
            h0 = _sha(pos, types, bonds)
            rr = find_rings(pos, bonds, L, min_len=MIN_LEN)
            cr = detect(pos, types, bonds, L, spacing=0.25, K=K, molecules=False)
            if _sha(pos, types, bonds) != h0:
                ro_fail.append(step)
            ring_frames.append((step, rr))
            comp_frames.append((step, {"compartments": cr["compartments"],
                                       "_comp_grid": cr["_comp_grid"] if cr["n_compartments"] else None}))
            comp = np.asarray(components(bonds))
            sizes = np.bincount(comp)
            sizes = sizes[sizes > 0]
            deg = (bonds >= 0).sum(1)
            per_snap.append({"step": step, "n_rings": len(rr["rings"]), "ring_lengths": [r["length"] for r in rr["rings"]],
                             "n_wrapping": rr["n_wrapping"], "n_chorded": rr["n_chorded"], "cyclomatic": rr["cyclomatic"],
                             "n_compartments": cr["n_compartments"], "bonded_fraction": float((deg > 0).mean()),
                             "n_bonds": int(deg.sum() // 2), "n_molecules_ge2": int((sizes >= 2).sum()),
                             "largest_molecule": int(sizes.max()),
                             "mean_molecule_size_ge2": float(sizes[sizes >= 2].mean()) if (sizes >= 2).any() else 0.0})
            for c in cr["compartments"]:
                pass
        fh1 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        if fh1 != fh0:
            ro_fail.append("snapshot files changed")
        rtr = track_rings(ring_frames, 1.0)
        # how each ring track ended: a bond of the ring broke, or all its bonds are still present at
        # the next snapshot (the minimum cycle basis chose another cycle: tracker limit, see rings.py)
        from ark_oracle.rings import edge_list
        nxt_edges = {}
        for k in range(len(frames) - 1):
            nxt_edges[frames[k][0]] = {(int(a), int(b)) for a, b in edge_list(frames[k + 1][3])}
        for t in rtr:
            if t["censored_end"]:
                t["end"] = "censored"
            else:
                t["end"] = "bonds_intact_basis_changed" if t["edges"] <= nxt_edges[t["last_step"]] else "bond_broken"
        ctr = track(comp_frames)["tracks"]
        for t in ctr:
            t["lifetime_tau"] = t["n_snapshots"] * 1.0
        rows = list(csv.DictReader(open(rdir / "ledger.csv")))
        bad = [r["step"] for r in rows if not (r["ledger_ok"] == "1" and r["atoms_ok"] == "1" and r["bonds_ok"] == "1")]
        m = list(csv.DictReader(open(rdir / "metrics.csv")))
        ring_tracks = [{"length": t["length"], "first_step": t["first_step"], "last_step": t["last_step"],
                        "n_snapshots": t["n_snapshots"], "lifetime_tau": t["lifetime"],
                        "censored_start": t["censored_start"], "censored_end": t["censored_end"], "end": t["end"],
                        "n_inside_mean": float(np.mean(t["n_inside"])), "area_mean": float(np.mean(t["area"])),
                        "atoms": [int(a) for a in t["atoms"]]} for t in rtr]
        def mean(k):
            return float(np.mean([s[k] for s in per_snap])) if per_snap else None
        return {
            "id": rid, "ok": True, "snapshots": len(frames), "read_only_failures": ro_fail,
            "ledger_checks": len(rows), "ledger_violations": len(bad), "complete": run_done(rdir, steps),
            "R_final": float(m[-1]["R_integrator"]), "events": {k: int(m[-1][k]) for k in ("form_events", "break_events", "swap_events")},
            "ring_tracks": ring_tracks,
            "ring_snapshots": int(sum(s["n_rings"] for s in per_snap)),
            "ring_lengths_all": [x for s in per_snap for x in s["ring_lengths"]],
            "n_wrapping_total": int(sum(s["n_wrapping"] for s in per_snap)),
            "n_chorded_total": int(sum(s["n_chorded"] for s in per_snap)),
            "cyclomatic_mean": mean("cyclomatic"),
            "longest_ring_tau": max((t["lifetime_tau"] for t in ring_tracks), default=0.0),
            "ring_persistent": any(t["lifetime_tau"] >= PERSIST_TAU for t in ring_tracks),
            "comp_tracks": [{"n_snapshots": t["n_snapshots"], "lifetime_tau": t["lifetime_tau"], "censored": t["censored"],
                             "area_median": float(np.median(t["areas"]))} for t in ctr],
            "longest_comp_tau": max((t["lifetime_tau"] for t in ctr), default=0.0),
            "comp_persistent": any(t["lifetime_tau"] >= PERSIST_TAU for t in ctr),
            "compartment_snapshots": int(sum(s["n_compartments"] for s in per_snap)),
            "bonded_fraction_mean": mean("bonded_fraction"), "n_bonds_mean": mean("n_bonds"),
            "n_molecules_ge2_mean": mean("n_molecules_ge2"), "largest_molecule_mean": mean("largest_molecule"),
            "largest_molecule_max": int(max((s["largest_molecule"] for s in per_snap), default=0)),
            "mean_molecule_size_ge2": mean("mean_molecule_size_ge2"),
        }
    except Exception as e:  # noqa: BLE001
        return {"id": rid, "ok": False, "error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc()[-2000:]}


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return [None, None]
    if k == 0:
        return [0.0, z * z / (n + z * z)]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [max(0.0, c - h), min(1.0, c + h)]


def render_ring(plan, run, track, out_png, label):
    """Zoom on a ring at the middle of its track: atoms by type, bonds grey, ring bonds red."""
    import numpy as np
    from PIL import ImageDraw
    from exp004 import _render_zoom
    from scan_compartments import load_run
    rdir = RUNS / run
    mid = track["first_step"] + ((track["last_step"] - track["first_step"]) // 2000) * 1000
    info, frames = load_run(rdir)
    step, src, pos, bonds = next(f for f in frames if f[0] == mid and f[1].startswith("snapshots/"))
    L = info["L"]
    atoms = track["atoms"]
    p0 = pos[atoms[0]]
    poly = [np.zeros(2)]
    for a, b in zip(atoms, atoms[1:]):
        d = pos[b] - pos[a]
        d -= L * np.rint(d / L)
        poly.append(poly[-1] + d)
    poly = np.array(poly) + p0
    centre = poly.mean(0) % L
    span = float(np.ptp(poly, axis=0).max())
    W = max(20.0, span + 8.0)
    img = _render_zoom(pos, info["types"], bonds, L, centre, W, [], 1, size=640, label=label + f"  t = {step * DT:.0f} tau")
    d = ImageDraw.Draw(img, "RGBA")
    s = 640 / W
    rel0 = ((poly[0] - centre + L / 2) % L) - L / 2 + W / 2
    pts = [(rel0 + (q - poly[0])) * s for q in poly]
    pts.append(pts[0])
    d.line([tuple(p) for p in pts], fill=(213, 0, 0, 220), width=max(2, int(0.18 * s)))
    img.save(out_png)
    return {"run": run, "step": int(step), "length": track["length"], "lifetime_tau": track["lifetime_tau"]}


def plots(plan, by, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    names = [cond_name(c) for c in CONDS]
    labels = [f"s_B={c[0]:g}, s_eps={c[1]:g}" for c in CONDS]
    n = len(plan.seeds)
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
    k = [sum(r["ring_persistent"] for r in by[c]) for c in names]
    kc = [sum(r["comp_persistent"] for r in by[c]) for c in names]
    ci = [wilson(x, n) for x in k]
    x = np.arange(4)
    ax[0].bar(x - 0.2, k, 0.4, color="#0072B2", label="rings ≥ 18, track ≥ 50 τ")
    ax[0].bar(x + 0.2, kc, 0.4, color="#E69F00", label="ADR-0016 compartment ≥ 50 τ")
    ax[0].errorbar(x - 0.2, k, yerr=[[max(0.0, k[i] - ci[i][0] * n) for i in range(4)], [max(0.0, ci[i][1] * n - k[i]) for i in range(4)]],
                   fmt="none", ecolor="k", capsize=3, lw=1)
    ax[0].set_xticks(x, labels, fontsize=7)
    ax[0].set_ylabel(f"chemistries (of {n})")
    ax[0].set_title("persistent chemistries (Wilson 95%)")
    ax[0].legend(frameon=False, fontsize=7)
    for c, lab, col in zip(names, labels, ("#999999", "#0072B2", "#009E73", "#D55E00")):
        lt = sorted((t["lifetime_tau"] for r in by[c] for t in r["ring_tracks"]), reverse=True)
        if lt:
            ax[1].step(lt, np.arange(1, len(lt) + 1), where="post", color=col, label=lab)
        ln = [x for r in by[c] for x in r["ring_lengths_all"]]
        if ln:
            ax[2].hist(ln, bins=np.arange(18, max(ln) + 3) - 0.5, histtype="step", color=col, label=lab)
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].axvline(PERSIST_TAU, color="k", lw=0.6, ls="--")
    ax[1].set_xlabel("ring track lifetime (τ, window 151 τ)")
    ax[1].set_ylabel("tracks with lifetime ≥ x")
    ax[1].set_title("ring lifetimes (all chemistries)")
    ax[1].legend(frameon=False, fontsize=7)
    ax[2].set_xlabel("ring length (atoms)")
    ax[2].set_ylabel("ring-snapshots")
    ax[2].set_yscale("log")
    ax[2].set_title("ring lengths (≥ 18)")
    fig.tight_layout()
    fig.savefig(out / "summary.png", dpi=110)
    plt.close(fig)


def cmd_analyze(plan: Plan, workers: int):
    import multiprocessing as mp
    import numpy as np
    from ark_oracle.config import SPEC_VERSION
    runs = plan.runs()
    missing = [r["id"] for r in runs if not run_done(RUNS / r["id"], plan.steps)]
    if missing:
        raise SystemExit(f"runs not finished: {missing[:5]} ... ({len(missing)})")
    out = EXP_DIR if not plan.quick else RUNS / "exp-006-quick-analysis"
    media = out / "media"
    media.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with mp.get_context("spawn").Pool(workers) as pool:
        res = pool.map(analyze_run, [(r["id"], plan.steps) for r in runs])
    print(f"analysed {len(res)} runs in {time.time() - t0:.0f}s", flush=True)
    bad = [x for x in res if not x["ok"]]
    if bad:
        for b in bad:
            print(b["id"], b["error"], b["trace"])
        raise SystemExit("analysis failed")
    R = {x["id"]: x for x in res}
    by = {cond_name(c): [R[plan.run_id(s, c)] for s in plan.seeds] for c in CONDS}
    n = len(plan.seeds)
    conds = {}
    for c in CONDS:
        cn = cond_name(c)
        rs = by[cn]
        k = sum(r["ring_persistent"] for r in rs)
        kc = sum(r["comp_persistent"] for r in rs)
        tracks = [t for r in rs for t in r["ring_tracks"]]
        pers = [t for t in tracks if t["lifetime_tau"] >= PERSIST_TAU]
        lens = [x for r in rs for x in r["ring_lengths_all"]]
        conds[cn] = {
            "s_B": c[0], "s_eps": c[1],
            "ring_persistent_chemistries": k, "of": n, "fraction": k / n, "wilson95": wilson(k, n),
            "ring_persistent_seeds": [s for s, r in zip(plan.seeds, rs) if r["ring_persistent"]],
            "chemistries_with_any_ring_ge18": int(sum(r["ring_snapshots"] > 0 for r in rs)),
            "ring_tracks": len(tracks), "ring_tracks_ge50tau": len(pers),
            "ring_tracks_censored_end": int(sum(t["censored_end"] for t in tracks)),
            "ring_lifetime_quantiles_tau": (np.percentile([t["lifetime_tau"] for t in tracks], [50, 90, 99, 100]).tolist()
                                            if tracks else None),
            "ring_lengths": {"n_ring_snapshots": len(lens), "median": float(np.median(lens)) if lens else None,
                             "max": int(max(lens)) if lens else None,
                             "histogram": {str(v): int(lens.count(v)) for v in sorted(set(lens))}},
            "persistent_ring_lengths": sorted(t["length"] for t in pers),
            "persistent_ring_interior_atoms_mean": [round(t["n_inside_mean"], 2) for t in sorted(pers, key=lambda t: -t["lifetime_tau"])],
            "persistent_ring_area_mean": [round(t["area_mean"], 1) for t in sorted(pers, key=lambda t: -t["lifetime_tau"])],
            "longest_ring_tau_per_seed": [r["longest_ring_tau"] for r in rs],
            "ring_track_ends": {e: int(sum(t["end"] == e for t in tracks))
                                for e in ("bond_broken", "bonds_intact_basis_changed", "censored")},
            "ring_track_ends_ge10tau": {e: int(sum(t["end"] == e for t in tracks if t["lifetime_tau"] >= 10))
                                        for e in ("bond_broken", "bonds_intact_basis_changed", "censored")},
            "ring_tracks_ge20tau": int(sum(t["lifetime_tau"] >= 20 for t in tracks)),
            "ring_tracks_ge10tau": int(sum(t["lifetime_tau"] >= 10 for t in tracks)),
            "chemistries_with_ring_ge20tau": int(sum(any(t["lifetime_tau"] >= 20 for t in r["ring_tracks"]) for r in rs)),
            "wrapping_cycles_total": int(sum(r["n_wrapping_total"] for r in rs)),
            "chorded_total": int(sum(r["n_chorded_total"] for r in rs)),
            "compartments_secondary": {"chemistries_with_track_ge50tau": kc, "wilson95": wilson(kc, n),
                                       "seeds": [s for s, r in zip(plan.seeds, rs) if r["comp_persistent"]],
                                       "longest_track_tau_per_seed": [r["longest_comp_tau"] for r in rs],
                                       "tracks": int(sum(len(r["comp_tracks"]) for r in rs)),
                                       "compartment_snapshots": int(sum(r["compartment_snapshots"] for r in rs))},
            "bonded_fraction_mean": float(np.mean([r["bonded_fraction_mean"] for r in rs])),
            "bonded_fraction_per_seed": [round(r["bonded_fraction_mean"], 3) for r in rs],
            "largest_molecule_mean": float(np.mean([r["largest_molecule_mean"] for r in rs])),
            "largest_molecule_max": int(max(r["largest_molecule_max"] for r in rs)),
            "mean_molecule_size_ge2": float(np.mean([r["mean_molecule_size_ge2"] for r in rs])),
            "cyclomatic_mean": float(np.mean([r["cyclomatic_mean"] for r in rs])),
            "R_per_tau_per_atom_mean": float(np.mean([r["R_final"] for r in rs])) / (plan.steps * DT) / plan.N,
        }
    k22 = conds["B2-e0"]["ring_persistent_chemistries"]
    k11 = conds["B1-e1"]["ring_persistent_chemistries"]
    checks = {
        "invariants": {"pass": all(r["ledger_violations"] == 0 for r in res),
                       "detail": f"{sum(r['ledger_checks'] for r in res)} ledger checks over {len(res)} runs, "
                                 f"{sum(r['ledger_violations'] for r in res)} violations"},
        "read_only": {"pass": all(not r["read_only_failures"] for r in res),
                      "detail": f"sha256 around {sum(r['snapshots'] for r in res)} ring-tracker + detector calls and of every snapshot file"},
        "snapshots_per_run": sorted({r["snapshots"] for r in res}),
    }
    hyp = {
        "H1": {"rule": "ring-persistent at (s_B=2, s_eps=0) >= 25% of 24 (>= 6)", "count": k22, "of": n,
               "wilson95": wilson(k22, n), "held": k22 >= math.ceil(0.25 * n)},
        "H2": {"rule": "ring-persistent at (1, 1) <= 5% (<= 1 of 24)", "count": k11, "of": n,
               "wilson95": wilson(k11, n), "held": k11 <= max(1, math.floor(0.05 * n))},
        "H3": {"rule": "exploratory: counts at (2, 1) vs (1, 0)",
               "count_B2_e1": conds["B2-e1"]["ring_persistent_chemistries"],
               "count_B1_e0": conds["B1-e0"]["ring_persistent_chemistries"]},
    }
    # renders: longest ring track per condition
    renders = {}
    for c in CONDS:
        cn = cond_name(c)
        best = None
        for s, r in zip(plan.seeds, by[cn]):
            for t in r["ring_tracks"]:
                if best is None or (t["lifetime_tau"], t["length"]) > (best[1]["lifetime_tau"], best[1]["length"]):
                    best = (plan.run_id(s, c), t, s)
        if best:
            renders[cn] = render_ring(plan, best[0], best[1], media / f"ring_{cn}.png",
                                      f"c{best[2]} {cn}: ring {best[1]['length']} atoms, {best[1]['lifetime_tau']:.0f} tau")
    plots(plan, by, media)
    cfg0 = json.loads((RUNS / runs[0]["id"] / "config.json").read_text())
    result = {
        "experiment": "exp-006", "title": "Do persistent rings need only a strong-bond / weak-contact regime?",
        "track": "A′ (labelled prior-edge scan: random chemistries, globally rescaled energies)",
        "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "spec_version": SPEC_VERSION,
        "git_commit": cfg0.get("git_commit"),
        "setup": {"seeds": list(plan.seeds), "conditions": [{"s_B": c[0], "s_eps": c[1]} for c in CONDS],
                  "N": plan.N, "density": 0.4, "L": cfg0["L"], "steps": plan.steps, "dt": DT, "run_seed": 1,
                  "condition": "E (uniform T = 1)", "snapshot_window_tau": [plan.snap_start * DT, plan.steps * DT],
                  "snapshot_every_tau": plan.snap * DT},
        "method": {"rings": "chordless MCB cycles (Horton, per biconnected block) of length >= 18, wrapping excluded; "
                            "identity = exact bond set; lifetime = consecutive snapshots x 1 tau, censored at window ends",
                   "persistent": f"some ring track >= {PERSIST_TAU:g} tau",
                   "compartments": "ADR-0016 (bond walls, 0.25 sigma, 8-connected, >= 20 sigma^2), Jaccard 0.3",
                   "intervals": "Wilson score 95%"},
        "checks": checks, "hypotheses": hyp, "conditions": conds, "renders": renders,
        "per_run": {x["id"]: {k: v for k, v in x.items() if k not in ("ring_tracks", "ring_lengths_all", "comp_tracks", "trace")}
                    | {"ring_tracks_ge20tau": [{k: v for k, v in t.items() if k != "atoms"} for t in x["ring_tracks"]
                                               if t["lifetime_tau"] >= 20]}
                    for x in res},
        "media": sorted(p.name for p in media.glob("*.png")),
    }
    (out / "result.json").write_text(json.dumps(result, indent=1, default=float))
    print(json.dumps({"checks": checks, "hypotheses": hyp,
                      "counts": {c: (v["ring_persistent_chemistries"], v["compartments_secondary"]["chemistries_with_track_ge50tau"])
                                 for c, v in conds.items()}}, indent=1, default=float))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "status", "analyze"])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    plan = Plan(a.quick)
    if a.cmd == "run":
        cmd_run(plan, a.workers)
    elif a.cmd == "status":
        cmd_status(plan)
    else:
        cmd_analyze(plan, a.workers)


if __name__ == "__main__":
    main()
