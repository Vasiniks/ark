"""exp-005 Part A (Track A mechanism check) for the ADR-0017 candidate law, as preregistered in
lab/experiments/exp-005-bending-noncrossing/README.md (choices fixed in its Deviations D1).

    python scripts/exp005.py parta-run [--quick]      # the Part A run + the exploratory flag-off twin
    python scripts/exp005.py parta-status
    python scripts/exp005.py parta-analyze [--quick]  # result-partA.json + media/partA_*.png
    python scripts/exp005.py parta-run --variant A1   # Amendment A1 rerun: ψ0 = 165°, G0s = 8
    python scripts/exp005.py parta-analyze --variant A1  # result-partA1.json + media/partA1_*.png

Setup (README Part A + D1): Track A, labelled hand-designed. One type, valence 2, κ = 20 kT,
ψ0 = 150°, B = −8 (bond energy, 2× the §3.5 prior maximum B₁ = 4), ε = 0 (no contact
attraction), no catalysis, G0 = 4 and G0s = 3 (spec defaults). N = 2000, density 0.4,
E condition (no vents, uniform T = 1), Δt = 0.001, 200 τ = 2×10⁵ steps, run seed 1,
snapshots every 1 τ (201 incl. step 0), metrics + ledger every 1 τ.
Runs: exp-005-A-on (law on: the Part A run) and exp-005-A-off (same chemistry, law off;
exploratory control, not part of the pass criterion).

Analysis (ADR-0016 detector: bond walls, 0.25σ grid, 8-connected empty space, min area 20σ²;
tracking Jaccard ≥ 0.3, compartments.track):
  lifetime of a track = n_snapshots × 1 τ (exp-004 A1 convention; span = last − first is also
  reported). Pass: ≥ 1 track with lifetime ≥ 50 τ (in exp-005-A-on).
  rings = connected components of the bond graph in which every atom has degree 2; ring
  persistence = the same atom set present as a ring in consecutive snapshots.
  crossing bonds: on each compartment boundary (exp004.crossing_check: bond pairs with ≥ 1 end on
  the boundary, no shared atom, properly crossing), and over the whole system (all bond pairs
  with segment distance 0, bendseg.seg_pair).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
ORACLE = HERE.parent
REPO = ORACLE.parent
sys.path.insert(0, str(ORACLE))
sys.path.insert(0, str(HERE))

EXP_DIR = REPO / "lab" / "experiments" / "exp-005-bending-noncrossing"
RUNS = REPO / "runs"
DT = 0.001
PSI0 = math.radians(150.0)
CHEM_A = {"designed": {"valence": [2], "eps": [[0.0]], "B": [[-8.0]], "lam": [[[0.0]]],
                       "kappa": [20.0], "psi0": [PSI0],
                       "label": "exp-005 Part A: valence 2, kappa 20, psi0 150 deg, B -8, eps 0"}}


# Amendment A1 (README): one corrected rerun, ψ0 = 165° (24-rings), G0s = 8 (slow ring–chain Swaps).
VARIANTS = {
    "A": {"psi0_deg": 150.0, "phys": {}, "tag": "partA", "prefix": "exp-005-A"},
    "A1": {"psi0_deg": 165.0, "phys": {"G0s": 8.0}, "tag": "partA1", "prefix": "exp-005-A1"},
}


def chem_for(variant):
    d = json.loads(json.dumps(CHEM_A))
    v = VARIANTS[variant]
    d["designed"]["psi0"] = [math.radians(v["psi0_deg"])]
    d["designed"]["label"] = (f"exp-005 Part {variant}: valence 2, kappa 20, psi0 {v['psi0_deg']:g} deg, B -8, eps 0"
                              + (", G0s 8" if v["phys"].get("G0s") else ""))
    return d


class Plan:
    def __init__(self, quick=False, variant="A"):
        self.quick = quick
        self.variant = variant
        self.tag = VARIANTS[variant]["tag"]
        self.N = 2000
        self.steps = 6000 if quick else 200_000
        self.snap = 1000
        self.prefix = ("exp-005-quick-" + variant) if quick else VARIANTS[variant]["prefix"]

    def runs(self):
        return [{"id": f"{self.prefix}-on", "law": True}, {"id": f"{self.prefix}-off", "law": False}]


def cfg_for(plan: Plan, r: dict):
    from ark_oracle.config import RunConfig
    return RunConfig(run_id=r["id"], experiment="exp-005-" + plan.tag + ("-quick" if plan.quick else ""), N=plan.N,
                     density=0.4, steps=plan.steps, run_seed=1, chemistry=chem_for(plan.variant), vents=[], dt=DT,
                     physics_overrides=dict(VARIANTS[plan.variant]["phys"]),
                     integrator="lm", n_obs=1000, n_check=1000, snapshot_every=plan.snap,
                     checkpoint_every=20_000, threads=4, law_bend_noncross=r["law"],
                     notes="[Track A, designed] exp-005 Part A mechanism check (ADR-0017 candidate law "
                           + ("ON" if r["law"] else "OFF: exploratory control") + ")")


def worker(args):
    plan, r = args
    from ark_oracle.run import execute
    execute(cfg_for(plan, r), RUNS, quiet=True)
    return r["id"]


def cmd_run(plan: Plan):
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(2) as pool:
        for rid in pool.imap_unordered(worker, [(plan, r) for r in plan.runs()]):
            print("done", rid, flush=True)


def cmd_status(plan: Plan):
    for r in plan.runs():
        p = RUNS / r["id"] / "progress.json"
        if p.exists():
            d = json.loads(p.read_text())
            print(r["id"], d["status"], d["step"], "/", d["total_steps"], d.get("steps_per_sec"))
        else:
            print(r["id"], "not started")


# ------------------------------------------------------------------ analysis helpers

def rings_of(bonds):
    """Rings = components of the bond graph in which every atom has degree 2. Returns list of
    sorted atom-id tuples."""
    import numpy as np
    from ark_oracle.observe import components
    comp = np.asarray(components(bonds))
    deg = (bonds >= 0).sum(1)
    out = []
    order = np.argsort(comp, kind="stable")
    cs = comp[order]
    starts = np.r_[0, np.nonzero(np.diff(cs))[0] + 1, len(cs)]
    for a, b in zip(starts[:-1], starts[1:]):
        ids = order[a:b]
        if len(ids) >= 3 and np.all(deg[ids] == 2):
            out.append(tuple(sorted(int(x) for x in ids)))
    return out


def ring_end(ring, b0, b1):
    """How a ring present in bond state b0 is gone in b1 (next snapshot, 1 τ later):
    'opened_and_joined' = its atoms are now in one molecule with other atoms (a Swap with a chain
    end, or a break followed by joining); 'opened' = same atoms, one chain; 'fragmented' = its atoms
    in ≥ 2 molecules; 'other' otherwise."""
    import numpy as np
    from ark_oracle.observe import components
    r = np.asarray(ring)
    comp = np.asarray(components(b1))
    cs = set(comp[r].tolist())
    if len(cs) >= 2:
        return "fragmented"
    size = int((comp == comp[r[0]]).sum())
    if size > len(r):
        return "opened_and_joined"
    if size == len(r):
        return "opened"
    return "other"


def global_crossings(pos, bonds, L, P):
    """Bond pairs (no shared atom) whose segments touch or cross (d = 0), via bendseg.seg_pair."""
    import numpy as np
    from ark_oracle.bendseg import bond_table
    return int(_count_crossings(np.ascontiguousarray(pos, dtype=np.float64), np.ascontiguousarray(bonds), float(L), P))


def _count_crossings_py():
    from numba import njit
    from ark_oracle.bendseg import bond_table, seg_mid_len, seg_pair
    from ark_oracle.config import P_AS, P_SIGS

    @njit(cache=False)
    def f(pos, bonds, L, P):
        bi, bj, slot = bond_table(bonds)
        nb = bi.shape[0]
        n = 0
        for b1 in range(nb):
            m1x, m1y, l1 = seg_mid_len(bi[b1], bj[b1], pos, L)
            for b2 in range(b1 + 1, nb):
                p, q, r, s = bi[b1], bj[b1], bi[b2], bj[b2]
                if r == p or r == q or s == p or s == q:
                    continue
                m2x, m2y, l2 = seg_mid_len(r, s, pos, L)
                dx = m2x - m1x
                dy = m2y - m1y
                if dx > 0.5 * L:
                    dx -= L
                elif dx < -0.5 * L:
                    dx += L
                if dy > 0.5 * L:
                    dy -= L
                elif dy < -0.5 * L:
                    dy += L
                lim = 0.5 * (l1 + l2)
                if dx * dx + dy * dy > lim * lim:
                    continue
                if seg_pair(p, q, r, s, pos, L, P[P_AS], P[P_SIGS])[1] == 0.0:
                    n += 1
        return n
    return f


_count_crossings = None


def _sha(*arrs):
    import hashlib
    import numpy as np
    h = hashlib.sha256()
    for a in arrs:
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def analyze_run(rdir: pathlib.Path, ro_fail: list):
    global _count_crossings
    import hashlib
    import numpy as np
    from scan_compartments import load_run
    from exp004 import crossing_check
    from ark_oracle.compartments import detect, to_json, track
    from ark_oracle.config import Physics
    if _count_crossings is None:
        _count_crossings = _count_crossings_py()
    P = Physics().as_array()
    files = sorted(p for p in (rdir / "snapshots").glob("*") if p.is_file())
    fh0 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    info, frames = load_run(rdir)
    frames = [f for f in frames if f[1].startswith("snapshots/")]
    L, K, types = info["L"], info["K"], info["types"]
    snaps, light = [], []
    ring_hist = {}
    ring_alive = {}       # ring atom set -> (first_step, last_step, n_consecutive)
    ring_runs = []        # finished ring persistence records
    prev_rings = set()
    prev_bonds = None
    for step, src, pos, bonds in frames:
        h0 = _sha(pos, types, bonds)
        res = detect(pos, types, bonds, L, spacing=0.25, K=K)
        if _sha(pos, types, bonds) != h0:
            ro_fail.append(f"{rdir.name}@{step}")
        for c in res["compartments"]:
            c["crossing"] = crossing_check(pos, bonds, L, np.asarray(c["boundary_atom_ids"], dtype=np.int64))
            c["ring_sizes_on_boundary"] = [m["size"] for m in c["boundary_molecules"]]
        rings = rings_of(bonds)
        rs = set(rings)
        for r in rs:
            if r in ring_alive and r in prev_rings:
                a = ring_alive[r]
                ring_alive[r] = (a[0], step, a[2] + 1)
            else:
                ring_alive[r] = (step, step, 1)
        for r in prev_rings - rs:
            a = ring_alive.pop(r)
            ring_runs.append({"size": len(r), "first_step": a[0], "last_step": a[1], "n_snapshots": a[2],
                              "censored": a[0] == frames[0][0], "end": ring_end(r, prev_bonds, bonds)})
        prev_rings = rs
        prev_bonds = bonds
        for r in rings:
            ring_hist[len(r)] = ring_hist.get(len(r), 0) + 1
        deg = (bonds >= 0).sum(1)
        snaps.append({"step": step, "time": step * DT, "n": res["n_compartments"],
                      "areas": [c["area"] for c in res["compartments"]],
                      "largest_enclosed_area": res["largest_enclosed_area"], "n_pockets": res["n_pockets"],
                      "n_bonds": int(deg.sum() // 2), "bonded_atom_fraction": float((deg > 0).mean()),
                      "n_rings": len(rings), "ring_sizes": sorted(len(r) for r in rings),
                      "atoms_in_rings": int(sum(len(r) for r in rings)),
                      "global_crossing_pairs": global_crossings(pos, bonds, L, P),
                      "compartments": [to_json(c) for c in res["compartments"]]})
        light.append((step, {"compartments": res["compartments"],
                             "_comp_grid": res["_comp_grid"] if res["n_compartments"] else None}))
    for r, a in ring_alive.items():
        ring_runs.append({"size": len(r), "first_step": a[0], "last_step": a[1], "n_snapshots": a[2],
                          "censored": True})
    fh1 = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    if fh1 != fh0:
        ro_fail.append(f"{rdir.name}: snapshot files changed")
    lin = track(light)
    for t in lin["tracks"]:
        t["lifetime_tau"] = t["n_snapshots"] * 1.0
        t["span_tau"] = (t["last_step"] - t["first_step"]) * DT
    return {"info": {k: v for k, v in info.items() if k != "types"}, "types": types, "snaps": snaps,
            "lineage": lin, "light": light, "frames": frames, "ring_hist": ring_hist, "ring_runs": ring_runs}


def km_median(durations, events):
    from exp004 import km_median as f
    return f(durations, events)


def summarize(A, label):
    import numpy as np
    sn = A["snaps"]
    tr = A["lineage"]["tracks"]
    comps = [c for s in sn for c in s["compartments"]]
    life = [t["lifetime_tau"] for t in tr]
    ev = [e["type"] for e in A["lineage"]["events"]]
    rr = A["ring_runs"]
    ring_life = sorted((r["n_snapshots"] for r in rr), reverse=True)
    big_ring_life = sorted((r["n_snapshots"] for r in rr if r["size"] >= 18), reverse=True)
    second = [s for s in sn if s["step"] >= sn[-1]["step"] // 2]
    ends_big = {}
    for r in rr:
        if r["size"] >= 18 and "end" in r:
            ends_big[r["end"]] = ends_big.get(r["end"], 0) + 1
    return {
        "label": label,
        "snapshots": len(sn),
        "snapshots_with_compartment": int(sum(s["n"] > 0 for s in sn)),
        "compartment_snapshots": len(comps),
        "max_simultaneous": int(max((s["n"] for s in sn), default=0)),
        "areas": {"median": float(np.median([c["area"] for c in comps])) if comps else None,
                  "max": float(max((c["area"] for c in comps), default=0.0))},
        "tracks": len(tr),
        "births": ev.count("birth"), "deaths": ev.count("death"), "splits": ev.count("split"), "merges": ev.count("merge"),
        "lifetimes_tau_sorted": sorted(life, reverse=True),
        "longest_track_tau": max(life) if life else 0.0,
        "longest_track_span_tau": max((t["span_tau"] for t in tr), default=0.0),
        "tracks_ge_50tau": int(sum(x >= 50 for x in life)),
        "tracks_ge_20tau": int(sum(x >= 20 for x in life)),
        "km_median_lifetime_tau": km_median(life, [t["end"] != "censored" for t in tr]) if tr else None,
        "median_lifetime_tau": float(np.median(life)) if life else None,
        "censored_tracks": int(sum(t["censored"] for t in tr)),
        "boundary_ring_sizes": sorted({z for c in comps for z in c["ring_sizes_on_boundary"]}),
        "crossing": {"compartment_snapshots_with_crossing": int(sum(c["crossing"]["crossing_pairs"] > 0 for c in comps)),
                     "total_crossing_pairs_on_boundaries": int(sum(c["crossing"]["crossing_pairs"] for c in comps)),
                     "with_bonded_cycle": int(sum(c["crossing"]["has_bonded_cycle"] for c in comps)),
                     "global_crossing_pairs_mean": float(np.mean([s["global_crossing_pairs"] for s in sn])),
                     "global_crossing_pairs_mean_second_half": float(np.mean([s["global_crossing_pairs"] for s in second])),
                     "global_crossing_pairs_final": int(sn[-1]["global_crossing_pairs"])},
        "bonds": {"final": sn[-1]["n_bonds"], "bonded_atom_fraction_final": sn[-1]["bonded_atom_fraction"],
                  "mean_second_half": float(np.mean([s["n_bonds"] for s in second]))},
        "rings": {"ring_size_histogram_all_snapshots": {str(k): v for k, v in sorted(A["ring_hist"].items())},
                  "rings_final": sn[-1]["n_rings"], "ring_sizes_final": sn[-1]["ring_sizes"],
                  "atoms_in_rings_final": sn[-1]["atoms_in_rings"],
                  "atoms_in_rings_mean_second_half": float(np.mean([s["atoms_in_rings"] for s in second])),
                  "ring_persistence_snapshots_top10": ring_life[:10],
                  "ring_persistence_ge18_atoms_top10": big_ring_life[:10],
                  "rings_ever": len(rr),
                  "how_rings_ge18_ended": ends_big},
    }


def plots(A_on, A_off, out, tag="partA"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for A, lab, col in ((A_on, "law on", "#0072B2"), (A_off, "law off (control)", "#999999")):
        if A is None:
            continue
        t = [s["time"] for s in A["snaps"]]
        ax[0].plot(t, [s["n"] for s in A["snaps"]], color=col, label=lab, lw=1)
        ax[1].plot(t, [s["atoms_in_rings"] / 2000 for s in A["snaps"]], color=col, lw=1)
        ax[2].plot(t, [s["global_crossing_pairs"] for s in A["snaps"]], color=col, lw=1)
    ax[0].set_title("compartments per snapshot")
    ax[1].set_title("fraction of atoms in closed rings")
    ax[2].set_title("crossing bond pairs (whole box)")
    for a in ax:
        a.set_xlabel("time (τ)")
    ax[0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out / f"{tag}_timeseries.png", dpi=110)
    plt.close(fig)
    # track timeline
    fig, ax = plt.subplots(figsize=(8, 3.6))
    tr = A_on["lineage"]["tracks"]
    for k, t in enumerate(sorted(tr, key=lambda t: t["first_step"])):
        ax.plot([t["first_step"] * DT, t["last_step"] * DT + 1.0], [k, k],
                color="#D55E00" if t["lifetime_tau"] >= 50 else "#0072B2", lw=2)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("time (τ)")
    ax.set_ylabel("compartment track")
    ax.set_title(f"exp-005 {tag} (law on): compartment tracks (orange: ≥ 50 τ)")
    fig.tight_layout()
    fig.savefig(out / f"{tag}_tracks.png", dpi=110)
    plt.close(fig)
    # ring sizes
    fig, ax = plt.subplots(figsize=(6, 3.4))
    for A, lab, col, off in ((A_on, "law on", "#0072B2", -0.2), (A_off, "law off", "#999999", 0.2)):
        if A is None:
            continue
        h = A["ring_hist"]
        if h:
            k = np.array(sorted(h))
            v = np.array([h[x] for x in k]) / len(A["snaps"])
            ax.bar(k + off, v, width=0.4, color=col, label=lab)
    ax.set_xlabel("ring size (atoms)")
    ax.set_ylabel("rings per snapshot")
    ax.set_title("closed rings (all snapshots)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out / f"{tag}_ring_sizes.png", dpi=110)
    plt.close(fig)


def render_frames(A, out, tag, prefix="partA"):
    """Full frame with compartments outlined at the middle of the longest track, and a zoom."""
    import numpy as np
    from exp004 import _render_outlined, _render_zoom
    from ark_oracle.compartments import grid_size
    tr = A["lineage"]["tracks"]
    L = A["info"]["L"]
    n, h = grid_size(L, 0.25)
    if tr:
        best = max(tr, key=lambda t: t["lifetime_tau"])
        mid = best["first_step"] + ((best["last_step"] - best["first_step"]) // 2000) * 1000
    else:
        best, mid = None, A["frames"][-1][0]
    idx = next(k for k, f in enumerate(A["frames"]) if f[0] == mid)
    step, src, pos, bonds = A["frames"][idx]
    comps = A["light"][idx][1]["compartments"]
    lab = f"exp-005 {prefix} ({tag}) t = {step * DT:.0f} tau, {len(comps)} compartments (red)"
    img = _render_outlined(pos, A["types"], bonds, L, None, comps, n, size=1000, label=lab)
    img.save(out / f"{prefix}_frame_{tag}.png")
    if comps:
        # zoom on the compartment of the longest track (largest at that snapshot as fallback)
        c = max(comps, key=lambda c: c["area"])
        if best is not None:
            areas = best["areas"]
            k = (mid - best["first_step"]) // 1000
            if 0 <= k < len(areas):
                c = min(comps, key=lambda c: abs(c["area"] - areas[k]))
        z = _render_zoom(pos, A["types"], bonds, L, c["centroid"], 22.0, comps, n, size=600,
                         label=f"zoom t = {step * DT:.0f} tau, area {c['area']:.1f} sigma^2")
        z.save(out / f"{prefix}_zoom_{tag}.png")
    return {"frame_step": int(step), "longest_track": None if best is None else
            {k: best[k] for k in ("track", "first_step", "last_step", "n_snapshots", "lifetime_tau", "span_tau",
                                  "start", "end")}}


def ledger_summary(rdir):
    import csv
    import numpy as np
    rows = list(csv.DictReader(open(rdir / "ledger.csv")))
    bad = [r["step"] for r in rows if not (r["ledger_ok"] == "1" and r["atoms_ok"] == "1" and r["bonds_ok"] == "1")]
    m = list(csv.DictReader(open(rdir / "metrics.csv")))
    t = np.array([float(r["time"]) for r in m])
    R = np.array([float(r["R_integrator"]) for r in m])
    U = np.array([float(r["U"]) for r in m])
    half = len(t) // 2
    slope = float(np.polyfit(t[half:], R[half:], 1)[0]) if len(t) > 4 else None
    return {"ledger_checks": len(rows), "violations": len(bad), "max_ledger_error": max(float(r["ledger_error"]) for r in rows),
            "R_integrator_final": float(R[-1]), "R_per_tau_second_half": slope,
            "R_per_tau_per_atom_second_half": None if slope is None else slope / 2000.0,
            "U_final": float(U[-1]), "steps_per_sec_final": float(m[-1]["steps_per_sec"]),
            "events_total": {k: int(m[-1][k]) for k in ("form_events", "break_events", "swap_events")},
            "n_molecules_final": int(m[-1]["n_molecules"]), "largest_molecule_final": int(m[-1]["largest_molecule"])}


def cmd_analyze(plan: Plan):
    import numpy as np
    from ark_oracle.config import SPEC_VERSION
    out = EXP_DIR if not plan.quick else RUNS / "exp-005-quick-analysis"
    media = out / "media"
    media.mkdir(parents=True, exist_ok=True)
    ro_fail = []
    R = {}
    for r in plan.runs():
        rdir = RUNS / r["id"]
        if not (rdir / "final_state.npz").exists():
            print("missing", r["id"])
            R[r["id"]] = None
            continue
        t0 = time.time()
        R[r["id"]] = analyze_run(rdir, ro_fail)
        print(f"analysed {r['id']} in {time.time() - t0:.0f}s", flush=True)
    on_id, off_id = plan.runs()[0]["id"], plan.runs()[1]["id"]
    A_on, A_off = R[on_id], R[off_id]
    S_on = summarize(A_on, "law on (Part A run)")
    S_off = summarize(A_off, "law off (exploratory control)") if A_off else None
    plots(A_on, A_off, media, plan.tag)
    fr_on = render_frames(A_on, media, "on", plan.tag)
    fr_off = render_frames(A_off, media, "off", plan.tag) if A_off else None
    cfg = json.loads((RUNS / on_id / "config.json").read_text())
    passed = S_on["tracks_ge_50tau"] >= 1
    res = {
        "experiment": "exp-005", "part": plan.variant, "title": "Track A mechanism check of the ADR-0017 candidate law",
        "track": "A (labelled, hand-designed)",
        "analysed": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "spec_version": SPEC_VERSION, "candidate_law": "ADR-0017 (proposed): bending + non-crossing, flag law_bend_noncross",
        "git_commit_base": cfg.get("git_commit"), "note_uncommitted": "implementation not yet committed at run time",
        "setup": {"N": cfg["N"], "L": cfg["L"], "density": cfg["density"], "steps": cfg["steps"], "dt": cfg["dt"],
                  "tau": cfg["steps"] * DT, "run_seed": cfg["run_seed"], "condition": "E (no vents, uniform T = 1)",
                  "snapshot_every_tau": plan.snap * DT, "chemistry": chem_for(plan.variant)["designed"],
                  "psi0_deg": VARIANTS[plan.variant]["psi0_deg"], "physics_overrides": VARIANTS[plan.variant]["phys"], "physics": cfg["physics"], "bend_params": cfg.get("bend_params")},
        "detector": {"name": "ADR-0016", "walls": "bonds", "spacing": 0.25, "connectivity": 8, "min_area": 20.0,
                     "tracking_jaccard": 0.3, "lifetime": "n_snapshots x 1 tau (exp-004 A1); span also given"},
        "criterion": "pass iff >= 1 compartment track with lifetime >= 50 tau in the law-on run",
        "pass": bool(passed),
        "result": S_on,
        "control_law_off_exploratory": S_off,
        "ledger": {"on": ledger_summary(RUNS / on_id), "off": ledger_summary(RUNS / off_id) if A_off else None},
        "detector_read_only": {"pass": not ro_fail, "failures": ro_fail[:5]},
        "frames": {"on": fr_on, "off": fr_off},
        "tracks_on": [{k: t[k] for k in ("track", "first_step", "last_step", "n_snapshots", "lifetime_tau", "span_tau",
                                         "start", "end", "parents", "children")} | {"area_median": float(np.median(t["areas"]))}
                      for t in A_on["lineage"]["tracks"]],
        "media": sorted(p.name for p in media.glob(plan.tag + "_*.png")),
    }
    from ark_oracle.compartments import to_json
    (out / f"result-{plan.tag}.json").write_text(json.dumps(to_json(res), indent=1, default=float))
    print(json.dumps({"pass": passed, "longest_track_tau": S_on["longest_track_tau"],
                      "tracks_ge_50tau": S_on["tracks_ge_50tau"], "tracks": S_on["tracks"],
                      "control_longest": S_off["longest_track_tau"] if S_off else None}, indent=1))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["parta-run", "parta-status", "parta-analyze"])
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--variant", choices=sorted(VARIANTS), default="A")
    a = ap.parse_args(argv)
    plan = Plan(a.quick, a.variant)
    {"parta-run": cmd_run, "parta-status": cmd_status, "parta-analyze": cmd_analyze}[a.cmd](plan)


if __name__ == "__main__":
    main()
