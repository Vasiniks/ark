"""Scan run directories for §11.3 compartments (read-only on the runs' state files).

    python scripts/scan_compartments.py <run_dir> [<run_dir> ...] [--spacing 0.5] [--fine 0.25]
        [--min-area 20] [--atom-radius 0.5] [--no-snapshots] [--no-write]

Reads, per run directory:
  oracle runs  final_state.npz (pos, types, bonds, L, step)
  engine runs  final_state/ (ark-export-v1: meta.json, pos.f64, types.i32, bonds.i32)
  both         if present, snapshots/pos_<step>.f32 + snapshots/bonds_<step>.i32 (atom-id
               order; types from the final state). Files without a bonds partner are skipped.
Runs without a final state (still running) are skipped.

Per snapshot it runs four detectors (ark_oracle.compartments):
  bonds       bond walls only on the spec grid (--spacing, default 0.5σ): the §11.3 detector
  fine        bond walls only at --fine (default 0.25σ): resolution check; at 0.5σ a 1σ gap
              can occasionally be sealed by the grid
  atoms       bonds + atom disks (radius --atom-radius) as walls on the spec grid
  atoms_fine  the same at --fine: the near-closed indicator to use. At 0.5σ the conservative
              disks block 45–70% of the area and in many runs the empty space stops
              percolating (exterior_percolates False), so "atoms" mostly counts the voids
              of a dense foam, not near-closed membranes.
`near` counts atom-mode compartments of which less than half the area lies inside a
bond-wall compartment on the same grid. With ≥ 2 snapshots, compartments are tracked in
each mode (Jaccard ≥ 0.3).

Writes <run_dir>/compartments.json (unless --no-write) and prints a summary table.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import sys
import time

os.environ.setdefault("NUMBA_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from ark_oracle.compartments import detect, detect_both, to_json, track  # noqa: E402


def _snapshots(d: pathlib.Path, N: int):
    """Engine-format snapshots (also written by the oracle's --snapshot-every)."""
    frames = []
    sd = d / "snapshots"
    if sd.is_dir():
        for p in sorted(sd.glob("pos_*.f32"), key=lambda q: int(re.findall(r"\d+", q.name)[0])):
            step = int(re.findall(r"\d+", p.name)[0])
            b = sd / f"bonds_{step}.i32"
            if not b.exists():
                continue
            frames.append((step, f"snapshots/{p.name}",
                           np.fromfile(p, dtype="<f4").reshape(N, 2).astype(np.float64),
                           np.fromfile(b, dtype="<i4").reshape(N, 4)))
    return frames


def load_run(d: pathlib.Path, snapshots=True):
    """Returns (info, frames) with frames = [(step, source, pos, bonds)] in step order, or
    (None, reason). The final state is appended unless a snapshot has the same step."""
    if (d / "final_state.npz").exists():
        z = np.load(d / "final_state.npz")
        N = int(z["pos"].shape[0])
        K = int(len(z["valence"])) if "valence" in z.files else int(z["types"].max()) + 1
        info = {"format": "oracle", "N": N, "L": float(z["L"]), "K": K, "types": np.array(z["types"])}
        final = (int(z["step"]), "final_state.npz", np.array(z["pos"]), np.array(z["bonds"]))
    elif (d / "final_state" / "meta.json").exists():
        fs = d / "final_state"
        meta = json.loads((fs / "meta.json").read_text())
        N = int(meta["n"])
        info = {"format": "engine", "N": N, "L": float(meta["l"]), "K": int(meta["k"]),
                "types": np.fromfile(fs / "types.i32", dtype="<i4")}
        final = (int(meta["step"]), "final_state/", np.fromfile(fs / "pos.f64", dtype="<f8").reshape(N, 2),
                 np.fromfile(fs / "bonds.i32", dtype="<i4").reshape(N, 4))
    else:
        return None, "no final state (running or not a run dir)"
    frames = _snapshots(d, N) if snapshots else []
    if not frames or frames[-1][0] != final[0]:
        frames.append(final)
    return info, frames


def scan(d: pathlib.Path, a) -> dict:
    info, frames = load_run(d, snapshots=not a.no_snapshots)
    if info is None:
        return {"run": d.name, "skipped": frames}
    L, K, types = info["L"], info["K"], info["types"]
    kw = dict(min_area=a.min_area, atom_radius=a.atom_radius, K=K)
    out_frames = []
    per_mode = {"bonds": [], "fine": [], "atoms": [], "atoms_fine": []}
    t0 = time.perf_counter()
    for step, src, pos, bonds in frames:
        both = detect_both(pos, types, bonds, L, spacing=a.spacing, **kw)
        bothf = detect_both(pos, types, bonds, L, spacing=a.fine, **kw)
        modes = {"bonds": both["bonds"], "fine": bothf["bonds"], "atoms": both["bonds+atoms"],
                 "atoms_fine": bothf["bonds+atoms"]}
        for m, r in modes.items():
            per_mode[m].append((step, r))
        out_frames.append({"step": step, "source": src, "near_closed": both["near_closed"],
                           "near_closed_fine": bothf["near_closed"], **modes})
    dt = time.perf_counter() - t0
    tracking = {m: track(fr) for m, fr in per_mode.items()} if len(frames) >= 2 else None
    res = {"run": d.name, "format": info["format"], "N": info["N"], "L": L, "K": K,
           "params": {"spacing": a.spacing, "fine_spacing": a.fine, "min_area": a.min_area,
                      "atom_radius": a.atom_radius, "jaccard": 0.3},
           "n_snapshots": len(frames), "seconds": round(dt, 3),
           "frames": out_frames, "tracking": tracking}
    if not a.no_write:
        (d / "compartments.json").write_text(json.dumps(to_json(res), indent=1))
    return res


def fmt_areas(comps, k=4):
    a = sorted((c["area"] for c in comps), reverse=True)
    s = ",".join(f"{x:.0f}" for x in a[:k])
    return s + ("…" if len(a) > k else "") if a else "-"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--spacing", type=float, default=0.5)
    ap.add_argument("--fine", type=float, default=0.25)
    ap.add_argument("--min-area", type=float, default=20.0)
    ap.add_argument("--atom-radius", type=float, default=0.5)
    ap.add_argument("--no-snapshots", action="store_true")
    ap.add_argument("--no-write", action="store_true")
    a = ap.parse_args()

    hdr = (f"{'run':18s} {'step':>7s} {'N':>5s} | {'bond':>4s} {'areas':>9s} {'maxEncl':>7s} {'pock':>4s}"
           f" | {'fine':>4s} {'areas':>7s} | {'atom':>4s} {'perc':>4s} {'areas':>12s}"
           f" | {'atF':>3s} {'near':>4s} {'perc':>4s} {'areas':>9s} {'in':>4s} {'p_comp':>7s}")
    print(hdr)
    print("-" * len(hdr))
    totals = {"runs": 0, "snapshots": 0, "bond": 0, "fine": 0, "atom": 0, "near": 0, "atom_fine": 0,
              "near_fine": 0, "no_perc": 0}
    for r in a.runs:
        d = pathlib.Path(r)
        res = scan(d, a)
        if "skipped" in res:
            print(f"{d.name:28s} skipped: {res['skipped']}")
            continue
        totals["runs"] += 1
        for f in res["frames"]:
            b, fi, at, af = f["bonds"], f["fine"], f["atoms"], f["atoms_fine"]
            totals["snapshots"] += 1
            totals["bond"] += b["n_compartments"]
            totals["fine"] += fi["n_compartments"]
            totals["atom"] += at["n_compartments"]
            totals["near"] += f["near_closed"]
            totals["atom_fine"] += af["n_compartments"]
            totals["near_fine"] += f["near_closed_fine"]
            totals["no_perc"] += not at["exterior_percolates"]
            yn = lambda x: "yes" if x else "NO"  # noqa: E731
            print(f"{d.name:18s} {f['step']:7d} {res['N']:5d} | {b['n_compartments']:4d} {fmt_areas(b['compartments'], 3):>9s}"
                  f" {b['largest_enclosed_area']:7.1f} {b['n_pockets']:4d}"
                  f" | {fi['n_compartments']:4d} {fmt_areas(fi['compartments'], 2):>7s}"
                  f" | {at['n_compartments']:4d} {yn(at['exterior_percolates']):>4s} {fmt_areas(at['compartments'], 3):>12s}"
                  f" | {af['n_compartments']:3d} {f['near_closed_fine']:4d} {yn(af['exterior_percolates']):>4s}"
                  f" {fmt_areas(af['compartments'], 2):>9s} {sum(af['pooled_interior_counts']):4d}"
                  f" {af['pooled_composition_test']['p']:7.2g}")
        if res["tracking"]:
            for m in ("bonds", "fine", "atoms_fine"):
                tr = res["tracking"][m]["tracks"]
                if tr:
                    lt = [t["lifetime"] for t in tr]
                    ev = [e["type"] for e in res["tracking"][m]["events"]]
                    print(f"{'':28s} tracking[{m}]: {len(tr)} tracks, lifetime median {np.median(lt):.0f} max {max(lt)}"
                          f" steps; splits {ev.count('split')} merges {ev.count('merge')}")
    print("-" * len(hdr))
    print(f"runs {totals['runs']}, snapshots {totals['snapshots']}: bond-wall compartments {totals['bond']}"
          f" (fine grid {totals['fine']}); atoms-as-walls compartments {totals['atom']} at {a.spacing}σ"
          f" (near-closed {totals['near']}; empty space not percolating in {totals['no_perc']} snapshots),"
          f" {totals['atom_fine']} at {a.fine}σ (near-closed {totals['near_fine']})")
    print(f"columns: bond/fine = bond-wall compartments at {a.spacing}σ / {a.fine}σ, areas = empty-cell areas in σ²;"
          " maxEncl = largest enclosed bond-wall region of any size; pock = enclosed regions below the minimum area;"
          f" atom/atF = compartments with atoms as walls at {a.spacing}σ / {a.fine}σ; perc = some empty region still"
          " wraps the torus (if NO the atom-mode count is foam, not enclosures); near = atF compartments not inside"
          " a fine bond compartment; in = atoms inside atF compartments; p_comp = pooled G-test p of their"
          " composition against the exterior")


if __name__ == "__main__":
    main()
