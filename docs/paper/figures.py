"""Draws the figures of docs/paper/paper.md from saved results. No simulation.

  python docs/paper/figures.py          figures 1-5 from the repo's files
  python docs/paper/figures.py --crop   first cut figure 1's piece of world out of runs/exp-024 (needs the raw run)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LAB = ROOT / "lab/experiments"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7, "legend.frameon": False,
    "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "savefig.facecolor": "white"})


def load(p):
    return json.loads((LAB / p).read_text(encoding="utf8"))


def crop(side=44.0):
    """A square piece of the last snapshot of exp-024, seed 21, lit and dark, saved small enough for the repo."""
    sys.path.insert(0, str(ROOT / "engine/tools"))
    import bigworld as bw
    out = {"source": "runs/exp-024/exp-024-c1007-{lit,dark}-s21, last snapshot", "side": side}
    pairs = {tuple(sorted(p)) for p in bw.storage_pairs(1007)}
    out["stored_pairs"] = sorted(pairs)
    for arm in ("lit", "dark"):
        run = ROOT / f"runs/exp-024/exp-024-c1007-{arm}-s21"
        d = sorted(run.glob("p*"))[-1]
        step = max(int(f.stem[4:]) for f in (d / "snapshots").glob("pos_*.f32"))
        ty = np.fromfile(d / "final_state/types.i32", "<i4")
        pos = np.fromfile(d / f"snapshots/pos_{step}.f32", "<f4").astype(float).reshape(-1, 2)
        nb = np.fromfile(d / f"snapshots/bonds_{step}.i32", "<i4").reshape(-1, 4)
        L = (len(ty) / 0.4) ** 0.5
        # size of each atom's molecule, by union-find
        root = np.arange(len(ty))

        def find(a):
            while root[a] != a:
                root[a] = root[root[a]]
                a = root[a]
            return a
        i, k = np.nonzero(nb >= 0)
        a, b = i, nb[i, k]
        for x, y in zip(a[a < b], b[a < b]):
            root[find(x)] = find(y)
        lab = np.array([find(x) for x in range(len(ty))])
        size = np.bincount(lab, minlength=len(ty))[lab]
        lo = np.array([L / 2, L / 2]) - side / 2            # the middle of the world, chosen before looking
        inside = np.all((pos >= lo) & (pos < lo + side), axis=1)
        keep = {int(o): n for n, o in enumerate(np.nonzero(inside)[0])}
        bonds = [[keep[int(x)], keep[int(y)], int(tuple(sorted((int(ty[x]), int(ty[y])))) in pairs)]
                 for x, y in zip(a, b) if x < y and int(x) in keep and int(y) in keep]
        out[arm] = {"piece": d.name, "step": step, "xy": np.round(pos[inside] - lo, 2).tolist(),
                    "large": (size[inside] >= 8).astype(int).tolist(), "bonds": bonds}
    (HERE / "data/fig1.json").write_text(json.dumps(out, separators=(",", ":")) + "\n", encoding="utf8", newline="\n")


def fig1():
    d = json.loads((HERE / "data/fig1.json").read_text(encoding="utf8"))
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.9))
    for ax, arm, title in zip(axes, ("lit", "dark"), ("With energy", "Twin without energy")):
        xy, big = np.array(d[arm]["xy"]), np.array(d[arm]["large"], bool)
        for i, j, s in d[arm]["bonds"]:
            ax.plot(*zip(xy[i], xy[j]), color=ORANGE if s else SOFT, lw=2.6 if s else 0.9, zorder=3 if s else 1,
                    solid_capstyle="round")
        for m, c in ((~big, "#c9c9c9"), (big, BLUE)):
            ax.scatter(*xy[m].T, s=13, color=c, linewidths=0.3, edgecolors="white", zorder=2)
        ax.set(xlim=(0, d["side"]), ylim=(0, d["side"]), aspect="equal", xticks=[], yticks=[])
        ax.set_title(title, fontsize=9.5, loc="left")
        for s in ax.spines.values():
            s.set_visible(True); s.set_color(GRID)
    axes[0].plot([2, 12], [1.6, 1.6], color=INK, lw=2, zorder=5)
    axes[0].text(7, 2.3, "10 σ", ha="center", va="bottom", fontsize=8, zorder=5,
                 bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.85))
    h = [plt.Line2D([], [], marker="o", ls="", color=BLUE, ms=5), plt.Line2D([], [], marker="o", ls="", color="#c9c9c9", ms=5),
         plt.Line2D([], [], color=ORANGE, lw=2.6), plt.Line2D([], [], color=SOFT, lw=0.9)]
    fig.legend(h, ["atom in a molecule of 8 or more", "other atom", "stored bond", "ordinary bond"], loc="lower center",
               ncol=4, fontsize=8.5, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(HERE / "fig1-world.png")


def fig2():
    old, new = load("exp-010b-drive-reach-direct/result.json"), load("exp-012c-carrier-trackB/result.json")
    rows = [("Before carriers\n(12 chemistries)", old["median"]["ell_c"], [old["median"][k] for k in ("ell", "ell_lo", "ell_hi")], SOFT),
            ("With carriers\n(8 chemistries)", [c["ell_x"] for c in new["per_chem"]],
             [new["headline"]["median_ell_x"]["point"], *new["headline"]["median_ell_x"]["ci95"]], BLUE)]
    fig, ax = plt.subplots(figsize=(6.2, 1.9))
    for y, (name, v, (m, lo, hi), c) in zip((1, 0), rows):
        jit = np.linspace(-0.17, 0.17, len(v))
        ax.scatter(v, y + jit, s=30, color=c, alpha=0.75, linewidths=0.8, edgecolors="white", zorder=3)
        ax.plot([lo, hi], [y - 0.32] * 2, color=INK, lw=2, zorder=4)
        ax.plot([m], [y - 0.32], "D", color=INK, ms=5, zorder=5)
        ax.text(hi * 1.12, y - 0.32, f"median {m:.1f}", va="center", fontsize=8.5)
    ax.axvline(1, color=GRID, lw=1, zorder=0)
    ax.text(1.03, 1.52, "one atom diameter", fontsize=8, color=SOFT, va="top")
    ax.set(xscale="log", xlim=(0.35, 30), ylim=(-0.6, 1.55), yticks=[1, 0], xlabel="Reach of the energy beyond a hot spot (σ, log scale)")
    ax.set_yticklabels([r[0] for r in rows], color=INK)
    ax.set_xticks([0.5, 1, 2, 5, 10, 20]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20"]); ax.minorticks_off()
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    fig.savefig(HERE / "fig2-reach.png")


def driven():
    """[lock on] - [lock off] of the stored pair, in bonds: the part of the stock that energy put there."""
    d15, d16 = (load(p)["summary" if "summary" in load(p) and "1007" in load(p)["summary"] else "per_chemistry"]
                for p in ("exp-015-catalysis-cap/result.json", "exp-016-nolight-gate/result.json"))
    g = lambda d, c, a: d[c]["far_primary_bonds"][a + "9"] - d[c]["far_primary_bonds"][a + "0"]
    return {c: {"neither": g(d16, c, "A"), "cap only": g(d16, c, "F"), "light only": g(d15, c, "A"), "cap and light": g(d15, c, "F")}
            for c in ("1007", "1016", "1043")}


def fig3():
    d = driven()
    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    names, cols = ["neither", "cap only", "light only", "cap and light"], [SOFT, AQUA, YELLOW, BLUE]
    for i, c in enumerate(d):
        for k, (n, col) in enumerate(zip(names, cols)):
            v = d[c][n]
            x = i + (k - 1.5) * 0.2
            ax.bar(x, v, width=0.185, color=col, label=n if i == 0 else None, zorder=2)
            ax.text(x, max(v, 0) + 0.8, f"{v:.1f}".replace("-", "−"), ha="center", fontsize=8)
    ax.axhline(0, color=SOFT, lw=0.7)
    ax.set(xticks=range(3), ylim=(-1.5, 50), ylabel="Stored bonds in the far zone\nthat the lock adds")
    ax.set_xticklabels([f"chemistry {c}" for c in d], color=INK)
    ax.tick_params(axis="x", length=0); ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.16), fontsize=8.5, handlelength=1, columnspacing=1.4)
    fig.savefig(HERE / "fig3-storage.png")


def fig4():
    p = load("exp-022-breadth/result-s1.json")["pairs"]
    lit, dark = (np.array([v[a]["repeats"] for v in p.values()]) for a in ("lit", "dark"))
    fig, ax = plt.subplots(figsize=(3.9, 3.7))
    x = np.array([0.003, 0.3])
    ax.fill_between(x, 2 * x, 10, color="#eef4fc", zorder=0, lw=0)
    ax.plot(x, x, color=SOFT, lw=0.9, zorder=1)
    ax.scatter(dark, lit, s=34, color=BLUE, linewidths=0.8, edgecolors="white", zorder=3)
    ax.text(0.0036, 0.165, "a candidate would\nlie in this zone", fontsize=8.5, va="center")
    ax.text(0.155, 0.118, "equal", fontsize=8.5, color=SOFT, rotation=45, ha="center", va="center")
    ax.set(xscale="log", yscale="log", xlim=x, ylim=x, aspect="equal", xlabel="Repeats in the twin without energy", ylabel="Repeats with energy")
    for s, f in ((ax.set_xticks, ax.set_xticklabels), (ax.set_yticks, ax.set_yticklabels)):
        s([0.005, 0.02, 0.1]); f(["0.005", "0.02", "0.1"])
    ax.minorticks_off()
    fig.savefig(HERE / "fig4-breadth.png")


def fig5():
    w = load("exp-024-open-lead/result.json")["worlds"]
    mid = [1.5, 8, 18, 28]                                    # middle of each segment, 1000 τ
    fig, ax = plt.subplots(figsize=(5.2, 2.7))
    for k, v in w.items():
        lit = k.startswith("lit")
        ax.plot(mid, v["size"], color=BLUE if lit else SOFT, lw=2, marker="o" if lit else "s", ms=5.5, mec="white", mew=0.8,
                label={"lit-s21": "with energy, two worlds", "dark-s21": "twins without energy"}.get(k))
    ax.set(xlim=(0, 33), ylim=(0, 100), xlabel="Time since the laws were switched on (1000 τ)", ylabel="Molecule size\n(atoms, weighted by bonds)")
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=8.5)
    fig.savefig(HERE / "fig5-time.png")


if __name__ == "__main__":
    if "--crop" in sys.argv:
        crop()
    for f in (fig1, fig2, fig3, fig4, fig5):
        f()
        print(f.__name__, "ok")
