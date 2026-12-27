"""Checks every number in docs/paper/paper.md against the file it comes from, and writes docs/paper/claims.md.

  python docs/paper/claims.py          check; exit code 1 if a number does not match or has no source
  python docs/paper/claims.py --write  also rewrite claims.md

A claim is a piece of the paper's text. Two kinds:
  V  the numbers are computed from a result file and printed into the text piece; the result must stand in the paper
  T  the number exists in the repo only as text (a report, a README, the laws); the quoted source text must stand there
Whatever number is left in the paper after all claims are taken out is reported as "no source".
"""
import glob
import json
import re
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2]
LAB = "lab/experiments/"
SPEC = "docs/spec/spec-v0.6.md"
sys.path.insert(0, str(Path(__file__).resolve().parent))


@lru_cache(None)
def J(p):
    return json.loads((ROOT / LAB / p).read_text(encoding="utf8"))


def squash(s):
    return re.sub(r"\s+", " ", s)


@lru_cache(None)
def text(p):
    return squash((ROOT / p).read_text(encoding="utf8"))


E1, E2B, E3 = "exp-001-dead-universe/result.json", "exp-002b-dt-invariance/result.json", "exp-003-chemistry-map-pilot/result.json"
E4, E7C, E9 = "exp-004-first-compartment/result.json", "exp-007c-attraction-strength/result.json", "exp-009-prior-bond-scale/result.json"
E10, E12B, E12X = "exp-010b-drive-reach-direct/result.json", "exp-012b-carrier-trackA/result.json", "exp-012b-carrier-trackA/result_components.json"
E12C, E12E = "exp-012c-carrier-trackB/result.json", "exp-012e-storage-trackA/result.json"
E13, E14, E15, E16 = ("exp-013-storage-trackB/result.json", "exp-014-light-trackB/result.json", "exp-015-catalysis-cap/result.json",
                      "exp-016-nolight-gate/result.json")
E17, E18, E19, E20 = ("exp-017-organisation-seed2/result.json", "exp-018-density/result.json", "exp-019-free-partners/result.json",
                      "exp-020-larger-world/result.json")
E21, E22, E23 = "exp-021-longer/result.json", "exp-022-breadth/result-s1.json", "exp-023b-check-1095/result.json"
E24, E25, E25C, E25S = ("exp-024-open-lead/result.json", "exp-025-larger-worlds/result.json", "exp-025-larger-worlds/compare.json",
                        "exp-025-larger-worlds/spots.json")


E26, E27, E27S, E27R = ("exp-026-similar-molecules/result.json", "exp-027-stock-and-feedback/result-a.json", "exp-027-stock-and-feedback/screen.json",
                        "exp-027-stock-and-feedback/routes.json")


def similar(ref, what, field):
    v = [t[ref][what][field] for t in J(E26)["tests"].values()]
    assert len(v) == 5 and J(E26)["row"] == 4
    return min(v), max(v)


def screen27():
    s = J(E27S)
    assert 280 < s["drawn"] / s["both"] < 310
    return s["drawn"], s["both"]


def built27():
    r = J(E27)
    assert not r["passed"] and len(r["missing"]) == 4 and all(r["chemistries"][c]["stock"]["lit"]["S"] >= 300 for c in r["large_stock"])
    return len(r["large_stock"]), len(r["chemistries"])


def patches27():
    v = [c["tests"]["patches"] for c in J(E27)["chemistries"].values() if c["stock"]["lit"]["S"] >= 100]
    return (max(t["lit"] / t["control"] for t in v),)


def gain27():
    g = J(E27)["gain"]
    assert g["outcome"] == "unclear"
    return g["median"], *g["ci95"], g["used"]


def fade27():
    r = J(E27)
    m = lambda c, a, i, j: max(sum(r["chemistries"][c]["stock"][a]["course"][i:j]) / (j - i), 1.0)
    q = [median(m(c, "lit", i, i + 5) / m(c, "nohelp", i, i + 5) for c in r["gain"]["each"]) for i in (0, 5, 10, 15)]
    assert q == sorted(q, reverse=True)
    return q[0], q[-1]


def swaps27():
    r = J(E27R)
    assert all(w["closes"] for c in r.values() for w in c.values())
    return (100 * median(r[c]["nohelp"]["swap_out"] / sum(r[c]["nohelp"][k] for k in ("swap_out", "break", "unload")) for c in J(E27)["gain"]["each"]),)


def signs():
    return [v["delta"] for v in J(E3)["metrics"]["sigma_dot"].values()]


def med(d):
    return d["ell"], d["ell_lo"], d["ell_hi"]


def head12c():
    h = J(E12C)["headline"]["median_ell_x"]
    return h["point"], *h["ci95"]


def classes():
    m = J(E3)["metrics"]
    a, b = m["class_fractions_D"], m["class_fractions_E"]
    assert all(a[k]["count"] == b[k]["count"] for k in a) and a["gel"]["count"] == 0 and not m["class_changes_D_vs_E"]
    return a["gas"]["count"], a["clusters"]["count"]


def stock(seed, chem):
    return J(E19)[f"per_run_seed{seed}"][chem]["stock"]["S"]


def kept(chem):
    return 100 * J(E19)["per_run_seed1"][chem]["budget"]["F9"]["S100"]


def row19(chem):
    return chem, stock(1, chem), stock(2, chem), kept(chem)


def ratio18(rho="0.8"):
    s = J(E18)["per_run_seed1"]
    return [s[f"{c}@{rho}"]["stock"]["S"] / s[f"{c}@0.4"]["stock"]["S"] for c in ("1007", "1016", "1043")]


def small_stock():
    s = [J(E18)["per_run_seed1"][f"{c}@0.4"]["stock"]["S"] for c in ("1007", "1016", "1043")]
    return min(s), max(s)


def pairs22():
    return list(J(E22)["pairs"].values())


def judged():
    n = sum(v["large"] >= 30 for v in J(E22)["lit"].values())
    return len(J(E22)["lit"]) - n, n


def bound():
    return judged()[1], 100 * (1 - 0.05 ** (1 / judged()[1]))


def grow21(arm):
    return [100 * J(E21)["worlds"][f"c1007-{s}-{arm}"]["size"]["growth"] for s in ("s1", "s2")]


def twins21():
    assert max(grow21("dark")) < 0.1
    return grow21("lit")


def grow24(arm):
    return [100 * J(E24)["worlds"][f"{arm}-s{s}"]["size_growth"]["growth"] for s in (21, 22)]


def passed24():
    w = J(E24)["worlds"]
    assert all(w[f"lit-s{s}"]["size_growth"]["z"] >= 3 and w[f"lit-s{s}"]["size_growth"]["growth"] >= 0.05 for s in (21, 22)) and J(E24)["row"] == 3
    return grow24("lit")


def uneven(chem):
    t = J(E25)["tests"][f"{chem}-s31"]
    return max(q["ratio"] for m in (("s_stored",) if chem == 1115 else ("s_large", "s_stored")) for q in t[m])


def row25(chem):
    c = J(E25)["tests"][f"{chem}-s31"]["copies"]
    return chem, uneven(chem), c["lit"], c["dark"]


def match25():
    d = J(E25C)["small_vs_big"]
    worst = max(abs(d[f"{c} {m}"]["difference"]) for c in (1095, 1115) for m in ("size", "bonds", "stored"))
    assert worst < 0.02, worst
    return ()


def spots():
    s = J(E25S)
    p = {c: min(v["p_kind"] for k, v in s.items() if k.startswith(c)) for c in ("1095", "1007", "1016")}
    assert p["1095"] > 0.1 and p["1007"] > 0.1 and p["1016"] < 0.05 and len(s) == 30
    return (min(v["planted_found_of_20"]["3"] for v in s.values()),)


def rings():
    a = J(E9)["arms"]
    return a["base"]["of"], max(v["ring_persistent_chemistries"] for v in a.values())


def dt():
    d = J(E2B)["metrics"]["per_chemistry"]
    return [100 * d[c]["rel_change_delta"] for c in ("101", "102")]


def nine():
    A = J(E23)["A"]
    v = {k: x["verdict"] for k, x in A.items()}
    assert len(v) == 9 and [k for k in v if v[k] != "same"] == ["sigma"] and all(len(x["oracle"]) == len(x["engine"]) == 16 for x in A.values())
    return ()


def stores(p, n, chems=None):
    d = J(p)["decision"]
    assert d.get("n_storing", d.get("n_store")) == n and (chems is None or sorted(map(int, d["storing"])) == chems), d
    if p == E15:
        assert not d["replicate_failed"]
    return ()


def eps17():
    d = J(E17)["per_chemistry"]
    m = lambda k: 100 * max(v[k]["min_detectable_rel"] for v in d.values())
    assert max(m("O1"), m("O3")) < 1.15
    return (m("O2"),)


def fell():
    r = [v["ratio"] for v in pairs22()]
    assert sum(x < 0.8 for x in r) == 4 and not any(x > 1.2 for x in r)
    return ()


def experiments():
    return (len(glob.glob(str(ROOT / LAB / "exp-*"))),)


def planfirst():
    """Commit time of each plan (README) against that of the first result file of the same experiment."""
    git = lambda *a: subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True, text=True, check=True).stdout.split()
    first = lambda f: int(git("log", "--diff-filter=A", "--follow", "--format=%ct", "--", f)[-1])
    n = 0
    for d in glob.glob(str(ROOT / LAB / "exp-*")):
        d = LAB + Path(d).name
        res = [f for f in git("ls-files", d) if re.search(r"/result[^/]*\.json$", f)]
        assert res and first(d + "/README.md") < min(map(first, res)), d
        n += 1
    return (n,)


def smaller18():
    d = J(E18)
    return [-100 * d[s]["1007@0.2"]["O2"]["rel"]["all"] for s in ("tests_seed1", "tests_seed2")]


def bonds1102():
    d = J(E19)
    return [100 * d[s]["1102"]["O3"]["rel"]["without"] for s in ("tests_seed1", "tests_seed2")]


def stock20():
    return [J(E20)[s]["tests"]["stock"]["S"] for s in ("seed1", "seed2")]


def check1():
    c = J(E1)["checks"]
    assert len(c) == 7 and [x["name"][:1] for x in c if not x["pass"]] == ["7"]
    return ()


def pockets():
    d = J(E4)["metrics"]
    assert sum(p["D_gt_E"] for p in d["compartment_time_pairs"]) == 1
    return (d["lifetime"]["km_median_tau"],)


def holds(ok, *out):
    assert ok
    return out


W = [  # claims made in words: the function asserts that the result file agrees
    ("0", "it reached less than one atom diameter beyond the hot spots", E10, lambda: holds(med(J(E10)["median"])[2] < 1)),
    ("0", "carried about ten diameters", E12C, lambda: holds(9 < head12c()[0] < 11)),
    ("0", "of which, in the best chemistries, most are still there a hundred time units later", E19,
     lambda: holds(all(kept(c) > 50 for c in ("1115", "1095", "1103")))),
    ("5.3", "None of them was better organised for it", E12C, lambda: holds(J(E12C)["decision"]["row"] == 5)),
    ("5.7", "No measure passed our rule for growth", E21, lambda: holds(J(E21)["row"] == 4 and not any(v["lit_grows"] for v in J(E21)["tests"].values()))),
    ("5.8", "None passed (Figure 4)", E22, lambda: holds(not any(v["candidate"] for v in pairs22()))),
    ("0", "energy did not favour them either", E26, lambda: holds(J(E26)["row"] == 4 and not J(E26)["hits"])),
    ("0", "The loop filled the store faster, but again we found nothing built, though fewer than half of these chemistries made enough large molecules", E27, lambda: holds(J(E27)["gain"]["faster_with_help"] > 0.9 and not J(E27)["passed"] and len(J(E27)["not_judged"]) > 15)),
    ("5.9", "Nothing passed. In the two", E25, lambda: holds(J(E25)["row"] == 4 and not any(J(E25)["hits"].values()))),
]
V = [  # section, text of the paper with {} for the computed numbers, source, function
    ("0", "energy was turned over in all {} random chemistries we tried", E3, lambda: (sum(x > 0 for x in signs()),)),
    ("0", "did not make large molecules repeat in any of the {} chemistries, out of {}, that could be judged, which leaves room for at most about {:.1f}% that do", E22,
     lambda: holds(not any(v["candidate"] for v in pairs22()), judged()[1], len(J(E22)["lit"]), bound()[1])),
    ("3.6", "in one chemistry, over 16 worlds on each side. Eight of nine quantities agreed within limits set in advance", E23, nine),
    ("4", "Each of the {} experiments has a file", "exp-*", experiments),
    ("4", "In all {} the plan was committed to the repository before the result", "git log", planfirst),
    ("5.1", "Six of seven checks of this passed", E1, check1),
    ("5.2", "In the first survey of {} random chemistries", E3, lambda: (len(signs()),)),
    ("5.2", "raised the production of entropy in {} of {} chemistries, by {:.0f} to {:.0f} k_B per τ", E3,
     lambda: (sum(x > 0 for x in signs()), len(signs()), min(signs()), max(signs()))),
    ("5.2", "Twelve chemistries stayed a gas and {1} formed clusters, with vents and without, and not one changed its class", E3,
     lambda: holds(classes()[0] == 12, *classes())),
    ("5.2", "In 12 chemistries the median reach was {:.2f} σ (95% interval {:.2f} to {:.2f})", E10, lambda: med(J(E10)["median"])),
    ("5.3", "This part reached {:.1f} σ ({:.1f} to {:.1f})", E12X, lambda: med(J(E12X)["components"]["H_x"])),
    ("5.3", "the reach of all energy together, stayed at {:.2f} σ", E12B, lambda: (J(E12B)["primary"]["ell"],)),
    ("5.3", "In eight random chemistries the reach was {:.1f} σ ({:.1f} to {:.1f})", E12C, head12c),
    ("5.4", "{:.0f}% of the locked bonds far from the vent were still there 100 τ later", E12E,
     lambda: (100 * J(E12E)["decision"]["persistence"]["A"]["S"],)),
    ("5.4", "the same law stored nothing, in 0 of 6", E13, lambda: stores(E13, 0)),
    ("5.4", "With light everywhere, 1 of 6 chemistries stored", E14, lambda: stores(E14, 1, [1034])),
    ("5.4", "3 of 6 chemistries of this kind stored, and all three did so again with a second seed", E15, lambda: stores(E15, 3, [1007, 1016, 1043])),
    ("5.4", "With the cap but without light, none of these three did", E16, lambda: stores(E16, 0)),
    ("5.5", "The stocks of these three chemistries were small, {:.0f} to {:.0f} stored bonds per 10⁴ far atoms", E18, small_stock),
    ("5.5", "at twice the usual density the stock was {:.2f}, {:.2f} and {:.2f} times as large", E18, ratio18),
    ("5.5", "at half of it {:.2f}, {:.2f} and {:.2f} times", E18, lambda: ratio18("0.2")),
    ("5.5", "In a world four times as large, chemistry 1095 held nearly the same stock per atom, {:.0f} and {:.0f} on two seeds", E20,
     lambda: holds(all(abs(a / b - 1) < 0.05 for a in stock20() for b in row19("1095")[1:3]), *stock20())),
    ("5.5", "| {} | {:.0f} | {:.0f} | {:.0f}% |", E19, lambda: row19("1115")),
    ("5.5", "| {} | {:.0f} | {:.0f} | {:.0f}% |", E19, lambda: row19("1095")),
    ("5.5", "| {} | {:.0f} | {:.0f} | {:.0f}% |", E19, lambda: row19("1103")),
    ("5.5", "at half the usual density, molecules were {:.0f}% and {:.0f}% *smaller* with the lock", E18, smaller18),
    ("5.5", "In chemistry 1102, bonds held {:.1f}% and {:.1f}% more energy per atom", E19, bonds1102),
    ("5.6", "the median pocket lasted {:.0f} τ, the time between two pictures, and there were as many without energy", E4, pockets),
    ("5.6", "in {} random chemistries, at most {} had a ring that lasted 100 τ, against the 20% that we had asked for", E9, rings),
    ("5.7", "by {:.1f}% and {:.1f}%, and those of the twins had not", E21, twins21),
    ("5.7", "Now both lit worlds passed the rule for growth, by {:.1f}% and {:.1f}%", E24, passed24),
    ("5.7", "the twins grew as well, by {:.1f}% and {:.1f}%", E24, lambda: grow24("dark")),
    ("5.8", "We ran all {} random chemistries under the final laws", E22, lambda: (len(J(E22)["lit"]),)),
    ("5.8", "In {} chemistries molecules repeated enough to need a twin", E22, lambda: (len(pairs22()),)),
    ("5.8", "The median ratio of lit to dark was {:.2f} and the highest {:.2f}", E22,
     lambda: (median(v["ratio"] for v in pairs22()), max(v["ratio"] for v in pairs22()))),
    ("5.8", "In four chemistries energy lowered the repeats by a fifth or more; in none did it raise them that much", E22, fell),
    ("5.8", "Of the 120, {} made too few large molecules to judge", E22, lambda: judged()[:1]),
    ("5.8", "For the other {}, finding none means that up to about {:.1f}% of such chemistries could still do it (one-sided 95% limit)", E22, bound),
    ("5.8", "without, in {} chemistries.", E22, lambda: (len(pairs22()),)),
    ("5.8", "for the {} chemistries in which they are common enough to compare", E22, lambda: (len(pairs22()),)),
    ("5.9", "| {} | {:.2f} | {:.2f} | {:.2f} |", E25, lambda: row25(1095)),
    ("5.9", "| {} | {:.2f} | {:.2f} | {:.2f} |", E25, lambda: row25(1007)),
    ("5.9", "| {} | {:.2f} | {:.2f} | {:.2f} |", E25, lambda: row25(1016)),
    ("5.9", "| 1115 | {:.2f} |", E25, lambda: (uneven(1115),)),
    ("5.9", "per atom matched those of the small worlds within 2%", E25C, match25),
    ("5.9", "are found at least {} times in 20", E25S, spots),
    ("5.10", "Relatives were rarer with energy, {:.2f} to {:.2f} times as common as in the twin", E26, lambda: similar("dark", "family", "ratio")),
    ("5.10", "near each other about as often as chance has it, {:.2f} to {:.2f} times", E26, lambda: similar("dark", "neighbours", "lit")),
    ("5.10", "relatives are {:.2f} times as common as random placement makes them", E26, lambda: similar("control", "family", "ratio")[1:]),
    ("5.11", "drew {:,} new chemistries from the same distribution and selected the {} that have both, about 1 in 300", E27S, screen27),
    ("5.11", "In {} of the {} the stock was 300 or more per 10⁴ far atoms", E27, built27),
    ("5.11", "We ran {} of them; the time", E27, lambda: built27()[1:]),
    ("5.11", "could be judged in {} of the {} only", E27, lambda: (len(J(E27)["chemistries"]) - len(J(E27)["not_judged"]), len(J(E27)["chemistries"]))),
    ("5.11", "stored bonds lay together {:.2f} times as often as under random placement", E27, patches27),
    ("5.11", "was there after {:.0f} τ instead of {:.0f} τ (medians)", E27, lambda: (J(E27)["gain"]["half_time_lit"], J(E27)["gain"]["half_time_nohelp"])),
    ("5.11", "by a factor of {:.2f} (95% interval {:.2f} to {:.2f}, {} chemistries)", E27, gain27),
    ("5.11", "from {:.2f} in the first 500 τ to {:.2f} in the last 500 τ", E27, fade27),
    ("5.11", "Swaps were about {:.0f}% of the losses", E27R, swaps27),
    ("6", "in the {} of Section 5.11 that could be judged", E27, lambda: (len(J(E27)["chemistries"]) - len(J(E27)["not_judged"]),)),
    ("7", "Four of the {} and a planned repeat", E27S, lambda: holds(len(J(E27)["missing"]) == 4, J(E27S)["both"])),
    ("7", "a stock {:.2f} times as large, {:.2f} to {:.2f})", E27, lambda: (J(E27)["gain_in_cap"]["median"], *J(E27)["gain_in_cap"]["ci95"])),
    ("8", "and at {} selected from it", E27, lambda: built27()[1:]),
    ("6", "changes below {:.0f}% could have been missed in one of the three", E17, eps17),
    ("7", "by {:.1f}% in one test chemistry and {:.1f}% in another", E2B, dt),
]

R9, R12C = LAB + "exp-009-prior-bond-scale/README.md", LAB + "exp-012c-carrier-trackB/README.md"
R21, R22, R24, R25 = (LAB + f"exp-{x}/README.md" for x in ("021-longer", "022-breadth", "024-open-lead", "025-larger-worlds"))
STORED = "docs/reports/2026-12-22-stored-energy.md"
R26, R27 = LAB + "exp-026-similar-molecules/README.md", LAB + "exp-027-stock-and-feedback/README.md"

T = [  # section, text of the paper, source, quotes that must stand in the source
    ("0", "runs eleven times longer than before", "docs/DECISIONS.md", ["to 33,000 τ (11 times longer)"]),
    ("0", "two-dimensional", SPEC, ["periodic square torus"]),
    ("3.1", "valence, from 1 to 4", SPEC, ["valence v_t ∈ {1, 2, 3, 4}"]),
    ("3.1", "A chemistry has 3 to 8 types", SPEC, ["K ~ Uniform{3, …, 8}"]),
    ("3.1", "from −4 to +4 k_BT₀", SPEC, ["B ∈ [−B₁, +B₁]", "| B₁ | 4 | bond energy scale |"]),
    ("3.1", "seeds, 1001 to 1120 for the main set", R22, ["(1001–1120)"]),
    ("3.4", "can hold 3 to 7 k_BT₀", SPEC, ["| E*_lo, E*_hi | 3, 7 |"]),
    ("3.4", "About 10% of the pairs of types", SPEC, ["about 10% of type pairs are locked"]),
    ("3.4", "On 2026-12-21 the laws were frozen", "docs/DECISIONS.md", ["Laws frozen at v0.6 by the owner (2026-12-21)"]),
    ("3.5", "number of far stored bonds per 10⁴ far atoms", LAB + "exp-019-free-partners/README.md", ["per 10⁴ far atoms"]),
    ("3.5", "at least 4.7 σ from a vent's edge, about 90% of the area", LAB + "exp-018-density/README.md",
     ["14.3σ from a vent centre (r_e = 9.6 plus 4.7)", "90% at 0.4"]),
    ("3.5", "changed one of three quantities by at least 2% with z ≥ 3.8", LAB + "exp-018-density/README.md",
     ["|Δ| ≥ 0.02 relative and |z| ≥ 3.8 for O1–O3; C ≥ 1.5 with CI lower bound > 1"]),
    ("3.5", "at least 1.5 times as often as chance", LAB + "exp-018-density/README.md", ["C ≥ 1.5"]),
    ("3.4", "Light had failed the test that we had set for it by itself (3 of 6 chemistries that store; it was 1)", LAB + "exp-014-light-trackB/README.md",
     ["The acceptance bar is set in the ADR: a lock excess above the floor in ≥ 3 of 6 chemistries"]),
    ("3.4", "was raised, after an estimate and before any run with vents under that law", "docs/adr/0022-excited-state-carrier.md",
     ["G_x = 8 → 10", "This is set before any vented law-on run"]),
    ("4", "for 700 τ under the first laws or, in the first test of longer times, for 3000 τ in a lit world", R24, ["700 τ under the v0.2.3 laws with hot vents, then v0.6"]),
    ("4", "So the twin is a world that runs down", R21, ["at 3000 τ", "so the world must run down to equilibrium"]),
    ("5.3", "in the worst case a change of 13% would have been missed", R12C, ["O2 is underpowered for some chemistries:** 1042 (0.13;"]),
    ("5.5", "By the rule as we had written it, the answer would have been yes", STORED, ["without it the formal answer would have been \"yes\" on those two effects"]),
    ("5.5", "what is left of it does not pass our bar", "docs/reviews/2026-12-22-swap-null.md", ["−3.6% ± 1.6% (z −2.0)"]),
    ("5.11", "In the three with large stocks, the atoms of the locked bond do not catalyse it strongly", LAB + "exp-019-free-partners/README.md",
     ["None is self-catalysed at the exp-015 level"]),
    ("3.5", "at least 8 atoms are the same kind", R22, ["molecules of ≥ 8 atoms"]),
    ("3.6", "(Apple M2 Pro)", "docs/adr/0029-second-machine.md", ["from the M2 Pro to a Windows PC with an RTX 5070"]),
    ("3.6", "(Nvidia RTX 5070)", "docs/adr/0029-second-machine.md", ["RTX 5070"]),
    ("3.6", "after 33,000 τ with energy (left)", R24, ["33,000 τ after the switch"]),
    ("3.6", "44 σ wide, from worlds of 90,000 atoms", R24, ["9 × 10⁴ atoms"]),
    ("5.1", "failed in 1 of 153 tests", "docs/adr/0013-m2-gate.md", ["It failed stationarity on 1 of 153 tests"]),
    ("5.1", "168,240 checks of atoms, bonds and energy found no violation", LAB + "exp-003-chemistry-map-pilot/README.md",
     ["168,240 invariant checks over 240 runs with 0 violations"]),
    ("5.2", "diamonds and bars are medians with 95% intervals", R12C, ["95% CI [8.49, 11.01]"]),
    ("5.3", "in runs of about 5000 τ", R12C, ["drive without organisation at 5000 τ"]),
    ("5.4", "a property of about 5% of the chemistries drawn", SPEC, ["5% of drawn chemistries (20 of 400) have a self-catalysed storage pair"]),
    ("5.4", "in worlds of 10⁴ atoms, under four versions of the laws", LAB + "exp-014-light-trackB/README.md", ["at N = 10⁴"]),
    ("5.5", "more than a thousand stored bonds per 10⁴ far atoms", LAB + "exp-019-free-partners/README.md", ["1572 ± 30", "1073 ± 21"]),
    ("5.5", "Stock per 10⁴ far atoms, first seed | Second seed | Still there after 100 τ", LAB + "exp-019-free-partners/README.md", ["per 10⁴ far atoms"]),
    ("5.5", "by 3.5% ± 1.3% over four pairs of worlds (7.7% ± 1.1% with the stored bonds counted in, of which 2 to 3 points come from a flaw",
     LAB + "exp-020-larger-world/README.md", ["mean −3.5% ± 1.3%", "mean −7.7% ± 1.1%", "of which 2–3 points are the null's flaw"]),
    ("5.6", "Even with the attraction between atoms doubled, it opened within 15 τ", LAB + "exp-007c-attraction-strength/README.md", ["the s_ε = 2 vesicle survives 0–15 τ"]),
    ("5.7", "were continued to 33,000 τ, eleven times", R21, ["30,000 τ more", "at 3000 τ"]),
    ("5.8", "(z ≥ 5)", R22, ["at least **twice** those in dark, with z ≥ 5"]),
    ("5.8", "this size and runs of 1500 τ", R22, ["all 120 under v0.6 as specified, 1500 τ"]),
    ("5.8", "in worlds of 90,000 atoms, averaged over four spans", R24, ["9 × 10⁴ atoms"]),
    ("5.9", "a million atoms, 1581 σ wide, for 3000 τ", "docs/reports/2026-12-26-larger-worlds.md", ["a million atoms, 1581 σ wide, 3000 τ"]),
    ("5.9", "distances of 40 σ and more", R25, ["80–160 σ and 40–80 σ"]),
    ("5.9", "the pass mark was 1.5", R25, ["lit / dark ≥ 1.5"]),
    ("5.9", "the pass mark was 2, and twice the value of the twin", R25, ["lit ≥ 2, lit / dark ≥ 2"]),
    ("5.9", "In 1095 the clumping of the atoms was about a third stronger with energy", R25, ["1095 a third more when lit, which is below the bar"]),
    ("6", "a change of about 1% in bonds or bond energy per atom", LAB + "exp-017-organisation-seed2/README.md",
     ["unchanged to within about 1% in bonds and bond energy per atom"]),
    ("6", "(z ≥ 6) in every pair", R22, ["a doubling would have had z ≥ 6 in every pair"]),
    ("6", "from a little over 2 to 4 times chance", R25, ["from about 2.5 to 4 times chance (planted copies), 1016 from a little over 2 times"]),
    ("6", "above 160 σ, waves stronger than 7% to 32%", R25, ["a single wave of 11–14%", "of 7–12%", "23–32%"]),
    ("6", "At 40 to 80 σ only strong ones, of 23% or more", R25, ["At 40–80 σ only strong ones, 23% and more"]),
    ("7", "may depend on the time step by up to 20%", LAB + "exp-002b-dt-invariance/README.md", ["small residual Δt dependence (≤ 20%)"]),
    ("5.11", "among the 26 of our random chemistries that have a pair able to store, none combines many free partners with strong self-catalysis", STORED,
     ["Among the 26 drawn chemistries able to store, none has both many free partners and strong self-catalysis"]),
    ("8", "looked at 120 chemistries in one distribution", R22, ["all 120 with saved start states"]),
    ("8", "for up to 33,000 τ", R24, ["33,000 τ after the switch"]),
    ("5.10", "at least 60% of all the pieces of both", R26, ["**Relatives** have a likeness of at least 0.6"]),
    ("5.10", "where we had asked for 1.5", R26, ["pass: 1.5 times both dark and the control"]),
    ("5.11", "in worlds of 10⁴ atoms for 2000 τ, in three versions", R27, ["all 34, three worlds each, seed 41 | 10⁴ | 2000 τ"]),
    ("5.11", "where 1.5 was needed", R27, ["lit ≥ 1.5, ≥ 1.5 × control"]),
    ("5.11", "speeds that up less", R27, ["| swap | 0.10 | 1.29 |", "| plain breaking | 0.44 | 1.59 |"]),
    ("6", "if they were 2% of the large molecules in 1095, 10% to 15% in 1007 and 30% in 1016", R26, ["| 1095 | 15% | 2% | 6 |", "| 10–15% | 12 (small worlds 6) |", "| 1016 | cannot pass | 30% | 6 |"]),
    ("6", "from about 6 to 12 relatives in one place", R26, ["| 1095 | 15% | 2% | 6 |", "12 (small worlds 6)"]),
    ("6", "only if it was 15% to 40% of the large molecules, and in 1016 not at all", R26, ["40% (small worlds 30%)", "cannot pass"]),
    ("6", "copies of molecules of at least 8 atoms. Similar ones", R25, ["exact copies of molecules of 8 or more atoms"]),
    ("5.11", "at least half the greatest possible strength", R27, ["λ_self ≥ 1.5 (exp-015's rule)"]),
    ("5.11", "an estimate of free partners of at least 300, where the three chemistries of Table 2 have 206 to 1583", R27, ["estimated meet ≥ 300 (exp-019's measure; its three large stocks had 206, 856 and 1583)"]),
    ("5.11", "with a stock of at least 100 in one of the two versions", R27, ["a stock ≥ 100 in at least one of the two"]),
    ("5.11", "the gain by this route cannot be much larger than 10%", R27, ["at most 1 / (1 − 0.10), about 1.1"]),
    ("7", "exceeded, by 1.7 hours, in which the last 6 of the 30 were finished. The 24 finished in time", R27, ["and ran on until 12:34", ": 11.7 hours", "24 of them were complete at the cap, 6 after it"]),
    # words, not digits: checked by hand once, quoted here so that they stay true to their source
    ("5.2", "In about half the chemistries at least one measure of organisation shifted", LAB + "exp-003-chemistry-map-pilot/README.md",
     ["differs in 63/120 = 52.5% (Holm)"]),
    ("5.2", "the molecules were mostly smaller", LAB + "exp-003-chemistry-map-pilot/README.md", ["in 37 of those, driven molecules are *smaller*"]),
    ("5.4", "two more missed the bar narrowly", LAB + "exp-014-light-trackB/README.md", ["Two of the lock chemistries miss narrowly"]),
    ("5.7", "in worlds nine times larger", R24, ["9 × 10⁴ atoms"]),
    ("5.9", "In 1016 some common molecules lie slightly closer together than chance", R25,
     ["In 1016 some common molecules sit slightly closer together than chance, lit and dark alike"]),
]
CHEMS = r"\b(1007|1016|1043|1095|1102|1103|1115)\b"


def main():
    paper = squash((Path(__file__).parent / "paper.md").read_text(encoding="utf8"))
    bad, rows, left = [], [], paper
    for kind, claims in (("V", V + W), ("T", T)):
        for sec, piece, src, how in claims:
            try:
                said = piece.format(*how()) if kind == "V" else piece
                if kind == "T":
                    miss = [q for q in how if squash(q) not in text(src)]
                    if miss:
                        bad.append(f"[{sec}] source {src} does not say: {miss}")
            except Exception as e:
                bad.append(f"[{sec}] {piece[:60]}: {type(e).__name__} {e}")
                continue
            if said not in paper:
                bad.append(f"[{sec}] not in the paper: {said}")
            left = left.replace(said, " ◦ ")
            rows.append((sec, said, src if src.startswith(("docs", "lab", "git")) else LAB + src, kind))
    body = left[left.index("## Abstract"):left.index("## References")]
    body = re.sub(r"`[^`]*`|\]\([^)]*\)|\[\d+(, \d+)*\]", " ", body)
    body = re.sub(r"(Sections?|Figures?|Tables?) \d(\.\d+)?((, | and | to )\d(\.\d+)?)*|\bv0\.\d\b|#+ \d(\.\d+)?|Apache 2\.0", " ", body)
    body = re.sub(CHEMS, " ", body)
    body = re.sub(r"(?<= )[1-7]\. (?=[A-Z])", " ", body)              # numbered lists
    for m in re.finditer(r"\d[\d.,]*", body):
        bad.append("no source: ..." + body[max(0, m.start() - 50):m.end() + 30])
    print(f"{len(rows)} claims, {sum(r[3] == 'V' for r in rows)} recomputed from result files; {len(bad)} problems")
    print("\n".join(bad))
    if "--write" in sys.argv and not bad:
        rows.sort(key=lambda r: [int(x) for x in r[0].split(".")])
        out = ["# Where every number in the paper comes from", "",
               "Written by `docs/paper/claims.py`, which checks all of this again and fails if something does not match.", "",
               "- **Recomputed:** the script reads the result file, computes the number and finds it in the paper.",
               "- **Quoted:** the number exists in the repository only as text. The script checks that the source still says it.", "",
               "| Section | What the paper says | Source | How |", "|---|---|---|---|"]
        for s, said, src, k in rows:
            out.append(f"| {'abstract' if s == '0' else s} | {said.replace('|', '/')} | {src} | {'recomputed' if k == 'V' else 'quoted'} |")
        (Path(__file__).parent / "claims.md").write_text("\n".join(out) + "\n", encoding="utf8", newline="\n")
        print("claims.md written")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
