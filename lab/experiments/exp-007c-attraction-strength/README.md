# exp-007c: Is attraction strength (ε₀) what stops v0.2.3 from holding a vesicle?

- Preregistered: 2026-12-19 15:25 EST, before any run · Spec v0.2.3 with ε scaled (Track A, labelled) · Oracle · follows exp-007b (pre-built vesicles dissolved within about 10 τ at ε ≤ 1.5 kT)

## Setup
- Exactly the exp-007b P arm: the same pre-built ring (lumen radius 6σ, 40 + 59 trimers), the same 901 outside trimers, θ_H = 3π/4, reactions off, N = 3,000, density 0.4, T = 1, 500 τ, snapshots every 1 τ from t = 0.
- New factor: s_ε ∈ {2, 3}, multiplying all ε_ab (so ε_TT = 3.0 or 4.5; ε_HH = 0; ε_HT = −2.1 or −3.2).
- Bending off / on (κ = 10, ψ₀ = π). Seeds 1 and 2. 8 runs.

## Hard checks
Invariants, plus **no core collapse**: the maximum number of atoms within 1σ of any atom must stay ≤ 7. The ADR-0011 lattice analysis says ε = 3 sits at the stability margin of the A_r = 100 core; ε = 4.5 may collapse. If it does, that arm is void and reported as such.

## Criterion (the same as exp-007b)
A (s_ε, bending) arm **holds** if both seeds keep the initial head-lined vesicle track ≥ 200 τ.

## Predictions (mine)
- s_ε = 2: the ring survives longer than at s_ε = 1 but < 200 τ.
- s_ε = 3: holds, unless the core collapses.

## Consequence (fixed now)
- **An arm holds without collapse:** the missing ingredient is attraction strength, a constant. Next: an ADR proposing a revised ε₀ (with a core-stability analysis), then a Track B test of whether random chemistries at that ε₀ form amphiphiles and vesicles. No orientation law.
- **No arm holds:** the orientation (Janus) law ADR is written next.

## Deviations
### D1 — 2026-12-19 15:27 EST, before the exp-007c runs: choices the README left open
- **Setup:** exactly exp-007b's P arm at θ_H = 3π/4 (scripts/exp007b.py cfg_for; exp-007b D1 geometry: 40 + 59 trimers, lumen radius 6σ, the same 901 outside trimers per seed). The only change is RunConfig.scale_eps = s_ε, which multiplies the designed ε table after it is built.
  - The resulting ε_used (TT 3.0 / 4.5, HT −2.12 / −3.18, HH ≈ 0) is recorded in each config.json (energy_scaling).
  - Run ids exp-007c-e<2|3>-bend<off|on>-s<1|2>. 8 single-thread workers, detached with caffeinate.
- **Collapse check:** in every snapshot (501 per run), n_close = max over atoms of the number of OTHER atoms at minimum-image distance < 1σ, counting bonded partners.
  - A run collapses if n_close > 7 in any snapshot.
  - An arm is void if any of its runs collapses. A void arm cannot hold; it is reported as void.
- **Survival:** primary and secondary exactly as in exp-007b D1. Primary: the head-lined follow from t = 0, survival = the last snapshot time present, holds iff both seeds ≥ 200 τ and the arm is not void. Secondary: the same follow over any-lining enclosed regions ≥ 30σ².
- **Ring thickness and order**, computed over the 99 original membrane trimers every snapshot (meaningful while they still form the ring):
  - Positions are taken relative to the box centre (minimum image) and then re-centred on their mean, the ring centre c(t).
  - **Thickness** = mean radius of the outer-leaflet heads − mean radius of the inner-leaflet heads (5.0σ at t = 0). Leaflet = the one the trimer was built in.
  - **Radial order** = mean over trimers of σ_m·(n_m·r̂_m), where n_m = unit(x_mid − x_end) points to the head side, r̂_m is the radial unit vector at the middle bead, and σ_m = −1 for the inner leaflet and +1 for the outer. It is 1 as built.
  - The fraction of trimers with σ_m·(n_m·r̂_m) > 0.5 is also reported.
  - Also reported: the exp-007 bilayer order over all trimers, and the fraction of originals in one cluster (exp-007b).
- **Media:**
  - strip_<run>.png at t = 0, 1, 2, 5, 10, 50, 100, 250, 500 τ, in a 40σ window on the last known lumen centroid.
  - final_<run>.png for all runs, plus summary.png.
- **Exploratory random-start runs** (no criterion), only if an arm holds:
  - One run per holding arm: seed 1, the exp-007 random start (init kind "linear"), the same s_ε and bending, 500 τ, snapshots every 1 τ from t = 0.
  - Run id exp-007c-R-e<s_ε>-bend<b>-s1.
  - Analysed like the exp-007b R arms (vesicle tracks, bilayer order, cluster classes, collapse check). Written to result-explore.json and explore media, and described in words.
- **Smoke test** (before this D1; 12 τ, seed 1, all four arms, deleted). Stated because it already shows part of the outcome:
  - **s_ε = 2:** n_close ≤ 7. The ring stayed a head-lined bilayer vesicle to 12 τ with bending off (censored); with bending on it ended at 7 τ.
  - **s_ε = 3:** n_close 14–15 within a few τ. The tails pack into over-dense cores (disk micelles) and the ring breaks by 2 τ, so the s_ε = 3 arms will likely be void.
  - Nothing in the plan, criteria or thresholds was changed because of this.

## Result — 2026-12-19 15:51 EST: no arm holds. The s_ε = 3 arms are void (core collapse); the s_ε = 2 vesicle survives 0–15 τ. Consequence branch: "no arm holds". result.json, media/
- **Hard checks:**
  - All 8 runs complete, 501 snapshots each. 4,008 ledger checks, 0 violations. Reactions off (bonds unchanged, 0 events). Analysis read-only.
  - The initial vesicle was detected at t = 0 in every run (109.4σ², head fraction 1.00). The follow agrees with compartments.track.
- **Core collapse** (max atoms within 1σ of any atom; void if > 7):
  - s_ε = 2: 7, 7, 7, 7 — at the limit, not over. In e2-bendoff-s1, n_close was 6 in 417 snapshots and 7 in 83. For reference, s_ε = 1 (exp-007b, post hoc) peaks at 6.
  - s_ε = 3: 15, 15, 17, 15, so both s_ε = 3 arms are **void**. The tails pack into over-dense disk cores within about 2–5 τ. The integrator residual reaches 0.06–0.10 kT/τ/atom with bending on (versus 0.003 at s_ε = 2).

| arm (s_ε, bending) | void? | survival, seeds 1 and 2 (primary) | any-lining lumen, last seen | lumen area while alive | originals in one cluster at 10 / 50 / 100 / 500 τ | ring thickness (σ) at 10 / 50 / 100 / 250 τ | ring radial order at 10 / 50 / 100 / 250 τ | holds |
|---|---|---|---|---|---|---|---|---|
| 2, off | no | 15, 2 τ | 15, 2 τ | 120–135σ² | 1.00 / 0.61 / 0.28 / 0.16 (s1) | 4.2 / 3.8 / 3.6 / 2.4 (s1) | 0.81 / 0.70 / 0.61 / 0.25 (s1) | no |
| 2, on | no | 7, 0 τ | 7, 3 τ | 115–129σ² | 0.53 / 0.41 / 0.29 / 0.18 (s1) | 4.2 / 4.0 / 4.0 / 2.2 (s1) | 0.86 / 0.76 / 0.64 / 0.24 (s1) | no |
| 3, off | **void** | 1, 1 τ | 1, 1 τ | 127–132σ² | 0.25 / 0.25 / 0.25 / 0.25 | 3.8 / 3.6 / 2.8 / 2.2 (s1) | 0.64 / 0.56 / 0.48 / 0.33 (s1) | void |
| 3, on | **void** | 0, 0 τ | 0, 0 τ | — | 0.28 / 0.28 / 0.28 / 0.28 | 3.8 / 3.4 / 3.0 / 1.4 (s1) | 0.63 / 0.53 / 0.50 / 0.22 (s1) | void |

- **Head fraction of the lumen lining at s_ε = 2:** 0.53–0.85 while the lumen exists (≥ 0.6 in all but 1 snapshot), versus 0.47–0.59 at s_ε = 1 (exp-007b). The lining stays head-lined; the vesicle does not fail by mixing.
- **Self-assembly:** no exploratory random-start runs were made, because no arm held (D1).
- **Final state, all arms:** micelles. s_ε = 2: 87–96 micelles, ≤ 1 free trimer, largest cluster 17–23. s_ε = 3: 113–121 dense disk micelles.

**What the frames show** (strip_*, final_*, summary.png):
- **s_ε = 2:** unlike exp-007b, the ring stays a clear bilayer — two head rows, tails in between, thickness about 4.2σ (5.0σ as built), radial order about 0.8–0.9.
  - The bilayer itself does not dissolve. Instead the ring **opens**: a pore forms at one point, the lumen joins the outside, and the vesicle is gone (2–15 τ).
  - The open ring is a C-shaped bilayer strip (still clear at 50 τ). It then breaks into shorter strips and finally into elongated and compact micelles over 100–250 τ.
  - Meanwhile the outside trimers form compact micelles within a few τ. By 500 τ the box is a micelle fluid with no free trimers.
  - Bending does not help (seed 2 with bending on lost the head-lined lumen at once).
- **s_ε = 3:** the ring has a lumen only up to t = 1 τ. It breaks into arcs by 2 τ, and the tails collapse into dense, round disk micelles with a head corona by 5–10 τ. The core-collapse check confirms over-packing (up to 17 atoms within 1σ). Void.

**Predictions:**
- "s_ε = 2 survives longer than s_ε = 1 but < 200 τ": **true** (2–15 τ versus 0 τ; any-lining lumen 2–15 τ versus 1–5 τ).
- "s_ε = 3 holds unless the core collapses": the core collapsed (void).

**Interpretation:**
- Stronger tail attraction fixes leaflet mixing: at s_ε = 2 the bilayer is real. But it does not make a closed 2D bilayer stable against opening and turning into micelles.
- With isotropic beads, the compact micelle stays the lower free-energy state at every ε that the A_r = 100 core can bear. The usable window ends between s_ε = 2 (n_close at the limit of 7) and 3 (collapse).
- Untested: whether a larger ring (lumen radius ≫ 6σ, less curvature stress) opens more slowly.

**Consequence (fixed in advance):** no arm holds. The orientation (Janus) law ADR is written next.

### D2 — 2026-12-19 15:52 EST: consequence on hold (main session)
"No arm holds → orientation law ADR next" is held pending a literature check. The failure mode (pore opening → micelles, with a real bilayer) suggests a 2D geometric limit that an orientation law may not change. Research note: docs/research/2026-12-19-2d-compartments.md (in progress).
