# exp-007b: Can v0.2.3 *hold* a pre-built vesicle, and do neutral-head amphiphiles self-assemble one?

- Preregistered: 2026-12-19 14:48 EST, before any run · Spec v0.2.3 (+ ADR-0017 bending code as an arm: κ = 10, ψ₀ = π, A_s = 0) · Oracle · **Track A, labelled existence proof** · follows exp-007 (micelles only)

## Why
exp-007's head type (θ_H = π/2) made heads repel each other out to 2σ. That gives cone-shaped molecules, which favour micelles. Two open questions remain before any new law (ADR-0005):
- (i) Is a bilayer vesicle *mechanically stable* under v0.2.3 at all? That is separate from self-assembly kinetics.
- (ii) Do neutral-head trimers (θ_H = 3π/4: ε_HH = 0, ε_HT = −1.06, ε_TT = +1.5) self-assemble bilayers or vesicles?

## Setup (shared)
- Trimers H–T–T as in exp-007: reactions off (p_att = 0), bonds B = −4, k_s = 40.
- N = 3,000 (1,000 trimers), density 0.4, uniform T = 1, Δt = 0.001, 500 τ.
- Snapshots every 1 τ over the **whole** run (stability is measured from t = 0).
- Bending arms: off / on (κ = 10 at the middle T, ψ₀ = π).

## Arms
- **P (pre-assembled vesicle):**
  - Geometry: a 2D bilayer ring with lumen radius ≈ 6σ. Inner-leaflet heads point into the lumen, outer-leaflet heads point out, tails meet at the bilayer mid-line, spacing about 1σ along each leaflet (exact counts recorded in Deviations).
  - The remaining trimers are placed randomly outside.
  - θ_H ∈ {π/2, 3π/4} × bending {off, on} × run seeds {1, 2}: 8 runs.
- **R (random start, neutral heads):** θ_H = 3π/4 × bending {off, on} × seeds {1, 2}: 4 runs.

## Measurements
- The exp-007 vesicle detector: atoms as walls at 0.25σ, ≥ 30σ², head-lined lumen ≥ 60% H among interior-facing atoms, Jaccard tracking.
- For P: the **survival time** of the initial vesicle (from t = 0 until its track ends); lumen area over time; fraction of the original membrane trimers still in the wall.
- For R: as in exp-007, plus the bilayer order and cluster classes.
- Final frames and time-lapse strips for every P run.

## Criteria (fixed now)
- **Holdable:** a P arm counts as holding a vesicle if both seeds keep the initial vesicle track ≥ 200 τ.
- **Self-assembles:** an R arm counts if any run has a vesicle track ≥ 50 τ.

## Predictions (mine)
- P at θ_H = 3π/4 holds (bending on: yes; off: uncertain).
- P at θ_H = π/2 does not hold (it breaks into micelles within 100 τ).
- R at θ_H = 3π/4 gives bilayer fragments but no vesicle in 500 τ.

## Consequence (fixed now)
- **Some P arm holds:** v0.2.3 can support compartments, so the bottleneck is assembly or chemistry, not a missing law. Next would be routes to assembly (longer runs, drive) and a Track B amphiphile search. No orientation ADR yet.
- **No P arm holds:** the orientation (Janus) law ADR is written next.

## Deviations
### D1 — 2026-12-19 14:54 EST, before the exp-007b runs: choices the README left open
- **Chemistry:** as exp-007 (Track A, labelled; φ = ψ = 0 so B = −4; valence H 1, T 2; p_att = 0), with θ_T = 0 and θ_H = π/2 or 3π/4.
  - θ_H = 3π/4 gives ε_HH = −2.8e-16 (0 to rounding), ε_HT = −1.0607, ε_TT = +1.5.
- **Pre-built vesicle** (world.vesicle_ring, RunConfig.init kind "vesicle"), centred at the box centre (L/2, L/2), L = 86.60σ:
  - **Inner leaflet:** 40 radial trimers at angles 2πk/40. Heads at r = 6.5σ (the empty lumen to the heads' surface has radius 6.0σ), tails at 7.5 and 8.5σ. Head spacing 1.021σ.
  - **Outer leaflet:** 59 radial trimers at angles 2π(k + ½)/59. Tails at 9.5 and 10.5σ, heads at 11.5σ. Innermost tail spacing 1.012σ, head spacing 1.225σ.
  - Count per leaflet n = floor(2π·r_min/1σ), with r_min the leaflet's innermost bead radius. No two atoms are closer than 1σ; bonded atoms are exactly 1σ apart.
  - The leaflets' tail ends are 1σ apart radially at the mid-line r = 9σ. Every trimer is straight, so U_bend = 0 at t = 0.
  - 99 membrane trimers (atom ids 0–296: molecule m has atoms 3m (H), 3m+1, 3m+2). Molecules 0–39 are the inner leaflet, 40–98 the outer.
- **Remaining 901 trimers:** placed by the exp-007 random sequential addition (same Philox counters, molecule index m ≥ 99). Every atom is ≥ 1σ from all atoms placed so far and > 13.0σ from the box centre (outer radius 12.0σ + 1σ), so the lumen starts empty.
- **t = 0 check:**
  - The frame was rendered and inspected: a closed two-leaflet ring, heads lining the lumen and the outside, random trimers outside.
  - The exp-007 detector finds exactly one region: area 109.4σ², head fraction 1.00, a vesicle.
- **R arms:** the exp-007 random start (RunConfig.init kind "linear").
- **Runs:**
  - 500,000 steps; snapshots every 1,000 steps from step 0 (501 snapshots).
  - Ledger and metrics every 1 τ; checkpoints every 50 τ.
  - Run ids exp-007b-<P|R>-th<pi2|3pi4>-bend<off|on>-s<1|2>.
  - 8 single-thread workers, detached with caffeinate.
- **Survival of the initial vesicle (primary):**
  - The initial vesicle is followed from the t = 0 region by the exp-007 rules: head-lined regions only, continued while the one-to-one Jaccard ≥ 0.3 match of compartments.track holds.
  - Survival time = the last snapshot time at which the followed vesicle is present (0 if it is gone at t = 1 τ). It is censored if still present at 500 τ.
  - **A P arm holds** iff both seeds have a survival time ≥ 200 τ.
  - The follow is checked against compartments.track (same end step).
- **Lumen area over time:** the area of the followed region per snapshot.
- **"Original membrane trimers still in the wall":**
  - Wall = the trimers with an atom facing the followed region (exp-007 facing rule), plus every trimer in their tail-contact clusters (links < 1.5σ).
  - Reported as the fraction of the 99 original trimers in the wall, while the followed region exists.
  - A track-free companion is also reported: the largest fraction of the 99 originals found in any single cluster.
- **Secondary measure, added because of the smoke test below:**
  - "Initial lumen" = the same follow applied to all enclosed regions ≥ 30σ², whatever their lining. Its survival, area, head fraction and wall fraction are reported alongside.
  - Reason: in an intact but loosely packed head row (spacing about 1σ plus thermal motion), the empty cells reach between the heads and touch the tails behind them. The ≥ 60% head criterion can then fail before the structure has come apart. The secondary separates "lumen lost" from "lining looks mixed". **The primary criterion is unchanged.**
- **Smoke test** (before this D1; pipeline check, 12 τ, seed 1, all 6 arms, deleted). Stated here because it already shows the P-arm outcome:
  - In all four P arms the t = 0 vesicle failed the head-lined test at t = 1 τ (head fraction 0.49–0.59, area 128–134σ²).
  - The enclosed lumen lasted 1–5 τ, and the ring broke into micelle-like clumps by about 6 τ.
  - Nothing in the plan, the criteria or the code thresholds was changed because of this; only the secondary measure above was added.
- **R arms:** analysed as in exp-007 (vesicle tracks ≥ 50 τ; bilayer order and cluster classes as defined in exp-007 D1).
- **Media:**
  - strip_<run>.png for the P runs: frames at t = 0, 10, 50, 100, 250 and 500 τ, in a 40σ window centred on the last known lumen centroid.
  - final_<run>.png for all 12 runs, plus summary.png.

## Result — 2026-12-19 15:24 EST: no P arm holds a vesicle (survival 0 τ in all 8 P runs); no R arm self-assembles one (0/4). Consequence branch: "no P arm holds". result.json, media/
- **Hard checks:**
  - All 12 runs complete, 501 snapshots each. 6,012 ledger checks, 0 violations.
  - No reactions: bonds at 500 τ equal those at t = 0, with 0 events.
  - Analysis read-only (sha256 around 6,012 snapshot analyses and of every snapshot file).
  - The initial vesicle was detected at t = 0 in all 8 P runs (109.4σ², head fraction 1.00). The follow agrees with compartments.track.
  - Integrator residual R: 0.0023–0.0037 kT/τ/atom.

**Initial vesicle survival, P arms:**

| P arm (θ_H, bending) | survival, seeds 1 and 2 (primary) | lumen of any lining, last seen (D1 secondary) | lumen head fraction at 1 τ | originals in one cluster: < 50% / < 25% at | originals in one cluster at 500 τ | holds |
|---|---|---|---|---|---|---|
| π/2, off | 0, 0 τ | 1, 1 τ | 0.51, 0.47 | 4, 3 / 8, 11 τ | 0.05, 0.07 | no |
| π/2, on | 0, 0 τ | 1, 1 τ | 0.49, 0.48 | 6, 3 / 12, 13 τ | 0.08, 0.14 | no |
| 3π/4, off | 0, 0 τ | 5, 2 τ | 0.59, 0.59 | 6, 4 / 11, 12 τ | 0.06, 0.09 | no |
| 3π/4, on | 0, 0 τ | 5, 2 τ | 0.52, 0.54 | 7, 2 / 9, 11 τ | 0.10, 0.07 | no |

- **Lumen area while it exists:** 109σ² at t = 0, then 122–134σ² (the lumen swells as the head row loosens), then gone.
- **Original trimers in the lumen wall:** 1.00 for as long as the lumen exists. The ring does not lose molecules first; it loses its order and then breaks.

**R arms (θ_H = 3π/4, random start):**
- 0/4 runs with a vesicle track ≥ 50 τ. 0 head-lined snapshots.
- Bilayer order 0.110 (off) and 0.178 (on), the same as exp-007 and the P arms after breakup.
- Trimers by class (window mean): micelle 0.48 / 0.56, strip 0.40 / 0.33, free 0.12 / 0.11. Largest cluster at 500 τ: 17–24 trimers.

**What the frames show:**
- early_strip_* (post hoc: the preregistered strip times 0/10/50/100/250/500 τ miss the breakup), strip_*, final_*.
- Within 1 τ the ring keeps its outline, but both head rows dissolve: heads drift into the tail layer and tails reach the lumen. The membrane becomes a thick annulus of mixed beads (head fraction of the lining about 0.5).
- **θ_H = π/2:** the annulus breaches within 2 τ.
- **θ_H = 3π/4:** a mixed-lined lumen survives until 2–5 τ.
- By 8–10 τ the ring has broken into micelle-sized clumps along its old circle. By 50 τ no trace remains, and the whole box is the same micellar fluid as exp-007 and the R arms: compact micelles of about 5–20 trimers, short elongated micelles, about 11% free trimers.
- **Bending:** it makes the molecules straighter (order score 0.17–0.18 vs 0.09–0.11) but does not slow the breakup.

**Predictions:**
- "P at θ_H = 3π/4 holds": **false** for both bending levels.
- "P at θ_H = π/2 does not hold (micelles within 100 τ)": **true** (within about 10 τ).
- "R at θ_H = 3π/4: bilayer fragments, no vesicle": no vesicle, true. But no bilayer fragments either — only micelles.

**Interpretation:**
- exp-007's diagnosis — head–head repulsion makes the molecules cone-shaped, which favours micelles — is **not supported**. With neutral heads (ε_HH = 0) the trimers still form micelles, and a pre-built bilayer still breaks within about 10 τ.
- The more likely reason (not tested): with ε of 1–1.5 kT between isotropic beads and two-bead tails, head/tail segregation is too weak at T = 1 to keep two ordered leaflets. Within 1 τ, thermal motion (diffusion of about 1σ) mixes the head rows into the tail layer, and the mixed annulus has no reason to stay a ring rather than become micelles.
- **Caveat:** the pre-built ring was not relaxed (inner-leaflet tails splay to 1.3σ spacing). But it fell apart into micelles rather than annealing into a tighter bilayer, and the R arms reach the same micellar state from random starts.

**Consequence (fixed in advance):** no P arm holds. The orientation (Janus) law ADR is written next.

### D2 — 2026-12-19 15:25 EST: next step reordered (main session)
The fixed consequence ("no P arm holds → orientation law ADR next") is deferred by one cheap test, exp-007c (attraction strength). An orientation law with the same ε ≤ 1.5 kT could fail for the reason exp-007b suggests, and a constant change is more minimal than a new law (ADR-0005). If exp-007c also fails, the orientation ADR follows.
