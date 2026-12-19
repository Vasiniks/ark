# exp-007: Can v0.2.3 physics hold a bilayer vesicle at all? (Cooke-like amphiphile existence proof)

- Preregistered: 2026-12-19 14:10 EST, before any run · Spec v0.2.3 (+ the ADR-0017 bending term as an *exploratory arm only*) · Oracle · **Track A: hand-designed, labelled existence proof** (CLAUDE.md law 7)

## Why
The research note's rank-#2 route (amphiphiles) does not necessarily need a new orientation law. The Cooke–Kremer–Deserno model gets fluid bilayers from isotropic beads: a repulsive head, attractive tails with a broad attraction range, and a straightening spring. ARK's §3.2 form expresses this exactly:
- H type at θ = π/2 and T type at θ = 0 give ε_TT = +1.5, ε_HH = −1.5, ε_HT = 0;
- r_c = 2σ gives a broad attraction tail.

ADR-0005 says test whether the existing laws suffice before proposing a new one.

## Setup
- **Chemistry:** two types, H (θ = π/2) and T (θ = 0), ε₀ = 1.5 (§9). Molecules are prebuilt **H–T–T trimers** (bonds k_s = 40, r₀ = 1). Reactions are off (explicit p_att = 0 override), because this probes structure, not chemistry.
- **System:** 1,000 trimers (N = 3,000), random positions and orientations, uniform T = 1, Δt = 0.001.
- **Arms** (2 × 2 = 4 runs, plus seed replicates; see below):
  - **density** 0.2 or 0.4;
  - **bending** off (pure v0.2.3) or on (ADR-0017 code, Track A override: κ = 10 kT at the middle T, ψ₀ = π — a straightening spring as in Cooke; at ψ₀ = π there is no cusp, and no segment repulsion: A_s = 0).
- **Replicates:** run seeds 1–3 per arm, so 12 runs. Duration 500 τ, snapshots every 1 τ over 250–500 τ.

## Measurements
- **Vesicle detector:** ADR-0016 with atoms as walls at 0.25σ; exterior = largest region plus wrapping regions; enclosed empty regions ≥ 30σ².
  - A region counts as a **vesicle** if, in addition, at least 60% of the atoms on its boundary that face the interior are H. A head-lined lumen means a bilayer interior, not a tail-lined floc void.
  - Tracking: Jaccard ≥ 0.3. Lifetime = consecutive snapshots × 1 τ, censored at the window ends.
- **Bilayer order:** the fraction of trimers whose T–T axis is locally aligned with neighbours (2D nematic S₂ within 3σ) and whose head points away from the local tail density.
- **Cluster shapes:** micelle / strip / closed.
- **Media:** final frames of every run (heads and tails coloured) and the longest vesicle zoom.

## Criterion (fixed now)
- **Existence shown** in an arm if any run in that arm has a vesicle track ≥ 50 τ.
- **Predictions (mine):**
  - bending off: bilayer strips and micelles, vesicles unlikely (≤ 1 of 6 runs);
  - bending on: bilayers in all 6, vesicles in ≥ 1 run.
- **Hard checks:** invariants; detector read-only.

## Consequence (fixed now)
- **Vesicles with bending OFF:** compartments are reachable under v0.2.3; no new law needed. The question moves to chemistry: can random chemistries with reactions *make* amphiphiles? That leads to a Track B search for amphiphile-like molecules (in exp-003 data and new runs).
- **Vesicles only with bending ON (ψ₀ = π):** write a new ADR for a *straightening-only* bending law (ψ₀ = π fixed, κ drawn). That is distinct from the rejected ADR-0017 form.
- **Neither:** an orientation law (Janus anisotropy) becomes the next candidate ADR.

## Deviations
### D1 — 2026-12-19 14:18 EST, before any exp-007 run: choices the README left open
The only run so far was a 4-run, 12 τ pipeline smoke test (one seed per arm), since deleted.
- **Chemistry, Track A, labelled:**
  - Traits θ_H = π/2, θ_T = 0. ε_HT = 1.5·cos(π/2) = 9.2e-17, i.e. 0 to rounding, through the §3.2 formula.
  - φ = ψ = 0 for both types, which gives B = −4 on every bonded pair: a constant energy, since bonds never change. λ is irrelevant because reactions are off.
  - Valence: H 1, T 2.
  - Reactions are off through the explicit physics override p_att = 0, recorded in config.json. The analysis also checks that the final bonds equal the initial ones and that there are 0 events.
- **Initial state** (new option, RunConfig.init kind "linear", world.initial_molecules):
  - 1,000 straight H–T–T trimers with bond length r0 = 1σ, so U_bend = 0 at the start.
  - Placed by random sequential addition with Philox key (run seed, INIT), counters (2, m, a, 0) for the centre and (3, m, a, 0) for the orientation. An attempt is accepted only if every new atom is ≥ 1σ from all atoms already placed (no core overlap).
  - Atom ids: 3m = H, 3m+1 = middle T, 3m+2 = end T.
  - The default lattice initial state is unchanged.
- **Bending on:**
  - law_bend_noncross = True, Track A κ = (H 0, T 10), ψ0 = π, physics override A_s = 0.
  - Bending acts only at the middle T, the one atom with 2 bonds.
  - With A_s = 0 the segment terms are exactly zero, so they are now skipped. A test checks this stays bit-identical: the ADR-0017 zero-constants test still matches v0.2.3, and the R and ledger values of a probe were identical with and without the skip.
- **Runs:**
  - 500,000 steps; snapshots every 1,000 steps from step 250,000 to 500,000 inclusive (251).
  - Metrics and ledger every 1 τ; checkpoints every 50 τ.
  - Run ids exp-007-d<0.2|0.4>-bend<off|on>-s<1|2|3>.
  - Oracle, 8 worker processes with 1 numba thread each, launched detached with caffeinate.
- **Vesicle detector** (ark_oracle/amphi.py, read-only):
  - ADR-0016 detect with atoms_block = "all", atom_radius 0.5σ, spacing 0.25σ, 8-connectivity, min_area 30σ². Exterior = the largest region plus any wrapping regions.
  - **Interior-facing atoms of a region R:** an atom faces R iff the centre of at least one grid cell of R lies within d_face = 0.5σ + 1.5h = 0.875σ of the atom's centre (minimum image). The empty cells nearest a wall atom have centres between 0.5σ and 0.5σ + h√2 from it, so this picks out the first layer of atoms lining R.
    - Free molecules floating inside R also face it and count. This biases the test against vesicles (conservative).
  - **Head-lined:** H atoms / facing atoms ≥ 0.6. Only head-lined regions are tracked as vesicles.
  - **Tracking:** compartments.track (Jaccard ≥ 0.3, one-to-one chains; a split or merge starts a new track). Lifetime = number of consecutive snapshots in the track × 1 τ, censored at 250 and 500 τ (so 251 τ at most).
  - **Existence in an arm:** some run has a vesicle track ≥ 50 τ.
  - **Secondary:** tracks of all enclosed regions ≥ 30σ², whatever lines them, and the fraction of snapshots in which the exterior percolates.
- **Bilayer order**, per trimer m:
  - n_m = unit(x_midT − x_endT), the tail axis pointing to the head side. Neighbours are trimers whose middle T is within 3σ.
  - S₂(m) = mean over neighbours of cos 2(α_m − α_m′), so parallel and antiparallel both count as aligned.
  - d_m = mean minimum-image offset from x_midT(m) to the tail atoms of other trimers within 3σ.
  - **m is bilayer-ordered** iff it has ≥ 2 neighbours, S₂ ≥ 0.5 and n_m·d_m < 0 (its head points away from the local tail density).
  - **Bilayer order** = ordered fraction of the 1,000 trimers, reported per snapshot, as its mean over 250–500 τ and at 500 τ.
- **Cluster shapes:**
  - Two trimers are linked iff some tail atom of one is < 1.5σ from some tail atom of the other. Connected sets of ≥ 3 trimers are clusters; smaller sets are "free".
  - Each cluster is unwrapped by BFS; it "wraps" if a link closes inconsistently (a non-contractible loop). A = asphericity (λ1 − λ2)/(λ1 + λ2) of the gyration tensor of its atoms.
  - **Classes, first match wins:**
    - **closed:** some atom faces a head-lined region in the same snapshot;
    - **strip:** wraps, or A ≥ 0.5;
    - **micelle:** A < 0.5 and ≤ 25 trimers;
    - **aggregate:** A < 0.5 and > 25 trimers.
  - Reported as the fraction of trimers in each class (mean over the window) and as cluster counts at 500 τ.
- **Media:**
  - final_<arm>-s<seed>.png: the 500 τ snapshot of every run. Heads vermillion, tails blue, head-lined regions tinted green, other enclosed regions ≥ 30σ² tinted yellow.
  - longest_vesicle_zoom.png, if any vesicle track exists, at the middle snapshot of the longest track.
  - summary.png.
- **Prediction tallies** are counted per run (6 runs per bending level), as in the README.

## Result — 2026-12-19 14:47 EST: no vesicle in any arm (0 of 12 runs). Both predictions on bending fail: off 0/6 (≤ 1 predicted, which holds), on 0/6 (≥ 1 predicted, which fails). Consequence branch: "neither". result.json, media/
- **Hard checks:** all 12 runs complete, 251 snapshots each. 6,012 ledger checks, 0 violations. Bonds at 500 τ equal the initial bonds, with 0 reaction events. The detector, order and cluster code stayed read-only (sha256 around 3,012 calls and of every snapshot file).
- **Integrator residual R:** 0.0015–0.0018 kT/τ/atom at density 0.2 with bending off, up to 0.0036–0.0039 at 0.4 with bending on.
- **Energy:** U changes by < 2% between 250 and 500 τ. The structures are statistically stationary.

| arm (density, bending) | runs with vesicle track ≥ 50 τ | head-lined snapshots | enclosed ≥ 30σ² (snapshots per run) | bilayer order (mean per run) | trimers: micelle / strip / aggregate / closed / free (window mean) | largest cluster at 500 τ |
|---|---|---|---|---|---|---|
| 0.2, off | 0/3 | 0 | 0, 0, 0 | 0.090, 0.090, 0.089 | 0.36 / 0.30 / 0 / 0 / 0.33 | 11, 14, 13 |
| 0.2, on | 0/3 | 0 | 0, 0, 0 | 0.144, 0.143, 0.142 | 0.40 / 0.29 / 0 / 0 / 0.32 | 13, 12, 15 |
| 0.4, off | 0/3 | 0 | 11, 10, 8 | 0.090, 0.089, 0.090 | 0.40 / 0.47 / 0.01 / 0 / 0.11 | 45, 27, 39 |
| 0.4, on | 0/3 | 0 | 7, 1, 12 | 0.170, 0.166, 0.168 | 0.46 / 0.44 / 0.01 / 0 / 0.10 | 30, 25, 27 |

**Existence is shown in no arm.** Not a single snapshot in the 12 runs has a head-lined region.

**Enclosed regions (post hoc; descriptive only, not preregistered):**
- At density 0.4 there were 51 enclosed regions ≥ 30σ² (30–71σ²). Each lasted exactly 1 snapshot.
- Their lining is about one-third heads: head fraction 0.26–0.43, median about 0.35, close to the overall 1/3. They are voids between touching micelles, not lumens (media/enclosed_region_zoom.png).
- At density 0.2 there were none.

**What the frames show** (I looked at all 12 final frames and two zooms):
- Every run is a fluid of small 2D micelles: 3–15 trimers, tails packed in a core, heads around it. Median cluster size is 4–8 trimers. Elongated micelles ("strips" in the classifier) have a median of 4–8 trimers; none wraps the box.
- About a third of the trimers are free at density 0.2, and about a tenth at 0.4.
- At density 0.4, micelles touch and form transient branched clusters of up to 45 trimers (media/largest_cluster_zoom.png). These are chains of micelle cores joined at their tails, not bilayer sheets.
- No frame contains a bilayer stretch longer than a few molecules.
- Bending (κ = 10, ψ0 = π) straightens the trimers and raises the bilayer-order score from about 0.09 to 0.14–0.17. This is more parallel packing inside micelles; the morphology does not change.

**Interpretation (a hypothesis, not tested here):**
- With §3.2 and θ_H = π/2, the heads repel each other (ε_HH = −1.5) out to r_c = 2σ, while tails attract at ~1σ.
- Each trimer is therefore cone-shaped: a large effective head on a thin tail. That favours high-curvature micelles over flat bilayers.
- The Cooke model differs on exactly this point: purely steric, slightly smaller heads. Its bilayers also rely on a tuned attraction range and strength (w_c ≈ 1.5σ at kT/ε ≈ 1), which this test did not scan.
- Within §3.2 (with θ_T = 0), the only way to remove the head–head repulsion is θ_H = 3π/4, which gives ε_HH = 0 and ε_HT = −1.06. That is a less cone-shaped amphiphile. It was not run.

**Consequence (fixed in advance):** the "neither" branch applies. An orientation law (Janus anisotropy) becomes the next candidate ADR.
- Caveat for that decision: this result shows that one §3.2-expressible Cooke-like design fails. It does not show that every such design fails. The θ_H = 3π/4 variant is the obvious untested alternative.
