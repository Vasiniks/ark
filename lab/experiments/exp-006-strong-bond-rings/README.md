# exp-006: Do persistent rings need only a strong-bond / weak-contact regime? (no new law)

- Preregistered: 2026-12-19 12:50 EST, before any run · Spec v0.2.3 (no law change) · Oracle (CPU) · Track: A′ (labelled prior-edge scan: random chemistries with globally rescaled energies)

## Motivation
In exp-005 the law-off twins (v0.2.3 physics, bond energy B = −8, contact affinity ε = 0) closed rings of ≥ 18 atoms lasting about 100 τ. The §3.5 prior draws |B| ≤ B₁ = 4 with ε₀ = 1.5, a regime where exp-003/004 found only momentary floc pockets. If ring persistence is a matter of regime, the next move is a prior revision (ADR-0004), not a new law (ADR-0005).

## Setup
- 24 random chemistries, seeds 1001–1024 (the same draws as exp-003).
- Four energy scalings applied to every drawn constant:
  - s_B ∈ {1, 2}: multiplies all bond energies B_ab;
  - s_ε ∈ {1, 0}: multiplies all contact affinities ε_ab.
  - 24 × 4 = 96 runs. (s_B = 1, s_ε = 1) is plain v0.2.3.
- N = 2,000, density 0.4, E condition (uniform T = 1; equilibrium question first), Δt = 0.001, 300 τ.
- Snapshots every 1 τ in the second half (150–300 τ). Run seed 1, one thread per run.

## Measurements
- **Primary: ring persistence, area-free.** For each snapshot, take the bond-graph cycles of length ≥ 18 (from a minimum cycle basis, restricted to chordless cycles). A ring is *the same ring* while its exact bond set is intact. Its lifetime is the number of consecutive snapshots × 1 τ, censored at the window end.
- **Secondary:** ADR-0016 compartment tracks (bond walls, 0.25σ, ≥ 20σ²); interior occupancy of persistent rings (atoms strictly inside the ring polygon); fraction of bonded atoms; molecule sizes.

## Pass / predictions
- A chemistry is **ring-persistent** if it has at least 1 ring of length ≥ 18 with lifetime ≥ 50 τ.
- **H1:** ring-persistent fraction at (s_B = 2, s_ε = 0) ≥ 25% of the 24 chemistries.
- **H2:** ring-persistent fraction at (1, 1), plain v0.2.3, ≤ 5% (≤ 1 of 24).
- **H3 (exploratory, no threshold):** which factor matters more, judged by the ring-persistent counts at (2, 1) and (1, 0).
- **Hard checks:** invariants in every run; detector and ring tracker read-only.

## Consequence (fixed now)
If H1 and H2 both hold, I write an ADR proposing a prior revision (wider bond-energy range and/or lower contact affinity), to be tested as a Track B sweep, not adopted directly. If H1 fails, strong bonds alone don't give persistent rings, and the amphiphile route (research rank #2) becomes the next candidate.

## Deviations
### D1 — 2026-12-19 12:57 EST, before any exp-006 run: choices the plan left open
Only an 8-run, 12 τ smoke test of the pipeline was run (2 seeds × 4 conditions, deleted; no ring ≥ 18 appeared in it).
- **Scalings:** RunConfig.scale_B and scale_eps multiply the drawn B_ab and ε_ab tables after the §3.5 draw, in Simulation. Catalysis λ, valences and type fractions are unchanged. The scalings are recorded in config.json.
  - At 1.0 the multiplication is skipped. A test checks the v0.2.3 state hash (s = 1 is bit-identical).
  - s_B = 2 gives |B_ab| ≤ 8; s_ε = 0 gives ε_ab = 0.
- **Snapshot window:** steps 150,000 to 300,000 inclusive, every 1,000 steps (151 snapshots). This uses RunConfig.snapshot_start, a new option.
- **Ring set (ark_oracle/rings.py):** a minimum cycle basis per biconnected block of the bond graph's 2-core (Horton's algorithm, deterministic tie-breaking), keeping cycles of length ≥ 18.
  - Chordlessness is verified (MCB cycles are isometric, so 0 chorded cycles are expected).
  - Cycles with nonzero winding on the torus are excluded and counted separately.
  - Known limits:
    - Equal-length alternatives in a polycyclic block can swap, which ends a track with no bond broken.
    - A large loop that is the sum of shorter cycles (e.g. the outer boundary of a ladder) is not reported.
- **Lifetime:** consecutive snapshots × 1 τ. A track present at 150 τ is left-censored; one present at 300 τ is right-censored. Censored tracks count with their observed lifetime (a lower bound), so the longest observable lifetime is 151 τ.
  - **Ring-persistent chemistry (per condition):** some track with ≥ 50 consecutive snapshots.
  - **H1 held** iff ≥ 6 of 24 at (2, 0). **H2 held** iff ≤ 1 of 24 at (1, 1).
- **Interior occupancy:** atoms not on the ring with a periodic image strictly inside the unwrapped ring polygon (even–odd rule). For each persistent ring it is reported as the mean over the ring's snapshots, with the mean polygon area.
- **Secondary:** ADR-0016 compartments in the same window. Tracks are matched by Jaccard ≥ 0.3; lifetime = n_snapshots × 1 τ. Reported: chemistries with a compartment track ≥ 50 τ.
- **Also reported:** bonded-atom fraction and molecule sizes (means over the window snapshots), and the integrator residual R.
- **Intervals:** Wilson score 95%.
- **Platform:** oracle, 8 worker processes with 1 numba thread each, launched detached. Checkpoints every 50 τ. Run ids exp-006-c<seed>-B<s_B>-e<s_ε>.

## Result — 2026-12-19 14:08 EST: H1 did not hold (0/24 at s_B = 2, s_ε = 0); H2 held (0/24 at 1, 1); H3: 0 vs 0. result.json, media/
- **Hard checks:** all 96 runs complete. 28,896 ledger checks, 0 violations. The ring tracker and detector stayed read-only (sha256 around 14,496 calls and of every snapshot file). Every run has 151 snapshots (150–300 τ). 0 chorded basis cycles.
- **Ring-persistent chemistries** (some ring ≥ 18 atoms with lifetime ≥ 50 τ), with Wilson 95%:

| (s_B, s_ε) | persistent | Wilson 95% | chemistries with any ring ≥ 18 | ring tracks | tracks ≥ 10 τ | tracks ≥ 20 τ | longest |
|---|---|---|---|---|---|---|---|
| (1, 1) v0.2.3 | 0/24 | 0–14% | 15 | 887 | 0 | 0 | 2 τ |
| (2, 1) | 0/24 | 0–14% | 19 | 5,998 | 18 | 5 (3 chemistries) | 26 τ |
| (1, 0) | 0/24 | 0–14% | 11 | 299 | 0 | 0 | 3 τ |
| (2, 0) | 0/24 | 0–14% | 18 | 1,732 | 24 | 3 (3 chemistries) | 35 τ |

- **Lifetime quantiles** (median / 90% / 99% / max, τ): (1, 1) 1 / 1 / 1 / 2; (2, 1) 1 / 2 / 5 / 26; (1, 0) 1 / 1 / 2 / 3; (2, 0) 1 / 3 / 11 / 35.
- **Ring lengths:** median 20–21 atoms in every condition. The maximum is 45 at (1, 1) and 176–192 at s_B = 2. Wrapping cycles: 17 at (2, 1), 4 at (2, 0), 0 otherwise.
- **How ring tracks ended:** a ring bond broke in 88–98% of ended tracks per condition. "Bonds intact, basis changed" (the tracker limit in D1) accounts for 1–11%; of the 39 tracks ≥ 10 τ it ended 3. The null result is not a tracker artefact.
- **Longest rings and interior occupancy:**
  - 35 τ: 18-ring, c1014 at (2, 0), 2.0 atoms inside, 15σ²
  - 30 τ: 20-ring, c1006 at (2, 0), 2.0 inside, 16σ²
  - 29 τ: 20-ring, c1008 at (2, 0), 12 inside, 27σ²
  - 26 τ: 24-ring, c1006 at (2, 1), 5 inside, 25σ²
  - No ring reached 50 τ, so there is no persistent-ring occupancy to report.
- **Secondary (ADR-0016 compartments):** no chemistry has a compartment track ≥ 50 τ in any condition. Longest tracks: 2 τ (1, 1), 35 τ (2, 1, c1020), 7 τ (1, 0), 22 τ (2, 0). Compartment-snapshots: 24 / 750 / 39 / 757.
- **Bonded-atom fraction and largest molecule:**
  - Bonded fraction: 0.80 at s_B = 1, 0.86 at s_B = 2.
  - Largest molecule (mean): 56 (1, 1), 134 (2, 1), 42 (1, 0), 109 (2, 0); maximum 1,755 atoms at (2, 1).
- **Integrator residual:** R/τ per atom 0.0015–0.0032 (v0.2.3 level).
- **H3 (exploratory):** the counts are 0 vs 0. The secondary statistics all point the same way: bond strength matters and contact affinity hardly does. s_B = 2 multiplies ring tracks 6–7× and gives every track ≥ 10 τ; s_ε = 0 alone reduces rings.
- **Interpretation:** doubling bond energies makes large rings common, but they still break within about 35 τ. In random chemistries only some type pairs bond strongly (B_ab ∈ [−8, 8] at s_B = 2), and mixed valences give branched, polycyclic molecules whose rings contain weak bonds. The exp-005 law-off rings (one valence-2 type, every bond at B = −8) are not reproduced by the prior at its edges.
- **Consequence (fixed in advance):** H1 failed, so strong bonds alone don't give persistent rings in random chemistries. The amphiphile route (research rank #2) becomes the next candidate.

### D2 — 2026-12-19 14:09 EST, recorded after the results: post-hoc diagnostics (counts unaffected)
- Added after seeing the data: a classification of how each ring track ended (a bond broke vs a cycle-basis switch). It is used only to check that the null result is not a tracker artefact (88–98% of ends were real bond breaks).
- The Wilson interval returns exactly 0 as its lower bound at k = 0; a plotting clamp handles a tiny negative rounding value. Neither changes any count or verdict.
