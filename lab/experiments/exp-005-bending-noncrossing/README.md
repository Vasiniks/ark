# exp-005: Does bending stiffness + non-crossing make compartments persist? (decides ADR-0017)

- Preregistered: 2026-12-19, before any implementation run · Spec: v0.2.3 + ADR-0017 candidate terms behind a flag · Oracle (CPU), with the engine only if needed for throughput · Detector: ADR-0016

## Question
With the ADR-0017 terms switched on, do random chemistries form compartments that persist far beyond the ≤ 5 τ floc pockets of v0.2.3?

## Part A — mechanism check (Track A, labelled existence probe, hand-designed)
- One type, valence 2, κ = 20 kT, ψ₀ = 150° (favouring 12-rings), strong bond formation (G₀ and pair energies chosen so that most atoms are bonded).
- N = 2,000, E condition (uniform T = 1), 200 τ, snapshots every 1 τ.
- Purpose: confirm the implementation can produce persistent closed rings at all. It is not evidence about random chemistry.
- **Pass:** at least 1 compartment track lives ≥ 50 τ.

## Part B — the test (Track B)
- The 120 exp-003 chemistries (seeds 1001–1120) under the drawn ADR-0017 terms (κ_t, ψ₀_t drawn with a separate Philox purpose id, so v0.2.3 draws are unchanged).
- Paired controls: the same chemistries with the terms off (κ = 0, no segment repulsion).
- N = 2,000, density 0.4, D condition (4 vents scaled to the box), 300 τ.
- Snapshots every 1 τ for the second half (lifetimes resolved at 1 τ).
- Throughput sets the platform: engine if ported, else oracle at about 1 h per run, split into batches.

## Measurements
Per run: compartment tracks (bond walls, 0.25σ, ≥ 20σ²), lifetime distribution, longest track, compartment-time, interior retention (the fraction of interior atoms at birth still inside after 20 τ), and crossing bonds on boundaries (should drop to about 0).

## Decision criterion (fixed now)
- **Accept ADR-0017 (→ spec v0.3)** if, in Part B, at least 3 of 120 chemistries have a compartment track ≥ 50 τ with the terms on, AND the number of such chemistries with the terms on exceeds that with the terms off (exact one-sided binomial test on discordant pairs, p < 0.01).
- **Reject** if Part A passes but Part B fails: the mechanism works, but random draws don't reach it, which is useful map information.
- **If Part A fails:** the implementation or mechanism is in doubt. Debug before Part B; that does not count as a rejection.

## Predictions (mine, recorded)
- Part A passes.
- Part B: 2–15 chemistries show tracks ≥ 50 τ; the controls 0–1.

## Deviations
### D1 — 2026-12-19 12:26 EST, before any Part A run: Part A choices left open by the plan
Fixed before the run (nothing about compartments had been measured with these settings):
- **Chemistry (Track A, labelled):** one type, valence 2, κ = 20 kT, ψ0 = 150°, as preregistered. Bond energy B = −8 kT, twice the §3.5 prior maximum B₁ = 4. Contact affinity ε = 0 (no contact attraction, so no v0.2.3-style floc pockets). No catalysis. G0 = 4 and G0s = 3 (spec defaults).
  - Rationale: Part A asks whether the geometry (bending + non-crossing) can hold closed rings, so bond chemistry must not be the limit. With B = −4, a single ring bond would break about every 120 τ (exp(−8) per attempt at ~25 attempts/τ). A 20-ring would then open about every 6 τ. With B = −8, the ring opens about every 300 τ.
  - The only measurement behind this choice: a 6 τ implementation probe at N = 2000 had about 1,600 bonds for 2,000 atoms (most atoms bonded).
- **Run:** density 0.4 (§9 default; L = 70.71), run seed 1, Δt = 0.001, 2×10⁵ steps, snapshots, metrics and ledger checks every 1 τ, 4 numba threads.
- **Analysis:** ADR-0016 detector (bond walls, 0.25σ, 8-connected, ≥ 20σ²), Jaccard ≥ 0.3 tracking.
  - Lifetime = number of consecutive snapshots × 1 τ, as in exp-004 A1. The span (last − first) is also reported.
  - Pass = at least 1 track with lifetime ≥ 50 τ in the law-on run.
- **Added, exploratory (not part of the criterion):** a flag-off twin with the same chemistry and seed (exp-005-A-off). It shows whether this Track A chemistry makes long-lived compartments without the law.
- **Expectation recorded now:** a regular 12-ring with σ bonds encloses about 11σ² (about 10σ² of empty grid cells), below the 20σ² detector minimum. Only rings of about 18 or more atoms can count. With unsigned angles, any even ring ≥ 12 can have zero bending energy (n₊ − n₋ = 12 turns of ±30°).
- **Implementation note (found while testing, 2026-12-19):** with ψ0 < 180° the bending term has a ridge at ψ = 180° (the force flips sign there). This raises the integrator residual R by 10–100× over v0.2.3 levels (κ = 20, ψ0 = 150°: about +0.5 kT/τ per atom at Δt = 0.001). There is no instability. R is booked in the ledger, and Δt is unchanged.

## Result, Part A — 2026-12-19 12:38 EST: FAIL (longest compartment track 36 τ < 50 τ); result-partA.json, media/partA_*.png
- **Hard checks:** 201 ledger checks per run, 0 violations (max error 6.5e-11); the detector stayed read-only.
- **Law on (the Part A run):** 9 compartment tracks. Lifetimes 36, 6, 4, 4, 3, 3, 2, 2, 1 τ (KM median 3 τ); none censored. The 36 τ track is one 24-atom ring with a median area of 33σ².
  - Compartments appear in 57 of 201 snapshots, at most 2 at once.
  - Crossing bonds on boundaries: 0 in 61 compartment-snapshots. Every compartment wall is a bonded cycle.
  - Crossing bond pairs in the whole box: 0 at every snapshot.
- **Why it fails:**
  - (a) Few large rings close. The system becomes long semi-stiff chains (1,868 bonds, 130 molecules). On average only about 32 atoms sit in closed rings, mostly of 10–14 atoms (below the 20σ² minimum, as expected in D1).
  - (b) The large rings that do close are opened by reactions. Of the 10 rings of ≥ 18 atoms that ended, 8 joined other atoms within 1 τ (a Swap with a chain end, i.e. ring–chain exchange at G0s = 3) and 2 broke open. The 36 τ ring ended by a Swap (chain end 476 took over ring bond 741–1993).
- **Exploratory law-off twin (same chemistry and seed):** 38 tracks, longest 49 τ. Many more rings, about 35% of atoms in rings, mostly triangles and small loops. Crossing bond pairs: mean 0.25 per snapshot. In this design the law did not help: it reduced ring closure.
- **Integrator residual:** R grows at +0.73 kT/τ per atom with the law on, vs +0.001 off. This is the ψ = 180° ridge of the unsigned-angle bending term (see D1 note). The ledger still closes because R is booked.
- **Consequence (per the plan):** Part A failed, so the implementation or mechanism is in doubt. Debug before Part B. This is not a rejection of ADR-0017.

## Amendment A1 — 2026-12-19 12:43 EST, after the Part A failure, before any rerun
Under the preregistered rule ("if Part A fails: debug before Part B; not a rejection"), Part A gets **one** corrected rerun, and its outcome is final for Part A.
- **Probe-design flaw (mine):** ψ₀ = 150° favours 12-rings of about 11σ², below the detector's 20σ² minimum (noted in D1 before the run). The rerun uses **ψ₀ = 165°**, favouring 24-rings of about 45σ². κ = 20, B = −8 and ε = 0 are unchanged.
- **Ring–chain exchange:** 8 of the 10 large rings that ended were opened by a Swap from a chain end. That is chemistry, not the geometry under test, so the Track A probe sets **G0s = 8** (from 3) to slow swaps by about e⁻⁵. G0 = 4 is unchanged.
- Everything else as in D1: N = 2000, E, 200 τ, snapshots every 1 τ, run seed 1. The law-off twin is rerun as an exploratory control.
- **Pass bar unchanged:** at least 1 track ≥ 50 τ with the law on.
- **If A1 fails:** ADR-0017 is recorded as *not demonstrated at mechanism level*, Part B is not run, and the next candidate (orientation/amphiphile, research rank #2) goes to a new ADR.
- **Known artifact, left alone on purpose:** the bending cusp at 180° inflates R (0.5–0.7 kT/τ per atom). It does not affect lifetime measurements, so the law form is not changed mid-experiment (ADR-0017 open point).

## Result, Part A1 — 2026-12-19 12:49 EST: FAIL (no compartment and no closed ring with the law on); result-partA1.json, media/partA1_*.png
- **Setup per Amendment A1:** ψ0 = 165°, G0s = 8, otherwise as D1. Runs exp-005-A1-on and exp-005-A1-off.
- **Hard checks:** 201 ledger checks per run, 0 violations (max error 8.9e-11); the detector stayed read-only.
- **Law on:** 0 compartment tracks and 0 compartment-snapshots. **No closed ring of any size formed in 200 τ** (rings ever: 0).
  - The system is stiff, nearly straight chains in aligned (nematic-like) domains: 1,862 bonds, 136 molecules, largest 51 atoms.
  - Swaps are suppressed as intended: 33 over the run (4,519 in Part A). There were 2,626 forms and 764 breaks.
  - Crossing bond pairs in the whole box: 0 at every snapshot.
- **Exploratory law-off twin:** 28 tracks, lifetimes 32, 30, 18, 15, 12, 7, 7, … τ (KM median 2 τ), none ≥ 50 τ; boundary rings of 10–47 atoms.
  - About 32% of atoms sit in rings, mostly triangles and small loops. Ten small rings lasted the whole run.
  - Two large rings (≥ 18 atoms) lasted 111 and 97 snapshots as rings, but their compartments split into tracks shorter than 50 τ (area dropping below 20σ², or Jaccard < 0.3).
  - Crossing bond pairs: mean 0.21 per snapshot; 0 on compartment boundaries.
- **Integrator residual:** R grows at +1.69 kT/τ per atom with the law on (Part A: 0.73), vs +0.0006 off.
- **Interpretation:** with κ = 20 the chains are too stiff to close into large rings by diffusion of their ends in 200 τ. ψ0 = 150° gave small rings; ψ0 = 165° gives none. The geometry the law favours is never reached kinetically from a random start.
- **Outcome under A1:** this rerun is final for Part A. ADR-0017 is recorded as **not demonstrated at mechanism level**; Part B is not run.
