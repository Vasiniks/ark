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
(none yet)
