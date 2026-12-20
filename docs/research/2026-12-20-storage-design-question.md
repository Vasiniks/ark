# Storage design question (2026-12-20)

Status: **open question, not an ADR.** This is the row 5 action from exp-012c. It goes to an Ember review before any ADR is drafted (ADR-0020).

## The question
Spec v0.3 carries vent energy about 10σ into the bulk and spends it there. Nothing it makes persists. **What is the smallest change to the laws that lets spent energy persist in structure?** The change must keep laws 1–7: detailed balance, no free energy, constants drawn rather than tuned, and nothing biological.

## Evidence
| Source | Finding |
|---|---|
| exp-010b | v0.2.3 drive reach ℓ = 0.81σ. Energy held in bonds relaxes in about 1 τ (G₀ = 4). |
| exp-009 / ADR-0019 (rejected) | Raising B₁ or G₀ *uniformly* cannot give the contrast that persistent structures need. |
| exp-012a / ADR-0021 (a), rejected | G₀ 4 → 8 with catalysis (A8) leaves carrier lifetime at 0.97× base. Without the catalysis increase (B8) lifetime is 3.2×, not the e⁴ ≈ 55× a pure barrier would give, because the **§6.3 catalytic sum clamps barriers in dense clusters** (Λ ≥ G₀ → G‡ = 0). |
| ADR-0022 + A1 (v0.3) | The excited state lives 100–400 τ because its barrier G_x = 10 is uncatalysed, and its coupled channel uses only the single best catalyst (Λ̂ ≤ κ₀ = 3, so G‡ ≥ 7). |
| exp-012b (Track A) | Use at distance is detected. The endergonic product X–A breaks back in about 1 τ, so there is no standing excess. |
| exp-012c (Track B) | ℓ_x 9.77σ [8.49, 11.01]; U_far 1.0e-5 per atom per τ, > 0 in 8/8; organisation 0/8, with far-zone bonds per atom and ΣB within ±0.6% (detectable from 0.1–1.4%). |

**The structural point.** For an uphill product (energy above its unbonded partners), the downhill Break barrier under §6.3 is max(0, G₀ − Λ) ≤ G₀ = 4. Its lifetime is at most about e^{G₀}/k_att ≈ 0.5 τ per attempt, and shorter next to catalysts. Persistence for about 1000 τ needs a break barrier of ln(1000 · k_att · τ) ≈ 11.5 kT that **survives catalyst-rich regions**. v0.3 has exactly one such barrier: G_x, on atoms, not on bonds.

## Options (my candidates; the review should add or remove)
- **A. Drawn per-pair base barrier.** G₀(a, b) ~ U[G_lo, G_hi] from the chemistry seed (for example [2, 12]), replacing the constant 4. Keep the §6.3 sum.
  - Pro: smallest change. Generic chemistry: real reactions differ in kinetic barrier, and the constant is drawn (law 7). The coupled channel (G‡ 7–10) can make bonds whose ground-state path (G₀(a, b) − Λ) is slower, which gives a hot-to-cold ratchet with every step in detailed balance.
  - Con: exp-012a predicts that the sum clamps high G₀ in clusters, so storage may only appear in dilute regions. All v0.2.3 Track B results change, because v0.4 would not nest v0.2.3 unless G_lo = G_hi = 4.
- **B. A plus bounded catalysis.** Form/Break also use the single-best-catalyst Λ̂ (as in the v0.3 coupled channel). Then G‡ ≥ G₀(a, b) − κ₀ everywhere.
  - Pro: storage is robust in clusters. It also unifies the two catalysis rules.
  - Con: a core-law change that alters all equilibrium kinetics. Earlier maps (exp-003) would have to be redone for v0.4. Two changes at once.
- **C. Bond-level excitation.** The excited state can sit on a bond (e on a bond), with uncatalysed decay at G_x.
  - Pro: reuses a law that is already validated.
  - Con: more state and more law. The energy is still not in "structure" in the useful sense.
- **D. No law change.** Record "drive without storage" as where v0.3 stops on the ladder, a mapped negative, and turn to other open items: the §3.5 prior review and the N = 10⁵ cross-check.

## A cheap check before choosing (reanalysis, no new runs)
Whether A suffices or B is needed depends on how often Λ ≥ G₀(a, b) for pairs that could store energy in the far bulk. The exp-012c runs saved 100 late snapshots per run (positions and bonds). From them, compute the distribution of the §6.3 catalytic sum Λ at bonded pairs, and at candidate pairs within r_b, in the far zone, per stratum.
- If Λ is mostly well below about 7 in the far bulk, the clamp is not binding there, and A is enough.
- If a large fraction has Λ ≥ 8–10, A will fail in clusters and B (or C) is needed.

This is about a minute of compute per run, and it decides between A and B before any ADR.

## What would come next
Draft an ADR for the chosen option, with an Ember review. Then a Track A existence proof: a designed chemistry with one high-G₀ endergonic pair that the coupled channel can make. Only after that, a Track B check. Each step is preregistered, with a decision table.

## Questions for the reviewer
1. Is the structural point right? Is there storage in v0.3 that I am missing, for example in Swap-mediated rearrangements, multi-bond molecules, or excited atoms held in clusters?
2. Are A–D the right candidates? Is any of them "biology programmed in", or a violation of laws 3 and 7?
3. Is the Λ reanalysis the right discriminating step? Is anything cheaper or more decisive?
4. Is D, stopping v0.3 here as a mapped boundary, actually higher in value of information than adding a law?
