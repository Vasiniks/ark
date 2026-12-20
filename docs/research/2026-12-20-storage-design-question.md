# Storage design question (2026-12-20)

Status: **open question, not an ADR.** This is the row 5 action from exp-012c.

Ember review: **agree with changes** (docs/reviews/2026-12-20-storage-design-question.md). R1–R3, R6 and R7 are applied below. R4 and R5 are carried to the ADR.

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

**The structural point.** For an uphill product (energy above its unbonded partners), the downhill Break barrier under §6.3 is max(0, G₀ − Λ) ≤ G₀ = 4. **Lifetime arithmetic (corrected per R6).** A given bond receives Break attempts at about k_att · ½ (pair-move coin) · 2 (either end can propose) / |N_b|. Here |N_b| is about 2–5 neighbours within r_react, which gives about 20–50 per τ. So the lifetime is at most about e^{G₀}/(20–50) ≈ 1–3 τ at G₀ = 4, and shorter next to catalysts; exp-012b observed about 1 τ.

Persistence for about 1000 τ needs a break barrier of about ln(1000 · 30) ≈ 10 kT that **survives catalyst-rich regions**. v0.3 has exactly one such barrier: G_x, on atoms, not on bonds.

**Loopholes ruled out (R7).**
- Swap's barrier is max(0, G₀ₛ − ·) ≤ 3.
- A multi-bond molecule fragments at the sum of its bond rates, so it is less persistent, not more.
- Excitation is stored on atoms. Once spent in a coupled Form, the product bond decays over the G₀ ≤ 4 path; exp-012b/c showed use flux with no standing excess.

## Options (my candidates; the review should add or remove)
- **A. Drawn per-pair base barrier.** G₀(a, b) ~ U[G_lo, G_hi] from the chemistry seed (for example [2, 12]), replacing the constant 4. Keep the §6.3 sum.
  - Pro: smallest change. Generic chemistry: real reactions differ in kinetic barrier, and the constant is drawn (law 7). The coupled channel (G‡ 7–10) can make bonds whose ground-state path (G₀(a, b) − Λ) is slower, which gives a hot-to-cold ratchet with every step in detailed balance.
  - Con: exp-012a predicts that the sum clamps high G₀ in clusters, so storage may only appear in dilute regions. All v0.2.3 Track B results change, because v0.4 would not nest v0.2.3 unless G_lo = G_hi = 4.
- **B. A plus bounded catalysis.** Form/Break also use the single-best-catalyst Λ̂ (as in the v0.3 coupled channel). Then G‡ ≥ G₀(a, b) − κ₀ everywhere.
  - Pro: storage is robust in clusters. It also unifies the two catalysis rules.
  - Con: a core-law change that alters all equilibrium kinetics. Earlier maps (exp-003) would have to be redone for v0.4. Two changes at once.
- **F. A plus capped catalysis (R3).** Λ_eff = min(Λ, κ₀) for Form/Break.
  - Below κ₀ this is identical to the §6.3 sum. Above κ₀ it has the same bound as v0.3's coupled channel (Λ̂ ≤ κ₀), so it adds no new constant.
  - It changes v0.2.3 kinetics only where the sum exceeds κ₀. That is a smaller change than B.
- **C. Bond-level excitation.** The excited state can sit on a bond (e on a bond), with uncatalysed decay at G_x.
  - Pro: reuses a law that is already validated.
  - Con: more state and more law. The energy is still not in "structure" in the useful sense.
- **D. No law change.** Record "drive without storage" as where v0.3 stops on the ladder, a mapped negative, and turn to other open items: the §3.5 prior review and the N = 10⁵ cross-check.

## A cheap check before choosing (reanalysis, no new runs): exp-012d
Whether a cap on catalysis (B or F) is needed depends on how often the §6.3 sum exceeds what a single catalyst can do (κ₀) in the bulk. This is preregistered as **exp-012d** (lab/experiments/exp-012d-lambda-census/README.md). The summary below is not the rule; the README is.

**Statistic.** Λ(i, j) per §6.3, at far-zone (d ≥ ℓ_S) bonded pairs, in the 100 late-window snapshots of each exp-012c D run. For each chemistry, take the 90th percentile p90. Pool as a weighted median with the exp-012c weights. Candidate pairs (all pairs within r_react) and the near and vent zones are reported descriptively.

**Inputs (R2).** Snapshots hold positions and bonds only (pos_N.f32, bonds_N.i32). Types are per atom and constant (final_state/types.i32). The λ table comes from the chemistry seed (oracle Chemistry), and the vent geometry from config.json. Λ is computed with the oracle's cell-list `catalysis_pair`, not O(N²).

**Thresholds are anchored to κ₀** (= 3, the largest single-catalyst effect), not to a G₀ range that doesn't exist yet:
- p90 ≤ κ₀: the sum already behaves like a bounded single catalyst for 90% of far pairs, and a cap would rarely act. → Option A (no cap).
- p90 ≥ 2κ₀: the sum often exceeds any single catalyst by a factor of 2 or more, which is the exp-012a clamp. → A cap is needed: F, with B as the alternative, decided in the ADR.
- Otherwise: A and F are both carried into the Track A proof, side by side.

## What would come next
Draft an ADR for the chosen option, with an Ember review. Per R4, G₀(a, b) is drawn from a new CHEM group 5, groups 0–4 are frozen (hash test), and the ADR includes a spec v0.4-draft nesting note. Per R5, the §3.5 prior review can run in parallel, and N = 10⁵ waits until a storage proof shows organisation. Then a Track A existence proof: a designed chemistry with one high-G₀ endergonic pair that the coupled channel can make. Only after that, a Track B check. Each step is preregistered, with a decision table.

## Questions for the reviewer
1. Is the structural point right? Is there storage in v0.3 that I am missing, for example in Swap-mediated rearrangements, multi-bond molecules, or excited atoms held in clusters?
2. Are A–D the right candidates? Is any of them "biology programmed in", or a violation of laws 3 and 7?
3. Is the Λ reanalysis the right discriminating step? Is anything cheaper or more decisive?
4. Is D, stopping v0.3 here as a mapped boundary, actually higher in value of information than adding a law?
