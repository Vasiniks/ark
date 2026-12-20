# ADR-0019: Prior constants for kinetically persistent bonds (REJECTED)

- Date: 2026-12-19 · Status: **rejected** (2026-12-19, exp-009), spec stays v0.2.3; was proposed, decided by exp-009 · Builds on ADR-0018 and exp-008
- **Problem:** exp-008 shows covalent ring lifetime τ ≈ e^{|B_min|+G₀}/(2kn), k ≈ 38/τ. Under the §3.5 prior (B₁ = 4, G₀ = 4) no bond exceeds 8 kT, so no ring of n ≈ 20 can last more than about 10 τ. That rules out persistent covalent compartments in every random chemistry (exp-006).

## Candidate change (constants only; no new law)
Raise one or both §9 constants:
- **B₁** (bond-energy scale): 4 → 8. This changes thermodynamics: stronger bonds and more bonding.
- **G₀ / G₀ₛ** (intrinsic barriers): 4/3 → 7/6. This changes kinetics only; equilibrium is untouched. All uncatalysed chemistry becomes about e³ ≈ 20× slower, so catalysis (λ ≤ κ₀ = 3) becomes kinetically decisive. That is a feature: emergent kinetic control.

## Trade-off to measure
Persistence versus turnover. Evolution later needs chemistry that still changes. Selection criterion in exp-009.

## Decision rule
- Adopt the smallest change in exp-009 that makes ≥ 20% of random chemistries ring-persistent while keeping median bond turnover ≥ 1 Break per 100 bonds per τ.
- If none qualifies, reject, and keep the rule as Track A knowledge.

## Outcome (2026-12-19)
- **exp-009 result:** ring-persistent fraction base 0/48, G 0/48, B 1/48, BG 3/48. Every arm clears the turnover floor; none reaches 20%. **Rejected under the preregistered rule.**
- **Ember review:** docs/reviews/2026-12-19-exp-009.md, verdict **agree**. The reviewer recomputed the fractions and medians from result.json.
- **What we learned (post hoc):**
  - Swap accounts for about half or more of bond loss.
  - A 20-ring that lasts 100 τ needs a bond-loss rate of about 5·10⁻⁴ per bond per τ. That is far below any chemistry's median.
  - So persistent rings need *contrast*: ring bonds several kT stronger or slower than typical bonds. Uniform scaling cannot give contrast.
- **Follow-up the reviewer proposed: not run.** The proposal was to suppress Swap at the BG constants, about 2 h. We decline: whatever it showed, we would not adopt it.
  - Swap is the only move that lets one bond's energy pay for another (ADR-0009). It is the coupling that metabolism needs.
  - docs/STRATEGY.md names weak coupling to the drive as the likely bottleneck.
  - So "rings persist once Swap is slowed" would not be adopted. And exp-008 already confirms the arithmetic.
- **Value-of-information gate (ADR-0020):** both outcomes lead to the same action, so the experiment is not run.
- **Covalent-ring route:** parked under the STRATEGY kill rule (exp-004, exp-006, exp-009). It reopens if a mechanism for bond-strength contrast appears, for example catalysed or templated bonds.
