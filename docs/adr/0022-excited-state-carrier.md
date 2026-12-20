# ADR-0022: Excited-state energy carrier (spec v0.3) — ACCEPTED WITH LIMITS

- Date: 2026-12-20 · Status: **accepted with limits (2026-12-20)**, after exp-012b. Spec: docs/spec/spec-v0.3.md. Acceptance review: docs/reviews/2026-12-20-adr-0022-acceptance.md.
- Oracle implementation: commit 8a53b81, 208 tests passing. Oracle-level Ember review: docs/reviews/2026-12-20-adr-0022-oracle.md, **accept with changes**. R1, R2 and R4 are applied here; R3 and R5 are test changes.
- Ember review of the design: docs/reviews/2026-12-20-adr-0022.md, **agree with changes**. R1 (catalysed decay loop → Λ̂ = max for coupled moves), R2 (CHEM group 4), R3 (N_b definition) and R4 (ledger over cycles) applied. The R1 fix was re-checked by the reviewer.
- Evidence that it is needed (ADR-0005):
  - exp-010b: the drive reaches ℓ = 0.81σ.
  - exp-012a: no constants change reaches ℓ_S = 4.7σ, and catalysis limits carrier lifetime.
  - ADR-0021 Outcome lists requirements R-x1 to R-x4.

## The law, in one paragraph
Every atom has an internal state e ∈ {0, 1}, ground or excited. Type t has an excitation energy E*_t > 0, drawn like every other chemistry constant. The total energy is U + Σᵢ eᵢ·E*_{tᵢ}. A new, separate attempt channel per atom does two things:
- it flips the atom's state on its own (**flip**);
- or it flips the state while forming or breaking a bond with a neighbour (**coupled**): an excited atom pays its E* into making a bond, or breaking a bond excites an atom.

Both moves use the §6.4 Metropolis-with-barrier rule. Flips have a fixed, **uncatalysed** barrier G_x. Coupled moves have barrier max(0, G_x − Λ̂), where Λ̂ is the λ of the **single best** catalyst nearby (a max, not the §6.3 sum). They are catalysed by the §3.4 table, but a crowd of weak catalysts cannot saturate them. Nothing else changes. Excitation does not alter forces, contact energies or bond energies.

## Draft spec text (v0.3, additions to v0.2.3)
- **§2.5** Atom i carries eᵢ ∈ {0, 1}. Initial state: all ground. eᵢ never affects forces (§4.3).
- **§3.6** Excitation energy E*_t = E*_lo + (E*_hi − E*_lo)·u for Track B, with u = u53(w0, w1) from the CHEM stream at counter **(group 4, t, 0, 0)** (review R2).
  - Groups 0–3 are the v0.2 draws and are frozen, so every existing chemistry seed keeps its v0.2 K, traits, valences, fractions and ε, B, λ tables. A test checks those tables hash identically to v0.2.3 at the same seed.
  - Track A may set E*_t directly.
- **§4.4** U_total = U + Σᵢ eᵢ E*_{tᵢ}. The ledger identity §8.3 uses U_total.
- **§6.7 Excitation channel.** It runs after the §6.2 sweep in every step. Atoms are visited in an order set by its own permutation (purpose XORDER, counter (step, i)). A visited atom b attempts with probability p_x = k_att·Δt; the rate is the same as §6.2, so there is no new rate constant. A fair coin (purpose XKIND) chooses:
  - **Flip:** e_b → 1 − e_b. ΔE = ±E*_{t_b}. Barrier G‡ = G_x, **not lowered by catalysis**. T = T(x_b).
  - **Coupled:** pick j from N_b, the same neighbour list and pick rule as §6.2, using purpose XPICK. N_b is all atoms within r_react of b, by position only. It is recomputed at each visit, includes bonded atoms, and is sorted by index. A coupled move changes neither positions nor N_b, so |N_b| and the pick probability are the same in both directions (review R3).
    - If b and j are **not bonded** and **b is excited**: Form b–j and set e_b = 0. Requires both below valence and r_bj < r_react. ΔE = ΔE_Form − E*_{t_b}.
    - ΔE_Form and ΔE_Break are exactly the §6.5 terms, plus any active candidate-law bond term (ADR-0017 bend extra) computed as for plain Form/Break (oracle review R1).
    - If b and j **are bonded** and **b is ground**: Break b–j and set e_b = 1. ΔE = ΔE_Break + E*_{t_b}.
    - Otherwise: reject (null rule).
    - Barrier G‡ = max(0, G_x − Λ̂(b, j)), where **Λ̂(b, j) = max over catalysts c within r_cat of the b–j midpoint of λ_{t_c}(t_b, t_j)**. That is the single best catalyst, not the §6.3 sum. Participants are excluded, as in §6.3. Λ̂ depends only on positions and types, so forward and reverse share the barrier. T = T(midpoint).
    - **Lower bound (oracle review R2):** G‡ ≥ G_x − κ₀ = 7 (A1; was 5 at G_x = 8) holds for Track B, where λ ≤ κ₀. Track A tables may set λ > κ₀, and the barrier can then clamp to 0.
    - *Why max, not sum (review R1):* with the §6.3 sum, a crowd of weakly aligned atoms in a dense cluster clamps the barrier to 0. The carrier is then spent on a coupled Form and dissipated by a plain Break, which is a catalysed decay loop. exp-012a A8 shows that sum-saturation is what limits carrier lifetime. With the max, a coupled move is faster than a flip by at most e^{κ₀} = e³ ≈ 20, and only next to one specifically aligned catalyst. The lowest coupled barrier is G_x − κ₀ = 7 (A1).
  - Acceptance follows §6.4 (purpose XACCEPT).
  - **Proposal symmetry.** Only b changes internal state, and b's visit proposes both directions with the same probabilities: same coin, same N_b, same pick. Positions do not change during the channel. So detailed balance holds exactly at uniform T. The reverse of a coupled Form from (b*, j) is the coupled Break from (b–j, b ground), proposed through b's visit.
- **§6.8 Nesting.** With p_x = 0 the dynamics are exactly v0.2.3, bit for bit. This is a test.
- **§8.2 addition.** Flip heat is booked at T(x_b); coupled heat is booked at T(midpoint). A coupled Form followed by a plain Break nets −E* as heat, in two bookings, **if positions do not change in between**. Otherwise the spring, non-bonded and any candidate-law terms differ between the two events, and the motion heat in between closes the balance. The identity that must hold is the §8.3 identity on **U_total** (oracle review R4). The ledger identity on U_total must close over such cycles; this is a test (review R4).
- **§9 new constants:**

  | Symbol | Value | Meaning |
  |---|---|---|
  | G_x | **10** (A1; was 8) | flip barrier, and the uncatalysed coupled barrier |
  | E*_lo, E*_hi | 3, 7 | prior range of excitation energy (kT₀) |

- **§10.1** New purpose ids: XORDER = 11, XPROPOSE = 12, XKIND = 13, XPICK = 14, XACCEPT = 15. Id 10 is BEND, from the ADR-0017 candidate, and is never reused.
- **§10.3** The engine runs the channel with the same spatial colouring as §6.2. A coupled move touches b and j, both within r_react, so the same colouring constraint holds.

## Why these choices (and how they map to the requirements)
- **R-x1: decay is immune to catalysis.** It holds fully for flips (no Λ term).
  - **It holds partially for the coupled-then-break loop.** That loop (coupled Form, then a plain Break of the new bond) needs a specifically aligned catalyst for the b–j bond. Its barrier is ≥ G_x − κ₀ = 7, and a crowd of weak catalysts cannot lower it further (Λ̂ is a max).
  - An excited atom's loss rate through this loop is at most 50 · e^{−7} ≈ 0.046/τ, and only when *every* neighbour is a perfectly catalysed valid partner. In typical bulk most neighbours are unaligned, at barrier 10. (Values at G_x = 10, A1.)
  - This is the residual catalysed loss. It is also how a carrier is *used* (R-x4), so it cannot be removed without removing use. **It is measured, not assumed:** validation step 4b and exp-012b split carrier loss into flip and coupled.
- **R-x2: bulk lifetime.**
  - The flip decay rate at T₀ is k_att · ½ · e^{−G_x} = 100 · 0.5 · e^{−10} ≈ 0.0023/τ, so τ_flip ≈ 440 τ.
  - **Including coupled loss** (A1), τ_eff ≈ 315 τ with no catalysts and ≈ 71 τ with 20% catalysts. That gives ℓ ≈ 17σ and 8σ for a free atom (D ≈ 0.9), both ≥ ℓ_S.
  - The original G_x = 8 figures (τ_x ≈ 60 τ, ℓ ≈ 7.7σ) omitted coupled loss; see A1.
  - Carriers inside slow clusters travel less. That is measured, not assumed.
- **R-x3: fast loading in the vent.**
  - The excitation rate at T_v = 3 is 50·e^{−(G_x + E*)/3}: 0.66/τ at E* = 3 and 0.17/τ at E* = 7 (G_x = 10). Either is fast against a vent residence time of ≈ 60 τ.
  - The stationary excited fraction is 1/(1 + e^{E*/T}):
    - at T_v = 3: 0.27 for E* = 3, 0.09 for E* = 7;
    - at T₀: 0.047 for E* = 3, 0.0009 for E* = 7.
  - That is a large disequilibrium, carried by the atom itself.
  - G_x is the same barrier that slows decay. The vent wins through T in the exponent, not by lowering a barrier.
- **R-x4: specific use.**
  - Coupled Form converts E* into bond energy. ΔE = B_ab − E* (plus spring and non-bonded terms), so a carrier with E* ≥ B_ab can pay for an endergonic bond (B > 0). That is ATP-like driving of uphill chemistry.
  - Catalysts (the §3.4 table) decide where and for which bonds this happens. No new table is needed.
- **Minimality.**
  - One state bit, one drawn constant per type, two global constants, and one channel with two moves.
  - No change to forces, tables or existing moves. p_x = 0 recovers v0.2.3 exactly.
- **Rejected alternatives:**
  - **(i) Excitation changes the atom's bond angle φ.** This gives implicit coupling with no coupled move. But every bonded atom's flip then changes several bond energies at once, so flip energetics depend on the environment, and use is not catalyst-specific. It is harder to test, and R-x4 is weaker.
  - **(ii) Excitation transfer i* + j → i + j*.** Not needed for reach: diffusion carries the carrier. Left out by ADR-0005.
  - **(iii) Coupled moves inside the §6.2 channel.** This would change v0.2.3 kinetics through the coin. A separate channel nests exactly.

## Risks
- **Clusters.** 90% of v0.2.3 chemistries form clusters. A carrier atom inside a cluster moves with the cluster, and its reach may be short. The Track A proof uses a mobile carrier type. Track B measures how often reach is achieved.
- **Spending in vents.** If catalysed coupled Forms are abundant in the vent, carriers are spent before leaving. That gives local driving again, but now by a slower route. This is measured.
- **The thermophoretic 1/T density** (§5.2) is unchanged.

## Validation plan (before acceptance; oracle first)
1. **Nesting:** p_x = 0 gives final hashes identical to v0.2.3.
2. **Detailed balance with enumerated states** (a 2–4 atom system at uniform T). The §6.2 sweep and the excitation channel run interleaved, and bonded atoms are included in N_b. The reviewer's 2-atom enumeration already gives per-visit kernel violation 0 and a stationary composition to < 2e-16.
   - the stationary joint distribution of (bonds, e) matches Boltzmann on U_total, within the existing TVD tolerance;
   - coupled forward and reverse acceptance-ratio identities hold.
3. **Dead universe** (exp-001 style, uniform T): the excited fraction per type → 1/(1 + e^{E*/T}). No net flux in any channel. Ledger closure uses U_total.
4. **Rate checks:**
   - (a) The flip decay rate at T₀ is k_att·½·e^{−G_x}, unaffected by placing catalysts nearby.
   - (b) **Catalysed-loss test:** in a dead universe with a high density of aligned and of weakly aligned catalysts, measure the carrier lifetime τ_x against catalyst density. It must follow the Λ̂ (max) prediction and must not saturate with crowd size.
   - (c) The coupled rate is lowered by Λ̂ as specified.
5. **Engine port:** statistical agreement with the oracle (§10.6), and observation-only extension of the reaction histogram (excitation flux by distance).
6. **exp-012b**, Track A existence proof: a designed chemistry with a mobile carrier type and an endergonic target bond whose Form is catalysed far from the vents.
   - Measure reach of the excitation flux with the exp-010b pipeline, extended by E*·(excite − decay).
   - Measure the driven formation of the target bond against distance.
   - Preregistered separately.
7. Then Track B with runs of ≥ 5000 τ (exp-010b long-run modifier).

## Amendment A1 (2026-12-20, pre-data): G_x = 8 → 10
**Trigger.** Reviewing the exp-012b preregistration (docs/reviews/2026-12-20-exp-012b.md) showed that the R-x2 estimate above counted only flips. Coupled moves are a second loss channel, active wherever an acceptor neighbour is within r_react:
- attempts: ½ · k_att = 50/τ, times the fraction of valid partners, about 0.4 at density 0.4;
- acceptance: e^{−G‡}, with G‡ = G_x if no catalyst is aligned and G_x − κ₀ next to one.

**Arithmetic.** Excited-carrier loss rate, for a mobile carrier at density 0.4 with D ≈ 0.9:

| G_x | Catalyst share | Flip loss (/τ) | Coupled loss (/τ) | τ_eff | ℓ = √(D·τ_eff) |
|---|---|---|---|---|---|
| 8 | none | 0.0168 | 20·e⁻⁸ = 0.0067 | 42 τ | 6.2σ |
| 8 | 20% (P(C in r_cat) = 0.63) | 0.0168 | 20·(0.63e⁻⁵ + 0.37e⁻⁸) = 0.087 | 9.7 τ | 3.0σ |
| 10 | none | 0.0023 | 0.0009 | 315 τ | 17σ |
| 10 | 20% | 0.0023 | 20·(0.63e⁻⁷ + 0.37e⁻¹⁰) = 0.0118 | 71 τ | 8.0σ |

So R-x2 (ℓ ≥ ℓ_S in the bulk) fails at G_x = 8 in any chemistry where the carrier is actually used. At G_x = 10 it holds with a margin of about 1.7× even with dense catalysts.

**Checks at G_x = 10:**
- **R-x3, vent loading at T_v = 3:** 50·e^{−(10+E*)/3} = 0.34/τ for E* = 5 and 0.17/τ for E* = 7. Both are fast against a vent residence of about 60 τ. Decay in the vent is 50·e^{−10/3} = 1.8/τ.
- **Use at a catalyst site:** 20·e^{−7} ≈ 0.018/τ per excited carrier. It is slow but nonzero. Use is concentrated where catalysts are, and catalysts make it 20× faster than elsewhere.
- **Cost:** carriers equilibrate in hundreds of τ. Runs of ≥ 5000 τ are already required by the exp-010b modifier.

**Decision:** G_x = 10 in §9. This is set before any vented law-on run. Ember re-review: **A1 accepted**; R6 (update the §9 table, R-x1/R-x2/R-x3 numbers and the lower bound to 7) is applied.
- G_x is a physical constant (like G₀), not a drawn chemistry constant, so law 7 is not engaged.
- The validation tests use explicit G_x values and the formula, so they remain valid. Code defaults change from 8 to 10.

## Outcome (2026-12-20): accepted with limits
- **exp-012b** (Track A, designed carrier X / acceptor A / catalyst C 20%, G_x = 10):
  - The preregistered total-energy reach is 0.65σ (row 3, sub-case 3a). The bond channel, 78% of the source, relaxes at the vent edge.
  - D1 component re-analysis, defined before it was computed: **carrier channel ℓ_x = 7.10σ [6.42, 7.84]**. The excess excited fraction e-folds over 7.42σ [6.58, 8.16], and G1 passes.
  - Bulk τ_eff = 101 τ [93, 109], with 22% flip loss and 78% coupled loss. D_X = 0.65 σ²/τ.
  - P_far = 0.15 [0.09, 0.22] of vent energy is released beyond 4.7σ, almost all of it through carriers. At v0.2.3 the reach was 0.8σ.
- **Requirements:** R-x1 to R-x4 are met (review).
- **Limits** (review R1):
  - Reach without *detectable standing use*: the X–A product excess at 5–15σ is null. Its lifetime is about 1 τ, because catalysis is symmetric and the plain Break of an endergonic bond next to C has a barrier of 1.
  - **Use flux is detected (D2):** net coupled X–A Form − Break beyond 4.7σ is 4.41e-5 per X per τ [3.56e-5, 5.34e-5], with the null twin at 0. So the stated limit is **use without storage**.
  - Kinetic *storage* of used energy is an open question for exp-012c.
- **Next:**
  - exp-012b D2 (use flux, from existing data).
  - Then exp-012c: Track B reach and organisation at ≥ 5000 τ. The H_x/H_b split and P_far are decision-relevant (review R4), with 200 τ bootstrap blocks.
