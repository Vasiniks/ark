# ADR-0023: Kinetic locks — drawn per-pair bond barriers (spec v0.4) — ACCEPTED, arm A

- Date: 2026-12-20 · Status: **accepted (arm A)**, 2026-12-20, on exp-012e row 2 (see Outcome). It was proposed earlier the same day, pending oracle tests and a Track A storage proof with two arms, A and F.
- Result review: docs/reviews/2026-12-20-exp-012e-result.md, **accept row 2 with changes**. R1–R4 are applied.
- Ember design review: docs/reviews/2026-12-20-adr-0023.md, **agree with changes**. R1–R7 are applied below.
- Evidence that a law is needed (ADR-0005):
  - exp-012c (row 5): v0.3 delivers energy about 10σ into the bulk and uses it there (U_far 1e-5 per atom per τ), but organisation is 0/8 at 5000 τ.
  - docs/research/2026-12-20-storage-design-question.md and its review: **no bond in v0.3 can persist.** An uphill product breaks back over ≤ G₀ = 4, which takes about 1–3 τ. Swap and multi-bond loopholes are ruled out.
  - Persistence of about 1000 τ needs a break barrier of about 10 kT that survives catalysis.
  - exp-012d: the far-zone §6.3 sum is heavy-tailed. The median Λ is ≈ 0, but 3–29% of bonded pairs have Λ ≥ κ₀. Whether a cap is needed is therefore left to the Track A proof (row 3).
- Not chosen:
  - B (single-best catalyst for every Form/Break): a larger core change.
  - C (excitation on bonds): more state.
  - D (stop at v0.3): stays the fallback if this ADR is rejected.
  - Direct per-pair draws, G₀(a, b) ~ U[G_lo, G_hi] for each unordered pair (R6).
    - That is O(K²) independent draws, against O(K) traits here.
    - The spec's pattern is "traits → tables through formulas" (§3.2–3.4).
    - The angle form correlates the locks of pairs that share a type, which a chemistry should have.
    - It also reuses §3.4's specificity form, so it adds no new functional shape.

## The law, in one paragraph
Real reactions differ in how hard they are to start, not only in how much energy they release. In v0.3 every bond has the same kinetic barrier, G₀ = 4. Under this law each type gets one more drawn angle, the **kinetic angle** χ_t. A pair whose angles line up gets a **higher** Form/Break barrier, by the same cos⁸ specificity rule that §3.4 uses for catalysis. So a minority of bonds (about 10% of type pairs) become **kinetically locked**: slow to form and slow to break by ordinary thermal chemistry.
- The excitation channel of v0.3 keeps its own barrier (G_x − Λ̂). So an excited carrier can form or break a locked bond far faster than ground-state chemistry can, much as light opens reactions that are thermally forbidden.
- Energy spent forming a locked endergonic bond then stays there, for about e^{G₀(a,b)}/30 τ.
- Nothing else changes. Forces, energies, the ledger and detailed balance are untouched: a barrier depends only on types and positions, and a move and its reverse share it.

## Draft spec text (v0.4-draft, additions to v0.3)
- **§3.1 addition.** Type t also has a kinetic angle χ_t ∈ [0, 2π).
  - Track B draws χ_t = 2π·u, with u = u53(w0, w1) from the CHEM stream at counter **(group 5, t, 0, 0)**.
  - Groups 0–4 are frozen. A test checks that the v0.3 ε, B, λ and E* tables hash identically at the same seed.
  - Track A may set χ_t, or the G₀ table, directly.
- **§3.7 Kinetic lock.** ΔG_ab = G₁ · max(0, cos(χ_a + χ_b))⁸, and G₀(a, b) = G₀ + ΔG_ab.
  - The lock is symmetric in a and b. For a uniform angle sum, P(ΔG ≥ ⅔·G₁) = P(cos x ≥ (2/3)^{1/8} = 0.951) = 2·arccos(0.951)/2π = 0.101 (R6).
- **§6.3 change.**
  - Form/Break: G‡ = max(0, G₀(a, b) − Λ_eff(i, j)).
  - Swap (a–b + c → a + b–c): G‡ = max(0, G₀ₛ + max(ΔG_ab, ΔG_bc) − (Λ_eff(a, b) + Λ_eff(b, c))/2).
    - *Why the lock enters Swap:* without it, a locked a–b would be broken by Swap over G₀ₛ = 3, which bypasses the lock entirely. Using the max over the broken bond and the formed bond keeps the barrier symmetric under reversal, since the reverse Swap breaks b–c and forms a–b. So detailed balance holds.
  - **Arm A:** Λ_eff = Λ, the §6.3 sum, unchanged.
  - **Arm F:** Λ_eff = min(Λ, κ₀), so one crowd of catalysts can do no more than one perfectly aligned catalyst (as with Λ̂ in §6.7).
  - Which arm becomes the law is decided by the Track A proof. Only one is adopted.
- **§6.7 unchanged.** The coupled barrier stays max(0, G_x − Λ̂). It does not depend on G₀(a, b): the excitation channel is the route around a lock.
- **§9 new constant:** G₁ = **9 = G_x + κ₀ − G₀**.
  - This is not tuned. It is the value at which the most locked bond (G₀(a, b) = 13), sitting next to one perfectly aligned catalyst (−κ₀), keeps a barrier equal to G_x, the barrier that already gives the carrier its 100–400 τ life.
  - Lifetimes against ordinary Break, at 20–50 Break attempts per bond per τ (R4: k_att · ½ coin · 2 ends / |N_b|, with |N_b| ≈ 2–5): e^{13}/(20–50) ≈ 0.9–2.2e4 τ at most; e^{10}/(20–50) ≈ 440–1100 τ next to one aligned catalyst.
- **§6.9 Nesting.** With G₁ = 0 and arm A, the dynamics are exactly v0.3, bit for bit. This is a test.
  - All v0.2.3 and v0.3 results remain valid as the G₁ = 0 special case.
  - Arm F does not nest v0.3 wherever Λ > κ₀. If F is adopted, v0.4 is a new kinetics, and every earlier Track B result keeps its v0.2.3 or v0.3 label. None are silently pooled with v0.4 (ADR-0021 Consequences, R7).

**Ledger and energy (R7).** No energy term changes: U_b = B_ab + spring, and the §8.2 bookings and the §8.3 identity on U_total are as in v0.3. G₀(a, b) enters only G‡, never U.

## Known limits (R1, R2)
- **Arm A leaks in the catalyst tail (R1).** Under the §6.3 sum, a locked bond whose Λ is high is not locked. exp-012e confirmed this: with 20% catalyst, arm A gives S(100) = 0.06 and arm F gives 0.67. At the measured Track B tail (4% catalyst), both arms store.
  - Break: 13 − Λ. At Λ = 8 that is 5, giving about 5 τ.
  - Swap: 12 − mean Λ. A mean Λ of 8 gives 4, about 2 τ.
  - exp-012d puts 0.5–8% of far bonded pairs at Λ ≥ 2κ₀.
  - Arm F caps each Λ at κ₀, which gives Break ≥ 10 and Swap ≥ 9 everywhere.
  - Whether the tail matters for storage is exactly what the Track A arms measure. The Track A proof records Λ at every tracked locked bond.
- **A carrier weaker than the bond (E* < B) stores weakly and briefly (R2; wording corrected after exp-012e).**
  - A coupled Form of X–A is then uphill by B − E*, so the reverse coupled Break is downhill over only G_x − Λ̂ ∈ [7, 10].
  - Only the atom whose state changes attempts a coupled move, so a coupled Break gets about 50/|N_b| attempts per τ, half the plain-Break rate (oracle note 4).
  - The product therefore lasts e^{7..10}/(10–25) ≈ 44–2200 τ, and it returns its energy to a carrier. The oracle's M9 measures 21.9 τ at |N_b| = 1, Λ̂ = κ₀.
  - The lifetime depends on Λ̂: about 44–110 τ next to an aligned catalyst, and about 900–2200 τ with no catalyst nearby. The first draft said "does not store", which is true only of the catalysed end.
  - exp-012e measured the control (B_XA = 6, E* = 5, arm F) in a gas with few catalysts. Persistence was S(100) = 0.63 [0.59, 0.67], close to the ≈ 0.7 obtained by averaging over the measured catalyst census. The D − E stock was 0.0085 per far X (z 6.9), about 6× below the E* ≥ B arm F.
  - That is not a ledger problem: the cycle closes on U_total. It is a kinetic limit.
  - In Track B, with E* ~ U[3, 7] and B ∈ [−4, 4], it affects the strongly endergonic pairs.
  - The Track A proof uses E*_X ≥ B_XA, with an E* < B control.

## Why this should give storage (predictions, to be tested)
1. **Endergonic locked pairs (B_ab > 0, ΔG_ab large)** are the storage case. About 5% of type pairs (10% locked × 50% endergonic) qualify, so drawn chemistries with K = 3–8 have about 0.3–1.8 such pairs on average, and many have none.
   - Formation: the ordinary route costs ΔE + G₀(a, b) − Λ. The coupled route costs G_x − Λ̂ ≥ 7, with ΔE paid by E* when E* ≥ B. So a carrier forms them about e^{(G₀(a,b) − G_x)} times faster.
   - Decay: the ordinary Break costs G₀(a, b) − Λ_eff. The coupled Break is uphill by E* − B on top of G_x − Λ̂. Both are slow.
2. **Exergonic locked pairs** form at T = 1 on a timescale of e^{G₀(a,b)}/30 ≈ up to 10⁴ τ, longer than the runs. Within a run they appear only where the drive (vents at T = 3, or carriers) makes them, and then they stay. That is drive-dependent structure, which is the thing exp-012c could not find.
3. **Cost.** Locked pairs are about 10% of pairs. The other 90% keep v0.3 kinetics, so equilibration speed and compute cost barely change.

## Implementation notes (oracle, 2026-12-20)
Flags `law_kinetic_lock` and `kinetic_lock_arm` ∈ {A, F}, with the law off by default. Tests: 35 new (M1–M10), 250/250 in total. M1 (G₁ = 0, arm A) is bit-identical to v0.3, with excitation on and off. Notes from the implementation:
1. **Arm F also slows unlocked pairs.** Any pair with Λ > κ₀ is slowed by up to e^{Λ−κ₀}, whether locked or not. "The other 90% keep v0.3 kinetics" holds for arm A only.
   - So the Track A proof is a **2×2 design**: arm {A, F} × G₁ {0, 9}. An A-vs-F difference in storage is then attributed to the lock only after the F twin at G₁ = 0 is subtracted.
2. **A Track A table sets ΔG, not G₀(a, b).** Swap needs ΔG, so a table gives ΔG_ab = G₀(a, b) − G₀ ≥ 0. Negative entries are refused.
3. **G₁ is the fixed constant 9.** It is not recomputed when G_x, κ₀ or G₀ are overridden. The anchor argument applies at the §9 defaults only.
4. **Coupled moves attempt at half the plain rate** (see Known limits). If both ends of a bond could break it downhill, the rates add.
5. **The spec label is "v0.4-draft" whenever the lock is on.** The excitation flag is recorded separately, because the lock is independent of §6.7.
6. **No detailed-balance problem found.** The Swap max and the per-term cap are symmetric under reversal, checked by exact enumeration with negative controls.
   - Nesting relies on G₀ + 0.0 == G₀. The engine must keep the same operation order, with no fast-math reassociation.

## Implementation notes (engine, 2026-12-20)
GPU suite: 26 passed, 6 of them new.
- **Nesting.** Law off, and law on at G₁ = 0 with arm A, are hash-identical to the pre-port build on three cases, with excitation on and off. At G₁ = 9 every hash changes.
- **Barriers.** The §9 barrier values are exact on the GPU, and the Swap reversal is bit-symmetric.
- **Rates.** The M8 hazard motifs (Break and Swap, bare and crowd, arms A and F) are within 2.5σ of prediction.
- **Oracle agreement.** Worst |z| is 1.47.
- **Determinism.** Arm F is deterministic across workgroup size, chunking and reorder schedule.
- **Throughput.** At N = 10⁴ with excitation on: 2500 steps/s with the lock off, 2610 with arm A at G₁ = 9, 2640 with arm F at G₁ = 9. The lock costs nothing measurable, and locked pairs accept fewer reactions.
- **Notes from the port:**
  - The engine works in f32, as before, so agreement with the oracle is statistical, not bit-exact.
  - Metal compiles with fast math, but nesting still holds exactly: G₀ + (0 − Λ) = G₀ − Λ, and ½(·) is an exact halving. The hash test confirms it.
  - The ΔG table sits in the existing `tables` buffer at offset 736, because Metal's binding limit is reached.
  - The engine CLI `--kinetic-lock-arm` can override an export's arm.

## Test plan (each step preregistered, with an Ember review)
1. **Design review** of this ADR (Ember), before any code.
2. **Oracle:** implement §3.7 and the §6.3 change for both arms, plus tests M1–M10 (R5):
   - M1: nesting. At G₁ = 0 with arm A, the dynamics are bit-identical to v0.3.
   - M2: detailed balance at uniform T in a 3-atom Swap system with a locked bond.
   - M3: hash freeze of the v0.3 tables (groups 0–4).
   - M4: ledger closure on U_total over a Form → coupled Break → Flip cycle.
   - M5: Swap barrier symmetry under reversal.
   - M6: arm F (the cap) preserves detailed balance.
   - M7: stationary Boltzmann statistics with the coupled channel and locked pairs.
   - M8: the measured lifetime of a locked bond matches the barrier prediction.
   - M9: the E* < B control decays at the predicted G_x − Λ̂ rate.
   - M10: formation contrast, coupled against ordinary, for a locked pair.
3. **Track A storage proof** (engine), A and F side by side.
   - The designed chemistry has:
     - a mobile carrier type X with E*_X ≥ B_XA (plus an E* < B control);
     - an acceptor A, with X–A endergonic (B > 0) and locked (χ_X + χ_A ≈ 0, so ΔG = G₁);
     - a catalyst type C at about 20%, with λ_C(X, A) = κ₀, so that Λ > κ₀ occurs around X–A and the arms can differ (R3).
   - Measure the X–A lifetime distribution by direct bond tracking, and Λ at each tracked bond.
   - **"Stores" (R3), both required, with exact thresholds in the preregistration:**
     - (i) the median lifetime of far-zone (d ≥ ℓ_S) X–A bonds is ≥ 100 τ;
     - (ii) a standing far-zone X–A excess against the G₁ = 0 twin, by the TEMPLATE rule (effect floor plus z threshold).
   - The arm decision: if A stores and F stores, adopt A (the smaller change). If only F stores, adopt F. If neither stores, reject this ADR.
4. **Track B** on v0.4 (exp-013 candidate): do drawn chemistries with locked pairs organise the far bulk, against G₁ = 0 twins? This is where the condensate detector and exp-011a come back.

## Outcome (exp-012e, 2026-12-20)
Track A storage proof: lab/experiments/exp-012e-storage-trackA/ (22 runs, 3000 τ each, late window [1500, 3000] τ). **Row 2: A and F both store, so arm A is adopted, as preregistered.**
- **Checks.** The ledger closes exactly in all runs. The E-arm near/far gradient gives |z| < 3. Smoke nesting is bit-identical.
- **Persistence S(100):** A 0.813 [0.806, 0.820]; F 0.859 [0.851, 0.868]. The thresholds were ≥ 0.5 with CI_lo ≥ 0.4.
- **Excess** (paired difference of differences against the G₁ = 0 twin, per far X): A Δ = 0.031 (z 11.3), F Δ = 0.050 (z 12.2). The floor was 0.0018.
  - R2a: the undriven (E, G₁ = 9) stock was still rising over the late window, by 12.7% in A and 21% in F. Δ taken from only the last 500 τ still passes: A 0.0295 (z 6.1), F 0.0496 (z 6.4).
- **Carrier delivery (R2b)** is shown: the far coupled X–A flux in D is 5.6e-5 per far X per τ [5.1, 6.2]e-5, and coupled Forms are 49% of far X–A births in A and 69% in F. The flag is unset.
- **The stock profile** (media/stock_profile.png): at G₁ = 0 the vent-made X–A excess returns to equilibrium within about 2σ of the vent edge. At G₁ = 9 it extends more than 40σ into the far bulk, at about twice the equilibrium stock.
- **A stores less than F**, but passes every threshold. A nests v0.3 exactly. F would change unlocked kinetics wherever Λ > κ₀ (here a null effect: all |z| < 2) and would split v0.4 from all earlier results.

## Outcome (exp-013, Track B, 2026-12-21)
Drawn chemistries on v0.4 (6 chemistries with a storage-capable pair, 2×2 lock × drive, 3000 τ): **row 5, storage does not carry over** (0/6).
- The law works as designed. Far carrier-made bonds of the primary pair persist (S(100) 0.33–0.78; 0 at G₁ = 0).
- Few such bonds are made far from the vents, because energised atoms there are rare (1–4%). The lock also suppresses ordinary formation by the same factor (detailed balance). So the far stock freezes rather than grows.
- Spec v0.4 stays: the law is not wrong, it is supply-limited. The next lever is energy supply (ADR-0024), not more lock machinery.

## Consequences if accepted
- Spec v0.4. Every Track B chemistry seed keeps its v0.3 tables and gains χ.
- The §3.5 prior adds χ ~ U[0, 2π). No other prior change.
- The question "what fraction of drawn chemistries can store energy?" becomes part of the Track B map.
