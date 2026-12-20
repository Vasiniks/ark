# ADR-0023: Kinetic locks — drawn per-pair bond barriers (spec v0.4-draft) — PROPOSED

- Date: 2026-12-20 · Status: **proposed**, not accepted. Needs an Ember design review, then a Track A storage proof (two arms, A and F), then oracle tests, before acceptance.
- Evidence that a law is needed (ADR-0005):
  - exp-012c (row 5): v0.3 delivers energy about 10σ into the bulk and uses it there (U_far 1e-5 per atom per τ), but organisation is 0/8 at 5000 τ.
  - docs/research/2026-12-20-storage-design-question.md and its review: **no bond in v0.3 can persist.** An uphill product breaks back over ≤ G₀ = 4, which takes about 1–3 τ. Swap and multi-bond loopholes are ruled out.
  - Persistence of about 1000 τ needs a break barrier of about 10 kT that survives catalysis.
  - exp-012d: the far-zone §6.3 sum is heavy-tailed. The median Λ is ≈ 0, but 3–29% of bonded pairs have Λ ≥ κ₀. Whether a cap is needed is therefore left to the Track A proof (row 3).
- Not chosen:
  - B (single-best catalyst for every Form/Break): a larger core change.
  - C (excitation on bonds): more state.
  - D (stop at v0.3): stays the fallback if this ADR is rejected.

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
  - The lock is symmetric in a and b. For a uniform angle sum, P(ΔG ≥ ⅔·G₁) ≈ 0.10.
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
  - Lifetimes against ordinary Break, at about 30 attempts per τ: e^{13}/30 ≈ 1.5e4 τ at most; e^{10}/30 ≈ 730 τ next to one aligned catalyst.
- **§6.9 Nesting.** With G₁ = 0 and arm A, the dynamics are exactly v0.3, bit for bit. This is a test.
  - All v0.2.3 and v0.3 results remain valid as the G₁ = 0 special case.
  - Arm F does not nest v0.3 wherever Λ > κ₀. If F is adopted, results get re-labelled by spec version (ADR-0021 Consequences).

## Why this should give storage (predictions, to be tested)
1. **Endergonic locked pairs (B_ab > 0, ΔG_ab large)** are the storage case. About 5% of type pairs (10% locked × 50% endergonic) qualify, so drawn chemistries with K = 3–8 have about 0.3–1.8 such pairs on average, and many have none.
   - Formation: the ordinary route costs ΔE + G₀(a, b) − Λ. The coupled route costs G_x − Λ̂ ≥ 7, with ΔE paid by E* when E* ≥ B. So a carrier forms them about e^{(G₀(a,b) − G_x)} times faster.
   - Decay: the ordinary Break costs G₀(a, b) − Λ_eff. The coupled Break is uphill by E* − B on top of G_x − Λ̂. Both are slow.
2. **Exergonic locked pairs** form at T = 1 on a timescale of e^{G₀(a,b)}/30 ≈ up to 10⁴ τ, longer than the runs. Within a run they appear only where the drive (vents at T = 3, or carriers) makes them, and then they stay. That is drive-dependent structure, which is the thing exp-012c could not find.
3. **Cost.** Locked pairs are about 10% of pairs. The other 90% keep v0.3 kinetics, so equilibration speed and compute cost barely change.

## Test plan (each step preregistered, with an Ember review)
1. **Design review** of this ADR (Ember), before any code.
2. **Oracle:** implement §3.7 and the §6.3 change for both arms, plus tests:
   - nesting at G₁ = 0;
   - detailed balance at uniform T, including Swap with a locked bond;
   - hash freeze of groups 0–4;
   - ledger closure.
3. **Track A storage proof** (engine), A and F side by side.
   - A designed chemistry with one endergonic locked pair (X–A, B > 0, ΔG = G₁), a carrier type X, and a catalyst crowd near A, so that the arms can differ.
   - Measure the bond lifetime distribution directly, and the standing excess of X–A beyond ℓ_S against a G₁ = 0 twin.
   - Pass: a standing far excess, with a lifetime ≥ 100 τ under at least one arm.
   - The arm decision: if A stores and F stores, adopt A (the smaller change). If only F stores, adopt F. If neither stores, reject this ADR.
4. **Track B** on v0.4 (exp-013 candidate): do drawn chemistries with locked pairs organise the far bulk, against G₁ = 0 twins? This is where the condensate detector and exp-011a come back.

## Consequences if accepted
- Spec v0.4. Every Track B chemistry seed keeps its v0.3 tables and gains χ.
- The §3.5 prior adds χ ~ U[0, 2π). No other prior change.
- The question "what fraction of drawn chemistries can store energy?" becomes part of the Track B map.
