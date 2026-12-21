# ARK spec v0.6: the laws

- Status: **current, v0.6** · 2026-12-21 · Supersedes v0.4 (spec-v0.4.md stays as the v0.4 record). There is no v0.5: that label was a draft (arm A + light) that was not accepted.
- v0.6 = v0.4 plus **two changes, adopted together**:
  1. **One catalyst's worth** (ADR-0025, arm F): each §6.3 catalysis sum is capped at κ₀, the bound §6.7 already had.
  2. **Light** (ADR-0024): the §6.7 Flip exchanges energy with a uniform bath at T_L = 3.
- **Why together.** Neither is enough alone in the chemistries tested:

  | Laws | Chemistries that store | Experiment |
  |---|---|---|
  | v0.4 (neither) | 0 of 6 | exp-013 |
  | light only | 1 of 6 (1034). Light failed its own preregistered bar of 3 of 6. | exp-014 |
  | cap only | 0 of 3 (the three that store with both) | exp-016 |
  | cap + light | 3 of 6 self-catalysed chemistries, all replicated; the control 1034 also stores | exp-015 |

- **Known limits (review docs/reviews/2026-12-21-exp-016-result.md):**
  - **Small stock.** About 20–50 stored bonds per 10⁴ atoms in the three self-catalysed storers, 171 in 1034. About 1 far up-flip in 10⁴ ends as a stored-pair bond.
  - **Rare chemistry.** 5% of drawn chemistries (20 of 400) have a self-catalysed storage pair. Of the 120 with start states, six do, and three of those store.
  - **Saturation is not decoupled.** The partner type is 48–97% valence-saturated in all six, and 1062 (97%) does not store under v0.6.
  - **No organisation has been shown** under these laws (N = 10⁴, 3000 τ).
  - 1029, 1062 and 1099 were not run with the cap and without light.
- **Nesting.** Light off gives v0.4 with the cap. Light off and arm A gives v0.4 bit for bit (§6.10). Earlier results keep their own labels and are never pooled with v0.6 results.
- Decisions behind this spec: ADR-0001, ADR-0003, ADR-0004, ADR-0005, ADR-0009–0015, ADR-0021–0025.
- Section numbers (§) are cited by code and tests. §1–§12 are those of v0.4, with the v0.6 changes marked "(v0.6)" in §6.3, §6.7, §7, §8.2 and §9. The additions of v0.3, v0.4 and v0.6 follow at the end.
- **Validation items kept with the laws:**
  - all v0.3 and v0.4 items (test_excitation.py, test_kinetic_lock.py, excitation_*, kinetic_lock_*, exp-012b, exp-012e);
  - the light tests of ADR-0024 (oracle and GPU: nesting, equilibrium at T_L = T, dilute-gas excited fraction, ledger loop, overflow);
  - F with κ₀ = 1e30 ≡ arm A, bit for bit (exp-015 and exp-016 smokes).

  Any change to the laws re-runs these.

---

## §1 Units and world

- §1.1 Length unit σ = 1 (atom diameter). Energy unit k_B·T₀ = 1 (T₀ = background temperature). Mobility μ = 1. Time unit τ = σ²/(μ k_B T₀).
- §1.2 The world is a periodic square torus of side L. All distances, midpoints and displacements use the minimum image.
- §1.3 The solvent is implicit: it supplies friction and thermal noise and nothing else.

## §2 Atoms

- §2.1 Atom *i* has position **x**ᵢ ∈ [0, L)², type tᵢ ∈ {0, …, K−1}, and a set of bond partners.
- §2.2 Atoms are never created or destroyed; types never change. Per-type counts are conserved exactly.
- §2.3 Type *t* has valence v_t ∈ {1, 2, 3, 4}.
- §2.4 Bonds are undirected; at most one per pair; no self-bonds.

## §3 Chemistry: traits and tables

A chemistry is K, valences, type fractions, and three **angles** per type. Every interaction constant follows from the angles through the formulas below. Track B draws all of these from a chemistry seed; Track A (labelled) may set the ε and B tables directly.

- §3.1 Type *t* has a contact angle θ_t, a bond angle φ_t, a catalytic angle ψ_t and (v0.4) a kinetic angle χ_t, each in [0, 2π).
  - (v0.4) Track B draws χ_t = 2π·u, with u = u53(w0, w1) from the CHEM stream at counter **(group 5, t, 0, 0)**. Groups 0–4 are frozen; a test checks the v0.3 ε, B, λ and E* tables hash identically at the same seed. Track A may set χ_t, or the ΔG table, directly.
- §3.2 Contact affinity: ε_ab = ε₀ · cos(θ_a + θ_b). Positive values attract.
  - Because the form is indefinite, like–like can repel and complementary pairs (θ_b ≈ −θ_a) attract most. Demixing is not built in.
- §3.3 Bond energy: B_ab = −B₁ · cos(φ_a + φ_b), so B ∈ [−B₁, +B₁].
  - Negative means stable (exergonic); positive means high-energy (endergonic).
  - Complementary bonding is possible; homo-bonds are not favoured by construction.
- §3.4 Catalysis: an atom of type c near a reaction that makes or breaks bond (a, b) lowers its barrier by λ_c(a, b) = κ₀ · max(0, cos(ψ_c − φ_a − φ_b))⁸.
  - The 8th power makes catalysis specific: only types whose ψ lines up with the bond's angle sum catalyse it noticeably.
- §3.5 Prior for random chemistries (Track B):
  - K ~ Uniform{3, …, 8}.
  - Angles ~ Uniform[0, 2π), including χ_t (v0.4).
  - Valence ~ Categorical({1: 0.2, 2: 0.4, 3: 0.3, 4: 0.1}).
  - Type fractions ~ Dirichlet(1, …, 1); counts use largest-remainder rounding to N, ties broken by type index.
  - All draws are Philox, purpose CHEM (§10).

## §4 Energy

U = Σ_{non-bonded pairs} U_nb + Σ_{bonds} U_b.

- §4.1 Non-bonded pair at distance r (any pair not bonded to each other):
  - Core (v0.2.1): U_rep(r) = (A_r/2)(1 − r/σ)² for r < σ, else 0. With A_r = 100 the full-overlap cost is 50 k_BT₀: atoms never pass through each other, and the densest packing at the strongest allowed attraction (ε = 1.5) is one atom per site at spacing ≈ 0.94σ, so there is no collapse (ADR-0011). Its stiffness is constant, which keeps Euler–Maruyama stable at Δt = 0.001.
  - Contact: U_con(r) = −ε_ab · φ(r), where φ = 1 for r ≤ σ, φ = (1 − ((r − σ)/(r_c − σ))²)² for σ < r < r_c, and 0 beyond.
  - U_nb = U_rep + U_con.
- §4.2 Bond: U_b(r) = B_ab + (k_s/2)(r − r₀)². Bonded pairs have no U_nb.
- §4.3 F = −∇U. Pair terms are C¹ at all cut-offs.
- §4.4 Stability bound: Δt · 2μ · (z·A_r/2) < 2 for packed neighbourhoods (z ≈ 6) needs Δt < 0.0033. The default Δt = 0.001 leaves a margin of 3.

## §5 Motion

Overdamped Langevin, Leimkuhler–Matthews scheme (v0.2.2, ADR-0012); noise amplitude taken at the start position (Itô-like):

**x**ᵢ ← **x**ᵢ + μ **F**ᵢ Δt + √(2 μ k_B T(**x**ᵢ) Δt) · (**ξ**ᵢ⁽ⁿ⁾ + **ξ**ᵢ⁽ⁿ⁺¹⁾)/2, with **ξ**ᵢ⁽ᵏ⁾ ~ N(0, I₂) = Philox(run_seed, MOVE, counter = (k, i)). Step n uses its own noise and the next step's noise.

- §5.1 Positions wrap after the move.
- §5.2 Known consequence: with position-dependent T, the stationary density without interactions is ∝ 1/T, so vents are depleted (thermophoresis). This is real physics, and it is the null baseline for any claim about structure near vents: always compare with a run with reactions off.

## §6 Reactions

Reactions change bonds only; they never move atoms. One sweep runs after every motion step.

- §6.1 **Moves.**
  - *Form*: i + j → i–j. Requires r_ij < r_react, both atoms below valence, not already bonded.
  - *Break*: i–j → i + j. Requires r_ij < r_react.
  - *Swap* (group transfer): a–b + c → a + b–c. Requires a–b bonded, r_ab < r_react, r_bc < r_react, c ≠ a, c not bonded to b, c below valence.
- §6.2 **Proposal.**
  - Atoms are visited in an order set by sorting on a Philox u32 (purpose ORDER, counter (step, i)), with ties broken by atom index.
  - A visited atom *b* proposes with probability p_att = k_att·Δt (v0.2.3; k_att is in §9). This keeps reaction kinetics per unit time independent of Δt; p_att ≤ 0.2 is required. A fair coin (purpose KIND) then picks a pair move or a Swap.
  - **Neighbour list** N_b: all atoms within r_react of b, bonded ones included, sorted by atom index. **Bond list** D_b: b's bonded partners, sorted by atom index.
  - **Pair move**: if N_b is empty, reject. Otherwise pick j = N_b[(u32·|N_b|) >> 32]; propose Break if b–j is bonded, else Form.
  - **Swap**: if D_b or N_b is empty, reject. Otherwise pick a from D_b and c from N_b the same way; reject if invalid (§6.1).
  - **Null rule:** an empty list or an invalid pick is a rejection. There is no redraw and no fallback to the other kind.
  - Because positions don't change during a sweep and Swap keeps b's bond count, every move and its reverse are proposed with equal probability.
- §6.3 **Barrier.**
  - Λ(i, j) = **min(κ₀, Σ λ_{t_c}(t_i, t_j))** (v0.6) over atoms c within r_cat of the (minimum-image) i–j midpoint. Participating atoms are excluded.
  - Form/Break (v0.4): G‡ = max(0, G₀ + ΔG_{t_i t_j} − Λ(i, j)), with ΔG from §3.7.
  - Swap (v0.4): G‡ = max(0, G₀ₛ + max(ΔG_ab, ΔG_bc) − (Λ(a, b) + Λ(b, c))/2), each Λ about its own midpoint, excluding a, b and c. The max over the broken and the formed bond keeps the barrier symmetric under reversal, so a lock cannot be bypassed by Swap.
  - The cap (v0.6, arm F of ADR-0023, adopted by ADR-0025): a crowd of catalysts does no more than one perfectly aligned catalyst. In a Swap it applies to each Λ separately, before the average.
  - Λ depends only on positions and types, so a move and its reverse share the same barrier.
- §6.4 **Acceptance.** E_i is the energy before the move, E_f after. T = T at the midpoint of the participants (the midpoint of i, j for pair moves; the centroid of a, b, c for Swap).

  P_acc = exp(−[max(E_i, E_f) + G‡ − E_i] / k_B T), accepted if u < P_acc, where u is a uniform draw (purpose ACCEPT).

  Detailed balance is exact at uniform T. Catalysts change rates, never equilibria.
- §6.5 ΔE = E_f − E_i comes only from the terms that change.
  - Form: U_b(r_ij) − U_nb(r_ij). Break is the reverse.
  - Swap: [U_nb(r_ab) − U_b(r_ab)] + [U_b(r_bc) − U_nb(r_bc)].
- §6.6 Known limitation: a bond momentarily stretched beyond r_react cannot break until the spring pulls it back. k_s = 40 keeps this rare. Prediction to watch: in hot vents it is more frequent.

## §7 Temperature landscape and light (the only energy sources)

- §7.1 T(**x**) = T₀ + Σ_v (T_v − T₀) · s(|**x** − **c**_v| / R_v), with s(q) = 1 for q ≤ 0.8, 0 for q ≥ 1.2, and a cubic smoothstep between.
- §7.2 With every T_v = T₀ the universe must relax to equilibrium. Exp-001 tests this.
- §7.3 Nothing else adds or removes energy, except the light bath of §7.4 (v0.6).
- §7.4 **Light** (v0.6). A uniform, constant bath at temperature T_L, felt only by the §6.7 Flip. Motion, plain reactions and coupled moves feel only T(**x**).
  - With light on, equilibrium (§7.2) needs every T_v = T₀ **and** T_L = T₀. A world without vents is still driven when T_L ≠ T₀.

## §8 Energy ledger

All energy changes are heat exchanged with the local bath, plus one bookkeeping line for integrator error. The identity in §8.3 holds by construction; it checks bookkeeping (missed pairs, wrong reaction ΔE), not physics.

- §8.1 **Motion heat** (Sekimoto). For atom i in one step: Q_i = −½(**F**ᵢ_old + **F**ᵢ_new) · Δ**x**ᵢ, booked at T(**x**ᵢ_old). The integrator residual R = ΔU_move − Σ_i Q_i is booked on its own line, "integrator". It is O(Δt^{3/2}) per step and is reported, never hidden.
- §8.2 **Reaction heat.** ΔE of an accepted reaction is booked at T(midpoint).
- §8.3 **Identity.** U_total(t) − U_total(0) = Q_total(t) + R_total(t), where U_total = U + Σ e·E* (§4.4, v0.3). With the law off, U_total = U. It is checked every n_check steps by recomputing U from scratch. Tolerance: 10⁻⁹·max(1, |U|). Accumulators use Kahan summation in float64 (oracle) or int64 fixed point (engine; see §10.4).
- §8.4 **Entropy production.** Σ_env = −Σ_bookings ΔQ / T_local. It must be ≥ 0 on average in driven runs. The hot/cold class split is for display only.
- §8.5 **Atom conservation.** Per-type counts are checked every n_check steps; they must match exactly.

## §9 Default physical constants (fixed; changed only through an ADR)

| Symbol | Value | Meaning |
|---|---|---|
| A_r | 100 | core strength (v0.2.1) |
| r_c | 2.0 | contact cut-off |
| ε₀ | 1.5 | contact affinity scale |
| B₁ | 4 | bond energy scale |
| k_s, r₀ | 40, 1.0 | bond spring |
| r_react | 1.5 | reaction range |
| r_cat | 2.0 | catalysis range |
| κ₀ | 3 | catalytic lowering scale, and (v0.6) the cap on each Λ of §6.3 |
| G₀, G₀ₛ | 4, 3 | base barriers (Form/Break, Swap) |
| G₁ | 9 = G_x + κ₀ − G₀ | kinetic-lock scale (v0.4, §3.7) |
| T_L | 3 = T_v | light temperature (v0.6, §7.4); set equal to the vent temperature, not tuned |
| k_att | 100 τ⁻¹ | reaction attempt rate per atom (p_att = k_att·Δt = 0.1 at the default Δt; v0.2.3) |
| Δt | 0.001 | time step; results must be stable at Δt/2 |
| density | 0.4 σ⁻² | L = √(N/density) |

## §10 Determinism (ADR-0003)

- §10.1 Philox4x32-10. Key = (seed & 0xffffffff, (seed >> 32) ⊕ purpose_id). Counter = (step, index, extra, 0). Purpose ids: CHEM=1, INIT=2, MOVE=3, ORDER=4, PROPOSE=5, KIND=6, PICK1=7, PICK2=8, ACCEPT=9.
  - Uniform u32 → [0, 1): (x >> 8) · 2⁻²⁴ for float32 use; (two words) 53-bit for float64.
  - Normals: Box–Muller on the four words of one counter.
- §10.2 **Sequential reference.** The oracle applies reactions sequentially in §6.2 order.
- §10.3 **Parallel engine.** Reactions may be parallelised only by spatial colouring:
  - Cells have side ≥ 2·r_react, with an even number of cells per axis (else 3 colours per axis).
  - Colour classes run in a fixed sequence. Within a cell, atoms run in §6.2 order.
  - An oracle mode running the same coloured scheme exists for exact comparison.
- §10.4 **Precision.** Metal has no float64.
  - The engine computes physics in float32 and keeps the ledger in int64 fixed point (quantum 2⁻³² k_BT₀).
  - Oracle and engine are required to agree statistically (see §10.6; the bit-exact f32 mode was dropped by ADR-0014).
- §10.5 No floating-point atomics may influence state. Integer atomics are allowed only where the result is order-independent: integer sums (event counters, int64 ledger accumulators) or counts whose ordering a later deterministic sort erases (cell lists).
- §10.6 (ADR-0014) Bit-exact replay holds per (engine build, backend, device); the device string is recorded with every run. The CPU oracle is the cross-platform bit-exact reference; the engine must agree with it statistically.
  - f32 normals: Box–Muller on u24(w0), u24(w2).
  - L must be representable in f32.
  - Engine ledger: int64 fixed point, quantum 2⁻³² kT, truncation toward zero, re-based before 2⁶². A float64 recompute must agree to ≤ 1e-6 relative.

## §11 Observation (read-only)

- §11.1 Molecule = connected component of the bond graph. Identity = Weisfeiler–Lehman hash of the type-labelled graph, three iterations. Used only for counting.
- §11.2 Standard observables every n_obs steps:
  - U, Q by class, R, Σ_env
  - bonds by type pair
  - molecule size distribution, distinct-hash count, largest molecule
  - event counts by move, direction and distance bin
  - maximum local density (atoms within 1σ)
- §11.3 Compartments (ADR-0016): rasterise bonds as conservative supercover walls on a 0.25σ grid; label 8-connected empty regions on the torus. Exterior = the largest region plus every region that wraps. Other regions ≥ 20σ² are compartments, tracked across snapshots by Jaccard ≥ 0.3, with interior composition compared to the exterior.
- §11.4 Detectors never write simulation state; a test enforces this.

## §12 Deliberately absent, and predictions to test (ADR-0005)

- Absent: bond-angle stiffness, charge, concentration fields, type-dependent mobility, chemical-potential reservoirs, bond–bond excluded volume.
- Prediction (from the v0.1 review): without angle stiffness, chains in implicit solvent make micelles and clumps, not bilayers. Bonds can cross, so walls are porous, and compartments may be transient. M3 tests this; if confirmed, the candidate v0.3 additions are angle stiffness and bond excluded volume, each with its own ADR.

---

## v0.3 additions (ADR-0022, amendment A1)
- **§2.5** Atom i carries eᵢ ∈ {0, 1}. Initial state: all ground. eᵢ never affects forces (§4.3).
- **§3.6** Excitation energy E*_t = E*_lo + (E*_hi − E*_lo)·u for Track B, with u = u53(w0, w1) from the CHEM stream at counter **(group 4, t, 0, 0)** (review R2).
  - Groups 0–3 are the v0.2 draws and are frozen, so every existing chemistry seed keeps its v0.2 K, traits, valences, fractions and ε, B, λ tables. A test checks those tables hash identically to v0.2.3 at the same seed.
  - Track A may set E*_t directly.
- **§4.4** U_total = U + Σᵢ eᵢ E*_{tᵢ}. The ledger identity §8.3 uses U_total.
- **§6.7 Excitation channel.** It runs after the §6.2 sweep in every step. Atoms are visited in an order set by its own permutation (purpose XORDER, counter (step, i)). A visited atom b attempts with probability p_x = k_att·Δt; the rate is the same as §6.2, so there is no new rate constant. A fair coin (purpose XKIND) chooses:
  - **Flip:** e_b → 1 − e_b. ΔE = ±E*_{t_b}. Barrier G‡ = G_x, **not lowered by catalysis**. T = **T_L** (v0.6; it was T(x_b)).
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
- **§8.2 addition.** Flip heat is booked at T_L on its own light line, Q_L (v0.6; it was T(x_b)); coupled heat is booked at T(midpoint). A coupled Form followed by a plain Break nets −E* as heat, in two bookings, **if positions do not change in between**. Otherwise the spring, non-bonded and any candidate-law terms differ between the two events, and the motion heat in between closes the balance. The identity that must hold is the §8.3 identity on **U_total** (oracle review R4). The ledger identity on U_total must close over such cycles; this is a test (review R4).
- **§9 new constants:**

  | Symbol | Value | Meaning |
  |---|---|---|
  | G_x | **10** (A1; was 8) | flip barrier, and the uncatalysed coupled barrier |
  | E*_lo, E*_hi | 3, 7 | prior range of excitation energy (kT₀) |

- **§10.1** New purpose ids: XORDER = 11, XPROPOSE = 12, XKIND = 13, XPICK = 14, XACCEPT = 15. Id 10 is BEND, from the ADR-0017 candidate, and is never reused.
- **§10.3** The engine runs the channel with the same spatial colouring as §6.2. A coupled move touches b and j, both within r_react, so the same colouring constraint holds.


---

## v0.4 additions (ADR-0023, arm A)
- **§3.7 Kinetic lock.** ΔG_ab = G₁ · max(0, cos(χ_a + χ_b))⁸ and G₀(a, b) = G₀ + ΔG_ab.
  - The lock is symmetric in a and b. For a uniform angle sum, P(ΔG ≥ ⅔·G₁) = 0.101, so about 10% of type pairs are locked.
  - ΔG enters only G‡ (§6.3), never U. No energy term changes, and the §8 ledger is as in v0.3.
  - Track A tables give ΔG ≥ 0 directly; negative entries are refused.
- **§6.7 unchanged.** The coupled barrier stays max(0, G_x − Λ̂) and does not depend on ΔG. The excitation channel is the route around a lock.
- **§6.9 Nesting.** With G₁ = 0 the dynamics are exactly v0.3, bit for bit. This is a test (oracle M1, GPU nesting hashes, exp-012e smoke).
- **G₁ is the fixed constant 9.** It is not recomputed when G_x, κ₀ or G₀ are overridden.
- **Run label (superseded by the v0.6 label below).** A run with the lock on is labelled v0.4. Runs made before acceptance with the lock on are labelled "v0.4-draft"; their dynamics are those of v0.4 arm A or arm F as recorded in the run's config. Only arm A runs are v0.4.

---

## v0.6 additions (ADR-0025 arm F, ADR-0024 light)
- **§6.3 cap.** Λ depends only on positions and types, before and after the cap, so a move and its reverse still share the barrier. Detailed balance is unchanged; only rates change.
  - The capped sum is the tested form. "Only the single best catalyst acts" was not tested, and it is not equivalent: the mean difference in Λ is 0.1–0.3 in the storers and 1.4 in 1034.
- **§6.7 Flip under light.** P_acc = exp(−[max(E_i, E_f) + G_x − E_i]/T_L). Order, coin, rate and proposal are unchanged. Each move obeys detailed balance with the bath it exchanges with (Flip: T_L; all others: T(midpoint)).
  - In a dilute gas the stationary excited fraction is 1/(1 + e^{E*/T_L}): 27% at E* = 3 and 9% at E* = 7.
  - The range comes from the drawn E*. The level comes from T_L.
- **§6.10 Nesting.** With light off, the Flip is accepted and booked at T(x_b) and the light line is empty. The dynamics are then those of v0.4 with the chosen arm, bit for bit. This is a test.
- **§8.2 sign.** Q_L > 0 means energy absorbed by the system: positive on a Flip up, negative on a Flip down.
- **§8.3** is unchanged: Q_L is one more heat term in the U_total identity.
- **§8.4** Σ_env includes −Q_L/T_L.
- **Run label.** v0.6 = excitation, kinetic lock with arm F, and light, all on.
  - Runs made before acceptance keep the label v0.6-draft-FL (exp-015's F arms). Their dynamics are those of v0.6.
  - Arm A + light is v0.5-draft. Arm F without light is v0.6-draft-F.
  - No pooling across labels.
