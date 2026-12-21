# ARK spec v0.4: the laws

- Status: **superseded by v0.6** (spec-v0.6.md, 2026-12-21); kept as the v0.4 record · 2026-12-20 · Supersedes v0.3 (spec-v0.3.md stays as the v0.3 record).
- v0.4 = v0.3 plus **one law, kinetic locks** (ADR-0023, arm A): drawn per-pair bond barriers.
  - Accepted 2026-12-20 on the Track A storage proof exp-012e (row 2; result review docs/reviews/2026-12-20-exp-012e-result.md).
  - **What it buys:** storage. In the Track A chemistry, far-zone carrier-made X–A bonds persist (S(100) = 0.81). The drive holds a standing far-zone excess of 0.031 per X (z 11) over the unlocked twin, and the excess reaches more than 40σ into the bulk.
  - **Known limits:** (R1) under the §6.3 sum, a locked bond in a catalyst crowd is not locked. At 20% catalyst S(100) = 0.06; at the measured Track B tail it stores. (R2) a carrier weaker than the bond (E* < B) stores weakly and briefly. See ADR-0023.
- **Nesting:** with G₁ = 0, v0.4 is v0.3 bit for bit (§6.9), so v0.3 and v0.2.3 results stay valid as the G₁ = 0 special case. They keep their own labels and are never pooled with v0.4 results (ADR-0021 Consequences).
- Decisions behind this spec: ADR-0001, ADR-0003, ADR-0004, ADR-0005, ADR-0009–0015, ADR-0021, ADR-0022, ADR-0023.
- Section numbers (§) are cited by code and tests. §1–§12 are those of v0.3, with the v0.4 changes marked "(v0.4)" in §3.1, §3.5, §6.3 and §9. The v0.3 additions and the v0.4 additions follow at the end.
- **Validation items kept with the law:**
  - the oracle tests in oracle/tests/test_kinetic_lock.py (M1–M10);
  - the GPU tests kinetic_lock_*;
  - the exp-012e Track A proof.
  - The v0.3 items (test_excitation.py, excitation_*, the exp-012b loss split) also stay. Any change to the law re-runs these.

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
  - Λ(i, j) = Σ λ_{t_c}(t_i, t_j) over atoms c within r_cat of the (minimum-image) i–j midpoint. Participating atoms are excluded.
  - Form/Break (v0.4): G‡ = max(0, G₀ + ΔG_{t_i t_j} − Λ(i, j)), with ΔG from §3.7.
  - Swap (v0.4): G‡ = max(0, G₀ₛ + max(ΔG_ab, ΔG_bc) − (Λ(a, b) + Λ(b, c))/2), each Λ about its own midpoint, excluding a, b and c. The max over the broken and the formed bond keeps the barrier symmetric under reversal, so a lock cannot be bypassed by Swap.
  - Λ is the plain sum (arm A of ADR-0023); it is not capped.
  - Λ depends only on positions and types, so a move and its reverse share the same barrier.
- §6.4 **Acceptance.** E_i is the energy before the move, E_f after. T = T at the midpoint of the participants (the midpoint of i, j for pair moves; the centroid of a, b, c for Swap).

  P_acc = exp(−[max(E_i, E_f) + G‡ − E_i] / k_B T), accepted if u < P_acc, where u is a uniform draw (purpose ACCEPT).

  Detailed balance is exact at uniform T. Catalysts change rates, never equilibria.
- §6.5 ΔE = E_f − E_i comes only from the terms that change.
  - Form: U_b(r_ij) − U_nb(r_ij). Break is the reverse.
  - Swap: [U_nb(r_ab) − U_b(r_ab)] + [U_b(r_bc) − U_nb(r_bc)].
- §6.6 Known limitation: a bond momentarily stretched beyond r_react cannot break until the spring pulls it back. k_s = 40 keeps this rare. Prediction to watch: in hot vents it is more frequent.

## §7 Temperature landscape (the only energy source)

- §7.1 T(**x**) = T₀ + Σ_v (T_v − T₀) · s(|**x** − **c**_v| / R_v), with s(q) = 1 for q ≤ 0.8, 0 for q ≥ 1.2, and a cubic smoothstep between.
- §7.2 With every T_v = T₀ the universe must relax to equilibrium. Exp-001 tests this.
- §7.3 Nothing else adds or removes energy.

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
| κ₀ | 3 | catalytic lowering scale |
| G₀, G₀ₛ | 4, 3 | base barriers (Form/Break, Swap) |
| G₁ | 9 = G_x + κ₀ − G₀ | kinetic-lock scale (v0.4, §3.7) |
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


---

## v0.4 additions (ADR-0023, arm A)
- **§3.7 Kinetic lock.** ΔG_ab = G₁ · max(0, cos(χ_a + χ_b))⁸ and G₀(a, b) = G₀ + ΔG_ab.
  - The lock is symmetric in a and b. For a uniform angle sum, P(ΔG ≥ ⅔·G₁) = 0.101, so about 10% of type pairs are locked.
  - ΔG enters only G‡ (§6.3), never U. No energy term changes, and the §8 ledger is as in v0.3.
  - Track A tables give ΔG ≥ 0 directly; negative entries are refused.
- **§6.7 unchanged.** The coupled barrier stays max(0, G_x − Λ̂) and does not depend on ΔG. The excitation channel is the route around a lock.
- **§6.9 Nesting.** With G₁ = 0 the dynamics are exactly v0.3, bit for bit. This is a test (oracle M1, GPU nesting hashes, exp-012e smoke).
- **G₁ is the fixed constant 9.** It is not recomputed when G_x, κ₀ or G₀ are overridden.
- **Run label.** A run with the lock on is labelled v0.4. Runs made before acceptance with the lock on are labelled "v0.4-draft"; their dynamics are those of v0.4 arm A or arm F as recorded in the run's config. Only arm A runs are v0.4.
