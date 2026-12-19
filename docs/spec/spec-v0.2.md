# ARK spec v0.2: the laws

- Status: current, **v0.2.3** · 2026-12-19 · Supersedes v0.1 (ADR-0010). v0.2.1 replaces the v0.2 core (ADR-0011). v0.2.2 replaces the motion integrator (ADR-0012). **v0.2.3** defines reaction attempts per unit time (ADR-0015).
- Decisions behind this spec: ADR-0001, ADR-0003, ADR-0004, ADR-0005, ADR-0009, ADR-0010
- Section numbers (§) are cited by code and tests.

ARK is deliberately minimal (ADR-0005): typed atoms, pair forces, bonds, three reaction moves, generic catalysis, and a temperature landscape as the only energy source. Anything not written here does not exist in the simulation.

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

- §3.1 Type *t* has a contact angle θ_t, a bond angle φ_t and a catalytic angle ψ_t, each in [0, 2π).
- §3.2 Contact affinity: ε_ab = ε₀ · cos(θ_a + θ_b). Positive values attract.
  - Because the form is indefinite, like–like can repel and complementary pairs (θ_b ≈ −θ_a) attract most. Demixing is not built in.
- §3.3 Bond energy: B_ab = −B₁ · cos(φ_a + φ_b), so B ∈ [−B₁, +B₁].
  - Negative means stable (exergonic); positive means high-energy (endergonic).
  - Complementary bonding is possible; homo-bonds are not favoured by construction.
- §3.4 Catalysis: an atom of type c near a reaction that makes or breaks bond (a, b) lowers its barrier by λ_c(a, b) = κ₀ · max(0, cos(ψ_c − φ_a − φ_b))⁸.
  - The 8th power makes catalysis specific: only types whose ψ lines up with the bond's angle sum catalyse it noticeably.
- §3.5 Prior for random chemistries (Track B):
  - K ~ Uniform{3, …, 8}.
  - Angles ~ Uniform[0, 2π).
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
  - Form/Break: G‡ = max(0, G₀ − Λ(i, j)).
  - Swap: G‡ = max(0, G₀ₛ − (Λ(a, b) + Λ(b, c))/2), each Λ about its own midpoint, excluding a, b and c.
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
- §8.3 **Identity.** U(t) − U(0) = Q_total(t) + R_total(t). It is checked every n_check steps by recomputing U from scratch. Tolerance: 10⁻⁹·max(1, |U|). Accumulators use Kahan summation in float64 (oracle) or int64 fixed point (engine; see §10.4).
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

- Absent: bond-angle stiffness, excited states, charge, concentration fields, type-dependent mobility, chemical-potential reservoirs, bond–bond excluded volume.
- Prediction (from the v0.1 review): without angle stiffness, chains in implicit solvent make micelles and clumps, not bilayers. Bonds can cross, so walls are porous, and compartments may be transient. M3 tests this; if confirmed, the candidate v0.3 additions are angle stiffness and bond excluded volume, each with its own ADR.
