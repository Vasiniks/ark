# ARK spec v0.1: the laws

- Status: SUPERSEDED by spec-v0.2.md (ADR-0010) · 2026-12-18 · Decisions behind this spec: ADR-0001, ADR-0003, ADR-0004, ADR-0005
- Section numbers (§) are cited by code and tests.

ARK v0.1 is deliberately minimal (ADR-0005): typed atoms, pair forces, bonds, three reaction moves, generic catalysis, and a temperature landscape as the only energy source. Anything not written here does not exist in the simulation.

---

## §1 Units and world

- §1.1 Length unit σ = atom diameter = 1. Energy unit = k_B·T₀ = 1, where T₀ is the background temperature. Mobility unit μ = 1. Time unit τ = σ²/(μ k_B T₀).
- §1.2 The world is a periodic square torus of side L, with minimum-image distances.
- §1.3 The solvent is implicit: it supplies friction and thermal noise and nothing else.

## §2 Atoms

- §2.1 Atom *i* has position **x**ᵢ ∈ [0, L)², type tᵢ ∈ {0, …, K−1}, and a set of bond partners.
- §2.2 Atoms are never created or destroyed, and their types never change. The count of each type is conserved exactly.
- §2.3 Type *t* has valence v_t ∈ {1, 2, 3, 4}: the maximum number of bonds.
- §2.4 Bonds are undirected; at most one bond per pair; no self-bonds.

## §3 Chemistry: traits and tables

A *chemistry* is K, the valences, the type fractions, and a trait vector per type. Every interaction constant is computed from traits by the fixed formulas below. A chemistry is fully determined by a chemistry seed (Track B) or written by hand (Track A, labelled).

- §3.1 Each type *t* has three 2-vectors: **u**_t (contact affinity), **w**_t (bonding character), **k**_t (catalytic character).
- §3.2 Contact affinity between types a, b: ε_ab = ε₀ · (**u**_a · **u**_b). Positive values attract, negative values repel.
- §3.3 Bond energy: B_ab = B₀ − B₁ · (**w**_a · **w**_b). Negative means a stable (exergonic) bond; positive means a high-energy (endergonic) bond.
- §3.4 Catalytic lowering by a nearby atom of type c on a reaction that makes or breaks bond (a, b): λ_c(a, b) = κ₀ · max(0, **k**_c · (**w**_a + **w**_b)) / 2.
- §3.5 Prior for random chemistries (Track B):
  - K ~ Uniform{3, …, 8}.
  - Each trait component ~ Normal(0, 1).
  - Valence ~ Categorical({1: 0.2, 2: 0.4, 3: 0.3, 4: 0.1}).
  - Type fractions ~ Dirichlet(1, …, 1); counts are rounded so that they sum to N.
  - All draws come from Philox keyed by (chemistry_seed, "chem", …).

## §4 Energy

The total potential energy is U = Σ_{non-bonded pairs} U_nb + Σ_{bonds} U_b.

- §4.1 Non-bonded pair at distance r (pairs that are not bonded to each other):
  - Soft core: U_rep(r) = (A/2)(1 − r/σ)² for r < σ, else 0.
  - Contact term: U_con(r) = −ε_ab · φ(r), where φ(r) = 1 for r ≤ σ, φ(r) = (1 − ((r − σ)/(r_c − σ))²)² for σ < r < r_c, and 0 beyond.
  - U_nb = U_rep + U_con.
- §4.2 Bond at distance r: U_b(r) = B_ab + (k_s/2)(r − r₀)². Bonded pairs have no U_nb.
- §4.3 Forces are F = −∇U. Every pair term is smooth and continuous at the cut-offs, so forces stay bounded.

## §5 Motion

Overdamped Langevin (Brownian) dynamics, Euler–Maruyama, Itô convention:

**x**ᵢ ← **x**ᵢ + μ **F**ᵢ Δt + √(2 μ k_B T(**x**ᵢ) Δt) · **ξ**ᵢ, with **ξ**ᵢ ~ N(0, I₂) drawn from Philox(run_seed, step, i, "move").

- §5.1 Positions wrap on the torus after the move.
- §5.2 The energy change of a move step is heat exchanged with the local bath (§8).

## §6 Reactions

Reactions change bonds only; they never move atoms. One reaction sweep runs every n_r motion steps.

- §6.1 **Moves.**
  - *Form*: i + j → i–j. Requires r_ij < r_react, both atoms below their valence, and no existing bond between them.
  - *Break*: i–j → i + j. Requires r_ij < r_react.
  - *Swap* (group transfer): a–b + c → a + b–c. Requires a bonded to b, r_ab < r_react and r_bc < r_react (so the reverse move is always proposable), c below its valence, c not bonded to b, and c ≠ a.
- §6.2 **Proposal.** In a sweep, atoms are visited in a random order (Philox(run_seed, step, "order")). With probability p_att, a visited atom *b* proposes one move:
  - With probability ½ it is a pair move: pick a uniform random neighbour *j* within r_react; propose Break if b–j is bonded, otherwise Form.
  - With probability ½ it is a Swap: pick a uniform random bonded partner *a* and a uniform random neighbour *c* within r_react.

  The neighbour count n_b and the bond count of *b* are the same before and after every move, because positions don't change and Swap keeps b's bond count. So each move and its reverse are proposed with equal probability.
- §6.3 **Barrier.** The base barrier is G_form = G₀ for Form and Break, and G_swap = G₀ₛ for Swap. Catalysis lowers it:
  - Λ(a, b) = Σ λ_{t_c}(t_a, t_b), summed over atoms c ≠ a, b within r_cat of the bond midpoint.
  - Effective barrier for Form/Break of (i, j): G‡ = max(0, G₀ − Λ(i, j)).
  - Effective barrier for Swap: G‡ = max(0, G₀ₛ − (Λ(a, b) + Λ(b, c))/2), with distances measured from atom *b*.

  Λ depends only on positions and types, which a reaction doesn't change, so the barrier is identical for a move and its reverse.
- §6.4 **Acceptance** (transition-state rule). E_i is the energy before the move and E_f after. T is the temperature at the midpoint of the participating atoms:

  P_acc = exp(−[max(E_i, E_f) + G‡ − E_i] / k_B T).

  With G‡ ≥ 0 this is at most 1. The ratio of forward to reverse acceptance is exp(−(E_f − E_i)/k_B T), so detailed balance holds exactly at uniform T. Catalysts change rates, never equilibria.
- §6.5 **Energy of a reaction.** ΔE = E_f − E_i is computed only from the terms that change. Form replaces U_nb(r_ij) with U_b(r_ij); Break does the reverse; Swap does both for (a, b) and (b, c). It is booked as heat taken from the bath at the local temperature (§8).

## §7 Temperature landscape (the only energy source in v0.1)

- §7.1 The background temperature is T₀ = 1. Vents are disks with centre **c**_v, radius R_v and temperature T_v. The local temperature is T(**x**) = T₀ + Σ_v (T_v − T₀) · s(|**x** − **c**_v| / R_v), with smoothstep s(q) = 1 for q ≤ 0.8, falling to 0 at q = 1.2 by a cubic Hermite.
- §7.2 With all T_v = T₀ the universe must relax to equilibrium: the dead-universe control. That is Exp-001.
- §7.3 Hot vents break bonds and populate high-energy states; cooler surroundings relax them. The steady heat flow from hot to cold is the free-energy supply. Nothing else adds or removes energy.

## §8 Energy ledger

- §8.1 Every energy change is heat exchanged with a bath, booked to the bath class of the local temperature: Q_class += ΔE.
  - Move step: each pair term's energy change is split equally between its two atoms, and each half is booked at that atom's position. The sum stays exact.
  - Reaction: booked at the midpoint of the participating atoms.
  - Bath classes in v0.1: "hot" when T > T₀ + 0.05, else "cold". With several vent temperatures, one class per distinct T_v.
- §8.2 Ledger identity: U(t) − U(0) = Σ_class Q_class(t). This is checked by recomputing U from scratch every n_check steps and comparing it with U(0) + Σ booked ΔE. The tolerance is 10⁻⁹·|U| in float64.
- §8.3 Entropy production: Σ_env = −Σ_class Q_class / T_class. The second law requires that it be non-negative on average. At uniform temperature it must go to zero (fluctuations only).
- §8.4 Atom conservation: per-type counts are checked every n_check steps and must match exactly.

## §9 Default physical constants (part of the physics, fixed in v0.1)

| Symbol | Value | Meaning |
|---|---|---|
| A | 25 | soft-core strength |
| r_c | 2.0 | contact cut-off |
| ε₀ | 1.5 | contact affinity scale |
| B₀, B₁ | 0, 4 | bond energy offset and scale |
| k_s, r₀ | 20, 1.0 | bond spring |
| r_react | 1.5 | reaction range |
| r_cat | 2.0 | catalysis range |
| κ₀ | 2.0 | catalytic lowering scale |
| G₀, G₀ₛ | 6, 4 | base barriers (Form/Break, Swap) |
| p_att, n_r | 0.1, 1 | reaction attempt probability per atom per sweep; sweep every step |
| Δt | 0.005 | time step; the oracle must show results are stable at Δt/2 |
| density | 0.4 atoms per σ² (default) | L = √(N/density) |

These may be revised only through an ADR. Exp-001 checks they give a stable, physically sane integrator.

## §10 Determinism (ADR-0003)

- §10.1 Every random number is Philox4x32-10(key = hash(seed, purpose), counter = (step, index, …)).
- §10.2 Reactions are applied sequentially in the visit order of §6.2. The oracle is the reference. The engine may parallelize only by spatial colouring: cells of side ≥ r_react + r_cat, four colour classes, one class per sub-sweep. The order is fixed and documented; engine and oracle must agree statistically and, for the coloured scheme, exactly with an oracle run in the same scheme.
- §10.3 No floating-point atomics may influence state.

## §11 Observation (read-only; ADR-0001 and project law 6)

- §11.1 Molecule = connected component of the bond graph. Identity = Weisfeiler–Lehman hash of the type-labelled graph, three iterations. Only used for counting.
- §11.2 Standard observables, logged every n_obs steps:
  - per-class heat, U, entropy production
  - bond count by type pair
  - molecule size distribution and number of distinct molecule hashes
  - largest molecule size
  - reaction event counts by move type and direction
- §11.3 Compartments (from M3): rasterize bonds as wall segments on a grid of spacing 0.5σ, then flood-fill from the outside. An enclosed region with area ≥ 20σ² is a candidate compartment. It is tracked over time by overlap, and its interior composition is compared with the exterior.
- §11.4 Detectors run on copies or read-only views and can never write simulation state. A test enforces this.

## §12 Deliberately not in v0.1 (ADR-0005)

Bond-angle stiffness, internal excited states, charge, concentration fields, type-dependent mobility, and chemical-potential reservoirs. Each may be added only through an ADR that cites the experiment showing it is needed.
