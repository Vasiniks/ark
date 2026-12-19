# Engine phase 2: reactions on the GPU (design notes)

Goal: run the §6 reaction sweep (Form / Break / Swap, catalysis, transition-state
acceptance) on the GPU after every motion step. It must stay deterministic (§10) and
statistically equal to the oracle. The spec allows only spatial colouring (§10.3).
These notes build on phase 1: cell list, slot/id split, fixed-point ledger. The oracle's
exact sweep contract is in the docstring of `oracle/ark_oracle/reactions.py`.

## 1. What a reaction touches (its footprint)

A proposal by atom b reads and writes these:

| Item | Reads | Writes |
|---|---|---|
| Bond rows and degrees | the participants: {b, j} for a pair move, {a, b, c} for Swap | the participants' rows |
| Positions and types | all atoms within r_react of b; catalysts within r_cat of a midpoint | none (static during a sweep, §6) |
| F_i, E_i | none | the participants' |
| Ledger and event counters | none | integer adds only, so order does not matter |

All participants lie within r_react of b:
- Pair move: r_bj < r_react.
- Swap: r_ab < r_react and r_bc < r_react.

Catalysis (Λ) and T(x) read only static data. So two proposals conflict only if their
participant sets intersect, which requires their proposers to be less than 2·r_react
apart. That is exactly the bound in §10.3.

## 2. Spatial colouring (§10.3)

- **Reaction grid.** A second cell grid with side s ≥ 2·r_react = 3σ and an even number
  of cells per axis: nc_r = the largest even integer ≤ L/3. For L = 100 that gives 32
  cells of side 3.125.
  - Four colours: colour = (cx mod 2) + 2·(cy mod 2).
  - Two cells of the same colour are separated by a full cell, so proposers in them are
    at least s ≥ 2·r_react apart. Their participant sets are disjoint, so cells of one
    colour can run fully in parallel.
  - If nc_r would be odd (or < 2), use 3 colours per axis (9 classes), as the spec says.
- **Order.**
  - Colour classes run in the fixed sequence 0, 1, 2, 3: one dispatch each, one thread
    per cell of that colour.
  - Within a cell, the thread visits its atoms in §6.2 order: ascending word 0 of
    ORDER(s, i), ties by atom id. That is a small per-thread sort; a 3.125² cell holds
    about 4 atoms (at most about 12 at the densest packing). As in the oracle, sort only
    the proposers.
  - Proposals are then applied sequentially inside the thread, immediately, exactly as
    in the oracle.
- **Draws.** Same as the oracle, all keyed by atom id with counter (s, b, 0, 0):
  - PROPOSE: u53(w0, w1) < p_att
  - KIND: u53 < ½
  - PICK1 / PICK2: (w0·n) >> 32, using the `mulhilo` already in engine.wgsl
  - ACCEPT: u53
  - On the GPU, u53 needs a double-u32 comparison. Compare the 53-bit integer
    `(w0 >> 5) * 2^26 + (w1 >> 6)` against a threshold instead of converting to float.
    For `u < p_att` and `u < ½`, precompute the threshold on the host in float64; then
    the coin is bit-identical to the oracle.
  - For acceptance (u < P_acc, with P_acc computed in f32), compare
    `u53_int < ceil(P_acc · 2^53)`.
- **Neighbour list N_b.** All atoms j ≠ b with r_bj < r_react, bonded ones included,
  ascending id.
  - Gather from the phase-1 force cell list (side ≥ 2 ≥ r_react, 3×3 stencil, already
    sorted by id within each cell). Then merge the 9 runs into id order in a per-thread
    array of up to 32 entries, with an overflow flag in the BAD ledger slot.
  - D_b is b's bond row, which is already ascending.
- **Barrier Λ.**
  - Use the oracle's canonical midpoint m = x_lo + ½·minimg(x_hi − x_lo).
  - Sum λ over the 3×3 force-cell stencil around m, excluding participants. Positions
    and types are static, so this is safe in parallel.
  - The sum is in f32, in the oracle's stencil and id order. Forward and reverse moves
    use the identical midpoint, so they get the identical barrier.
- **Bond updates.**
  - Bond rows (partner ids, ascending) use the oracle's insert and remove.
  - The `bslot` row must be updated in the same positions (partner slot = `slot_of[id]`).
    `slot_of` must be initialised to the identity at upload; phase 1 fills it only at
    the first reorder.
- **F and E patch.** After an accepted move, recompute F and E of each participant with
  the phase-1 `force_energy()`, rather than adding the ΔU of the pair.
  - This is valid because a participant's F and E depend only on its own bond row and
    the static positions.
  - It keeps F and E bit-identical to a from-scratch evaluation, so the next motion
    step's integrator line R does not pick up patch rounding.
- **Ledger.**
  - Book the reaction heat as the exact fixed-point change of the participants' energies:
    ΔQ_rxn = Σ_p [fix(E_p') − fix(E_p)]. Book it at the class of T(midpoint) (the Swap
    centroid for Swap), with ΔS = −ΔE/T.
  - Booking what was actually changed keeps §8.3 exact in fixed point.
  - Each cell-thread accumulates int64 partials; then a reduction. All integer.
- **Event counters** (by move, direction, type pair, r-bin): integer atomics into a
  histogram buffer. Integer adds commute, so the result is deterministic.
- **Cost estimate.** About 4 + 1 dispatches per step. With p_att = 0.1 only about 10% of
  atoms propose, and each proposal is O(30) neighbour checks plus O(10) catalyst
  checks. That should be well below the force kernel, so reactions should cost about
  10–25% of a step. Load imbalance between cells is the main risk.
- **Lane use.** One thread per cell uses only ncell/4 lanes. At N = 10⁶ that is about
  6×10⁴ threads, which is still enough to fill the GPU. At N = 10⁴ it is dispatch-bound
  anyway.

## 3. Keeping it statistically equal to the oracle

The coloured sweep visits the same proposals with the same draws, but in a different
order from the oracle's single global sequence (§10.2).

- **Equilibrium is unchanged by construction.**
  - Every individual move satisfies detailed balance at uniform T. Proposals are
    symmetric because positions are frozen and Swap keeps b's degree (§6.2). Acceptance
    is transition-state Metropolis (§6.4).
  - A composition of such moves in *any* order determined independently of the move
    outcomes preserves the stationary distribution. The colour order is determined only
    by positions and the step's draws.
  - So equilibrium bond statistics, molecule distributions, U and g(r) are identical in
    distribution.
- **Kinetics differ only at second order.** The order matters only when two proposals in
  the same sweep touch overlapping atoms. That happens with probability
  O(p_att² · z) per atom per sweep (about 1% at p_att = 0.1). It changes rates and
  flux, not equilibria. In driven runs (vents), even that is a small change to a
  non-equilibrium dynamics, and it is a fixed, documented convention.
- **Exact comparison path (§10.3).**
  - Add a `coloured` sweep mode to the oracle that uses the identical grid, colour
    sequence and in-cell order.
  - Then, for a single sweep from an exported state (f32-exact positions, phase 1's
    exporter), the sets of accepted events must be **identical**. The only exceptions
    are decisions within float rounding of the threshold: |u − P_acc| < ~1e-7 relative,
    because the engine computes P_acc in f32. Expect about 0 to 1 such cases per 10⁶
    proposals; the test should report them, not fail on them.
  - Also check that event counts, bond tables and ledger ΔQ_rxn agree to f32 precision.
- **Statistical tests** to run with `tools/compare_stats.py`, extended:
  1. Equilibrium, uniform T, reactions on: per type pair, the bonded fraction vs r-bin
     against the Boltzmann prediction (`observe.pair_bond_histogram`). Also the
     molecule-size distribution and mean U. GPU coloured vs oracle sequential, 8+ seeds,
     z-scores as in phase 1.
  2. Detailed balance: forward vs reverse event counts per channel (form vs break,
     swap vs its reverse) per r-bin. The flux imbalance should vanish within error for
     both codes. This is exp-001's check 4, reused.
  3. Kinetics: event rates per channel, GPU vs oracle sequential (expect agreement up to
     the O(p_att²) ordering effect; measure it) and GPU vs oracle coloured (expect exact
     agreement in distribution).
  4. Driven (vents): entropy production and Q_hot/Q_cold time series, against a twin run
     with reactions off (spec §5.2 baseline).
- **Determinism.**
  - Phase 1's bit-identity tests extend directly: workgroup size, chunking, reorder
    schedule, and subgroup vs barrier reductions.
  - The reaction grid must be keyed to positions and ids, never to storage slots. The
    per-cell visit order is by (ORDER key, id), which is already id-based.

## 4. Open points to settle before coding

- **Reaction grid vs force grid.**
  - The reaction grid's side (≥ 3) differs from the force grid's (≥ 2). Keep both, or
    use a force grid with side ≥ 3 (fewer, fuller cells: about 2.2× the pair checks in
    the force kernel).
  - Recommended: keep both. The reaction grid needs only a per-cell list of proposers,
    which is a cheap count/scan/scatter of about 10% of atoms.
- **Spec wording.** §10.3 says "within a cell, atoms run in §6.2 order"; the reading
  above is that each cell is processed sequentially by one thread.
- **f32 acceptance.** The threshold edge cases above affect bit-exact equality with an
  oracle f32 mode, but not statistics. Decide whether the oracle's f32 mode should
  compute P_acc in f32 too. With Metal fast-math exp(), even that will not be
  bit-exact; see README caveats.
