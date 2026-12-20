# exp-013: Track B on spec v0.4. Do drawn chemistries store carrier energy far from the vents, and does storage organise the bulk?

- Date: 2026-12-20 · Status: **preregistered (draft, before Ember review)**
- Spec: v0.4 (ADR-0023, arm A, G₁ = 9) with the v0.3 excitation channel on. Track B: drawn chemistries, nothing tuned. The comparison arm is the same chemistry at G₁ = 0, which is v0.3 bit for bit (§6.9).
- Builds on:
  - exp-012e (Track A: in a designed chemistry, locks store: S(100) 0.81, far excess 0.031 per X, z 11);
  - exp-012c (v0.3 Track B: carrier reach 9.8σ, use at distance, organisation 0/8);
  - exp-012d (far-zone catalyst tails in drawn chemistry).

## Question
1. In drawn chemistries that have a **storage-capable pair**, does the drive hold a standing far-zone excess of that pair's bonds because of the lock (as in exp-012e, but with nothing designed)?
2. Does far-zone organisation (exp-012c's O1–O3) differ between G₁ = 9 and G₁ = 0, beyond what the lock alone does without drive?

## Decision informed
- Whether v0.4 storage carries over from Track A to drawn chemistry. If it does and the bulk organises, the condensate detector (STRATEGY item 5) and exp-011a (vent geometry) come back, and an organisation study follows.
- If storage carries over but nothing organises: "storage without organisation" becomes the diagnosis. The next steps are the §3.5 prior review and the time-varying drive question (exp-011b), not more runs of this law set.
- If storage does not carry over: diagnose from the per-chemistry descriptive data (catalyst tails under arm A, carrier loading, valence saturation). The next step is a design question (for example, revisiting arm F with the exp-012e crowd data), with its own ADR.

## Storage-capable pairs (table screen, no compute; done before this README)
A type pair (a, b) is **storage-capable** if, from the chemistry seed's v0.4 tables:
- ΔG_ab ≥ 6 (a lock of at least ⅔·G₁);
- B_ab ≥ 1.5 (the bond holds at least 1.5 kT₀; exp-012e used 3);
- max(E*_a, E*_b) ≥ B_ab (a carrier of the pair can pay for the coupled Form; ADR-0023 R2);
- min(f_a, f_b) ≥ 0.08 (both types common enough to measure).

Screen of exp-003's 120 seeds (1000–1119), script `engine/tools/exp013.py screen`: **27 of 120 qualify (22.5%)**. In seed order: 1000, 1003, 1007, 1011, 1016, 1029, 1034, 1037, 1041, 1043, 1044, 1055, 1060, 1062, 1071, 1073, 1085, 1086, 1089, 1092, 1094, 1095, 1099, 1101, 1102, 1103, 1115. This fraction is itself a Track B map entry: it is a property of the prior and the law, not of any run.

## Chemistries
- **Main set: the first six qualifying seeds in seed order: 1000, 1003, 1007, 1011, 1016, 1029.** No other selection. Seed order is arbitrary with respect to outcome.
- **Extension set** (row 4 only): the next six, 1034, 1037, 1041, 1043, 1044, 1055.
- Every storage-capable pair of a chemistry is tracked. A chemistry with two pairs (1000, 1007, 1016, 1029) uses the pair with the larger B as its **primary pair** (ties: lower a, then lower b), and reports the other descriptively.

## Outcome → action
Per chemistry s, with primary pair (a, b):
- X_s(G₁) = [far-zone a–b bonds per far atom of the scarcer of a, b in D] − [the same in E].
- **Excess Δ_s = X_s(9) − X_s(0)**, from paired 100 τ blocks over the late window (15 blocks), t with df 14 converted to z.
- **Chemistry s stores** if Δ_s ≥ max(0.05 × [far a–b per far scarce atom in D at G₁ = 0], 1e-3) **and** z ≥ 3.5. The z threshold is Bonferroni over 6 chemistries at a family-wise α of about 0.01 (one-sided).
- **Organisation effect** in chemistry s: any of O1, O2, O3 (exp-012c definitions, far zone, composition-standardised to the G₁ = 0 D arm) with a difference of differences [D9 − D0] − [E9 − E0] of |Δ| ≥ 0.05 relative to D0, and |z| ≥ 3.8. The z threshold is Bonferroni over 6 chemistries × 3 metrics, two-sided, family-wise α of about 0.01.

Rows are applied in order; the first that matches decides.

| Row | Condition | Action |
|---|---|---|
| 1 | **Check fails.** The ledger does not close in some run; or the G₁ = 0 / lock-off nesting smoke is not bit-identical; or in an E arm (uniform T) the primary-pair far−near gradient has \|z\| > 3. | Stop and debug. Nothing is interpreted. |
| 2 | **Storage carries over and organises:** ≥ 3 of 6 chemistries store, and ≥ 1 storing chemistry shows an organisation effect. | Record "drawn chemistry stores, and storage organises the bulk". Next: build the condensate detector; unpark exp-011a; preregister an organisation study on v0.4. |
| 3 | **Storage without organisation:** ≥ 3 of 6 store, and no chemistry shows an organisation effect. | Record "storage carries over; organisation does not follow at N = 10⁴, 3000 τ". Next: STRATEGY turns to the §3.5 prior review and to exp-011b (time-varying drive), each with its own value-of-information check. |
| 4 | **Mixed:** exactly 2 of 6 store. | Run the extension set (six more, same design) and apply rows 2, 3 and 5 to the 12 chemistries with thresholds of ≥ 6 and ≤ 2 of 12; Bonferroni is recomputed over 12. If it stays mixed, record the storing fraction with its CI as the result, and compare storers and non-storers descriptively. |
| 5 | **Storage does not carry over:** ≤ 1 of 6 store. | Record "Track A storage does not carry over to drawn chemistry". Diagnose from the descriptive data (below). Next: a design question with its own ADR, not more runs. |

## Hypothesis (predictions)
- **Storage: row 2 or 3, at about 65% together.** The exp-012e mechanism needs a carrier near the pair, a lock, and a catalyst tail that is not too heavy. Here the carrier is one of the pair's own types (in exp-012e the carrier was X and the acceptor was A: the same structure). Prediction: 4 of 6 store.
  - Reasons a chemistry may fail: few carriers loaded at T_v = 3 when E* is high (P(excited) at T = 3 is about e^{−E*/3}); the pair's types bound up in clusters near valence; or a catalyst tail under arm A (exp-012e crowd set).
- **Organisation: row 3 more likely than row 2 (about 45% against 20%).** A standing excess of one bond type at a few percent per atom is small next to exp-012c's detectable effects (0.1–1.4%). It may still show in O3, the far-zone stored bond energy, since O3 is sensitive to exactly what storage adds. **Prediction: O3 is the metric most likely to move.**
- Row 5 at about 15%.

## Setup
**Physics.** As exp-012c:
- N = 10,000, L = 158.11σ, density 0.4, Δt = 0.001, k_att = 100/τ;
- 4 vents, R_v = 8, at the quarter points;
- excitation channel on (p_x = k_att·Δt, G_x = 10, drawn E*).
- **G₁ = 9, arm A** in the locked arms (drawn χ, CHEM group 5); **G₁ = 0** in the twins.

**Arms** per chemistry s (2×2):

| Arm | G₁ | T_v | Start state | Role |
|---|---|---|---|---|
| D9 | 9 | 3 | exp-003-c<s>-D final (700 τ) | the test |
| E9 | 9 | 1 | exp-003-c<s>-E final | the lock without drive (slower relaxation of the start state) |
| D0 | 0 | 3 | exp-003-c<s>-D final | the drive without the lock (v0.3) |
| E0 | 0 | 1 | exp-003-c<s>-E final | baseline |

- **Why E arms are needed.** The lock slows relaxation, so D9 − D0 alone would mix storage with leftover memory of the start state. The difference of differences removes the start-state memory that the lock preserves equally with and without drive.
- **Common random numbers:** run seed 1, counters continuing from step 700,000 (as exp-012c). D9 and D0 share every motion and reaction random number; so do E9 and E0.
- **Length:** 3000 τ past the start (total age 3700 τ). **Late window [1500, 3000] τ**, 15 blocks of 100 τ, as exp-012e. The exp-010b long-run modifier (≥ 5000 τ) applied to organisation detection at v0.3. Here it is relaxed to 3000 τ past start, with this reason: exp-012e showed the locked stock reaches a plateau within the window (last-500 τ Δ ≈ full-window Δ), and a 5000 τ length would put the main set at about 6 h. This is a deliberate deviation from the modifier, decided before any run.
- **Far zone:** d ≥ ℓ_S = 4.7σ from the vent edge (r_e = 9.6σ), as before.

**Observation** (read-only):
- event histogram with xpair, 0.4σ bins, every 25 τ;
- profile with exc and per-type atoms and bonds, every τ;
- **snapshots every 10 τ in the late window** (151 per run), for the pair stock, S(100) and O2.

## Measurements
- **Primary:** Δ_s as defined above, per chemistry, for the primary pair.
- **Persistence S_s(100)** (descriptive here; exp-012e's definition, R1 continuity rule): the fraction of far-zone primary-pair bonds present at t that are present at every 10 τ snapshot to t + 100 τ, non-overlapping windows, D9 and D0.
- **Carrier attribution:** far-zone coupled Forms of the primary pair per far scarce atom per τ, D9, with the coupled share of far births.
- **Organisation O1–O3** as exp-012c (composition-standardised to D0's far-zone type fractions), with the difference of differences above, paired 100 τ blocks, t(14).
- **Descriptive, for diagnosis:**
  - the excited fraction of each pair type in the core and the far zone (carrier loading);
  - the catalyst census at far primary-pair bonds: Λ distribution and P(Λ ≥ 2κ₀) (arm A leak);
  - the fraction of each pair type at full valence;
  - the far stock profile of the primary pair against d, all four arms;
  - secondary pairs: the same Δ, without a decision role;
  - the E9 drift (last 500 τ − first 500 τ, relative), and Δ_s from the last 500 τ.

## Compute budget
- Throughput: exp-012e ran 3000 τ per run in about 37 min with 4 concurrent jobs (excitation on, N = 10⁴); the lock costs nothing measurable.
- **Main set:** 6 chemistries × 4 arms = 24 runs × 3 M steps = 6 batches ≈ **3.7 h**.
- **Extension (row 4 only):** another 3.7 h.
- Disk: about 50 MB per run (snapshots, histogram), about 1.2 GB.

## Pilot and stopping rule
- **Preconditions:** runner selftest passes; smoke: for one chemistry, a 20 τ G₁ = 0 run hashes identically to the same run with the lock flag off, and a 20 τ G₁ = 9 run's ledger closes.
- **Pilot:** chemistries 1000 and 1003, all four arms (8 runs, 2 batches, about 75 min), full length; these are part of the main set. `analyze --pilot` writes only: ledger checks; the far coupled Form count of the primary pair in D9; the excited fraction of the pair types in the core; steps/s.
- **Stop rule:** if the far coupled primary-pair Forms in D9 are 0 in both pilot chemistries, the carrier route to the pair does not operate in drawn chemistry. Then stop, record row 5 for the pilot chemistries as a diagnosed finding, and diagnose before spending the main budget. Otherwise run the remaining four chemistries unchanged.

## Pass / fail thresholds
The rows above.

## Deviations (added after running; never edit the sections above)

## Result
Not run.
