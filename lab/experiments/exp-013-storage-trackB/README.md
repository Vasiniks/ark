# exp-013: Track B on spec v0.4. Do drawn chemistries store carrier energy far from the vents, and does storage organise the bulk?

- Date: 2026-12-20 · Status: **done 2026-12-21, row 5 (storage does not carry over)**; was preregistered (draft 570885e; Ember prereg review docs/reviews/2026-12-20-exp-013.md, agree with fixes; amendments below, before any run)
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

## Pre-run amendments (prereg review; added before any run)
- **R1. Organisation floor, and storage is not organisation.**
  - O3 (far ΣB per atom) and O1 (far bonds per atom) increase mechanically when the primary pair is stored. That is storage restated, not organisation.
  - So the **decision versions of O1 and O3 exclude bonds of every storage-capable pair** of the chemistry. The versions that include them are reported descriptively. O2 (molecule size) is kept as is.
  - The practical floor for an organisation effect is lowered from 0.05 to **|Δ| ≥ 0.02** relative to D0, with |z| ≥ 3.8 unchanged.
  - Reason: exp-012c could detect 0.1–1.4%, so 0.05 would make rows 2 and 3 almost indistinguishable. A 2% change in far-zone bonding or molecule size, beyond the stored bonds themselves, is a real change in organisation.
- **R2. Last-500 τ check is part of "stores".**
  - Chemistry s counts as storing only if the full-window test passes **and** Δ_s from the last 500 τ (blocks 11–15) is ≥ the same floor.
  - There is no z requirement on the last-500 value: it has 5 blocks and serves as a bias check.
  - The E9 drift (last 500 − first 500, relative) is reported per chemistry.
- **R3. Power is reported, not tuned.**
  - The pilot reports the block SE of Δ_s for 1000 and 1003, and the implied minimum detectable Δ at z = 3.5.
  - The block length stays 100 τ. The review's option to switch to 50 τ blocks after seeing pilot data is **not adopted**, because it would be an analysis choice made after seeing data.
  - If the minimum detectable Δ exceeds the floor, that is written in Deviations before the main set runs, and the main set runs unchanged.
- **R4. The lock reaches the engine.** The smoke additionally checks, for one chemistry:
  - the exported ΔG table equals the oracle's `Chemistry.lock_table()` for that seed (CHEM group 5, G₁ = 9), exactly;
  - in a 20 τ D9 run, plain Forms of the primary pair are suppressed against D0 while the ledger closes.
- **R5. Denominator.**
  - The **scarce type** of a pair is fixed per chemistry: the type of the pair with the smaller global fraction (ties: lower type index).
  - The denominator of the stock is the far-zone count of that type **in the same snapshot**. Blocks are paired by index across the four arms.
  - The 1e-3 floor is about 1e-3 × (far scarce atoms) bonds. Its value in bonds is reported per chemistry.
  - For a homo-pair (a = a), the stock is a–a bonds per far a atom.
- **Not adopted.** A random sample instead of seed order: seeds are already Philox draws, so seed order is a random order. The global (not far-zone) fraction in the screen is kept: it is a property of the tables, fixed before any run. Far-zone fractions are reported descriptively.

## Pre-run amendment A2 (tool build and smoke findings; added before any run)
The runner build (engine/tools/exp013.py, selftest 117/117, GPU smoke 14/14) found four problems in the text above. No experiment data has been seen; the smoke is 20 τ of chemistry 1003.
- **A2.1 Seeds.**
  - exp-003's chemistry seeds are **1001–1120**, not 1000–1119 (exp003.py), so seed 1000 has no start state. This was my error in the screen.
  - Rescreened over 1001–1120 with the same rule: **26 of 120 qualify (21.7%)**: 1003, 1007, 1011, 1016, 1029, 1034, 1037, 1041, 1043, 1044, 1055, 1060, 1062, 1071, 1073, 1085, 1086, 1089, 1092, 1094, 1095, 1099, 1101, 1102, 1103, 1115.
  - **Main set: 1003, 1007, 1011, 1016, 1029, 1034. Pilot: 1003, 1007. Extension: 1037, 1041, 1043, 1044, 1055, 1060.** The rule is unchanged: the first qualifying seeds in seed order.
- **A2.2 Autocorrelation.** Locked bonds live of order 10³ τ (the smoke D9 shows S(100) ≈ 0.95), so 100 τ blocks are not independent, and a t(14) z overstates significance.
  - Every block-based z in this experiment (Δ_s, the last-500 check, O1–O3, the row 1 gradient) uses an **AR(1)-corrected effective sample size**.
  - For the paired-difference block series d_1…d_n: ρ̂ is its lag-1 autocorrelation, clipped to [0, 0.95]. Then n_eff = n·(1 − ρ̂)/(1 + ρ̂), floored at 2. SE = sd(d)/√n_eff, df = n_eff − 1, and t → z as before.
  - The uncorrected z is reported alongside.
- **A2.3 Floor in bonds.** The 1e-3 per far scarce atom floor is about 1–3 bonds, which is meaningless for frozen bonds.
  - It is replaced by **Δ_s × (mean far scarce-atom count in D) ≥ 10 bonds**, together with the 5% relative floor (both required). The R2 last-500 check uses the same floor.
  - Stocks, Δ_s and floors are reported in bonds as well as per atom.
- **A2.4 Row 1 gradient check.** One frozen bond in a near zone with few bonds gives |z| ≫ 3 with no gradient (selftest: z = −15.9 at 0.1 near bonds).
  - The check fires only if |z| > 3 (A2.2-corrected) **and** the near−far difference in per-atom stock, times the near-zone scarce-atom count, is ≥ 5 bonds.
- **A2.5 α wording.** z ≥ 3.5 one-sided over 6 tests is a family-wise α of about 0.0014, and z ≥ 3.8 two-sided over 18 is about 0.0026, not "about 0.01" as written. The thresholds stand. They are stricter than the text said.
- **A2.6 Budget.** Measured throughput with 4 concurrent jobs is about 1140 steps/s per job, so the main set projects to 4.4 h, the pilot to 1.5 h.
  - Reason for exceeding 4 h: the 2×2 is the minimum design (the E arms carry the start-state memory, review item 4), and six chemistries is the minimum for the 3-of-6 rows. The pilot gates the main set.
- **A2.7 Resolved ambiguities in the tool** (exp013.py docstring A1–A16) are adopted as written, among them:
  - the G₁ = 0 arms run lock-on with a G₁ = 0 override, which is bit-identical to lock-off (smoke);
  - bonds are zoned by midpoint;
  - the decision versions of O1/O3 come from snapshots;
  - "≥ 3 store but only non-storing chemistries organise" is recorded as row 3 with a flag;
  - a 12-chemistry extension keeps the implied α (z 3.68 / 3.97).
- **Expectation, stated now.** The primary pairs are endergonic, and start states hold 0–13 far bonds of them. A null in a chemistry may therefore mean "storage too sparse to see at N = 10⁴". The descriptive stocks in bonds will distinguish that from "no storage mechanism" (far coupled Forms, S(100)).

## Pre-run amendment A3 (Ember review of A2; added before any run)
Review: docs/reviews/2026-12-20-exp-013.md (second part), **agree with fixes F1–F4**.
- **F1.** The ρ̂ upper clip is 0.98, not 0.95. Decision blocks stay 100 τ: 5 × 300 τ blocks would leave too few points to estimate ρ̂ at all. Corrected and uncorrected z are always reported side by side.
- **F2.** Any decision z where the clip or the n_eff ≥ 2 floor binds is flagged per chemistry in the Result.
  - Note on direction: at the floor, df = 1, and z ≥ 3.5 then needs t ≈ 10³. So a near-frozen series cannot pass. In practice the floor makes the test conservative, not anti-conservative.
- **F3.** The floors are Δ × (mean far scarce-atom count per snapshot in **D0**, as defined in R5) ≥ 10 bonds for storage and ≥ 5 bonds for the row 1 gradient (near-zone count of D0's E twin, E0).
- **F4.** Every non-storing chemistry is assigned one null mode, reported in the Result and carried into STRATEGY:
  - (i) **no mechanism:** zero far coupled Forms of the primary pair in D9;
  - (ii) **sparse:** coupled Forms exist, but the mean far D9 stock is < 10 bonds;
  - (iii) **undetected:** the stock is ≥ 10 bonds, but the floor or the z test fails.

## Pre-run amendment A4 (calibration finding from the tool; added before any run)
- **Finding (exp013.py selftest A21).** Over 15 blocks, the AR(1)-corrected z is still anti-conservative, because ρ̂ is biased low at n = 15. Under an AR(1) null, P(z ≥ 3.5) against a nominal 2.3e-4 is:
  - ρ = 0.5: 0.005 (uncorrected 0.015);
  - ρ = 0.7: 0.015 (uncorrected 0.056);
  - ρ = 0.9: 0.040 (uncorrected 0.21).
- Also, the 0.98 clip cannot bind at n = 15: the maximum lag-1 ρ̂ is cos(π/8) = 0.924. The n_eff ≥ 2 floor binds from ρ̂ > 0.765.
- **Consequence.** The z test is a screen, not a calibrated error rate. The **bond floors (10 storage, 5 gradient) and the last-500 floor are the primary guard**, and the Result will say so.
- **Added rule: replicate confirmation.** Every chemistry that meets "stores" in the main analysis is re-run with **run seed 2** (all four arms, same start states, same length). It counts as storing in the row decision only if the seed-2 replicate also clears the 10-bond floor and the 5% relative floor, with Δ of the same sign. No z is required for the replicate.
  - This adds about 0.7 h of GPU per storing chemistry.
  - It is stricter than the text above, and it can only move a chemistry from "stores" to "not stores".
  - The row is decided after the replicates.

## Deviations (added after running; never edit the sections above)
- **D1. Pilot checker fix (E\* parse tolerance).**
  - What happened: all four c1007 pilot runs finished with rc = 0, but the runner's config check rejected them.
  - Cause: one E\* value (type 1) was read back 1 ULP off: 0x1.f27a560405d7b vs 0x1.f27a560405d7a, a 4.4e-16 difference. This is the same serde_json float-parse quirk the check already allowed for ΔG.
  - Why physics is unaffected: the kernels use E\* as f32, and the f32 values are identical.
  - Fix: `check_config` now gives E\* the ΔG tolerance (≤ 1e-12 and f32-identical).
  - The four runs were marked done in place, not re-run. Their sidecars note this. Selftest still passes 142/142.
  - Evidence (R1): the c1007 engine config's E\* and the export's E\* are equal after the f32 cast for all five types, checked by `check_config`'s `np.array_equal(...astype(np.float32))`. The ledger's f32-E\* nominal closure is ≤ 4e-12 kT in every c1007 arm (pilot-diagnostics.json).
  - Marking done without a re-run is acceptable only with this kind of f32-equality evidence; it is not a general precedent.
- **D2. R3 power note (pilot, before the main set).**
  - The stop rule did not fire. Far coupled primary-pair Forms in D9 (late window): 1003 had 15, 1007 had 63.
  - Ledgers close in all 8 runs.
  - Block SE of Δ_s with AR(1) correction:
    - 1003: 4.6e-4 (ρ̂ 0.36).
    - 1007: 5.6e-4 (ρ̂ 0.50).
  - Minimum detectable Δ at z = 3.5:
    - 1003: 1.6e-3, or 2.1 bonds.
    - 1007: 2.0e-3, or 5.6 bonds.
  - So the z screen has power below the 10-bond floor in both chemistries. The floor, not z, is the binding guard, as A4 expected.
  - Mean far primary-pair stocks are small (3–9 bonds in every arm). Expect null mode (ii) "sparse" to be common.
  - Main set launched unchanged.

## Result
Run 2026-12-20/21. 16 main + 8 pilot runs, 3000 τ each, git 29769d3; analysis `exp013.py analyze` (result.json, media/).

**Row 1 checks pass.** Ledgers close in all 24 runs. The E-arm gradient check never binds: every E-arm primary stock is < 5 bonds or |z| ≤ 3.

**Row 5: 0 of 6 chemistries store.** No chemistry shows an organisation effect.

| chem | pair | Δ (bonds) | far D9 / D0 bonds | z | null mode |
|---|---|---|---|---|---|
| 1003 | 4–5 | +1.6 | 4.6 / 3.1 | 2.1 | ii sparse |
| 1007 | 0–1 | −1.3 | 9.0 / 9.1 | −0.7 | ii sparse |
| 1011 | 1–1 | +3.8 | 11.0 / 6.4 | 1.1 | iii undetected |
| 1016 | 0–5 | +0.2 | 0.5 / 0.4 | 1.1 | ii sparse |
| 1029 | 2–6 | +0.1 | 0.5 / 0.5 | 0.4 | ii sparse |
| 1034 | 6–6 | +3.9 | 40.3 / 35.8 | 0.6 | iii undetected |

No chemistry reaches the 10-bond floor. The largest excess is about 4 bonds, in 1011 and 1034. The seed-2 replicate rule (A4) is not triggered.
- **Floor dominance (R4).** The binding floor is 10 bonds in all six chemistries; the 5% relative floor is ≤ 10 bonds everywhere. The pilot's minimum detectable Δ at z = 3.5 is 2.1 bonds (1003) and 5.6 bonds (1007), both below the floor, so z never decides alone, as A4 expected.
- **Last-500 τ excess (R3):** 1003 1.7, 1007 1.9, 1011 8.4, 1016 0.4, 1029 0.2, 1034 3.4 bonds. 1011 comes closest to the floor but stays under it.
- **Secondary pairs (R2), descriptive:**
  - 1007 (3–3): Δ −1.5e-4 per scarce atom, z_unc −0.6.
  - 1016 (3–5): Δ +4.7e-4, z_unc 1.7.
  - 1029 (2–7): Δ +1.9e-4, z_unc 0.5.
  - None approaches storage.
- **Organisation, closest approach (R5):** 1011 O3 Δ +2.4% (z 3.48) and O1 Δ −1.1% (z −3.42). Both are below |z| ≥ 3.8, and O1 is below the 0.02 floor. The next closest is 1034 (|z| ≤ 2.8). No organisation effect.

**Diagnosis (descriptive data, late window, D9 far zone).**
1. **The lock works bond by bond.** Primary-pair bonds born far survive 100 τ with S = 0.33 / 0.78 / 0.47 in 1003 / 1011 / 1034. At G₁ = 0 the value is 0.00 in every chemistry. In 1007, 1016 and 1029 the pair's χ makes the lock weak or the stock tiny, so S ≈ 0.
2. **Few locked bonds are made by energised atoms.** Coupled primary-pair Forms over the 1500 τ late window range from 4 (1011) to 63 (1007). Only about 1–4% of far atoms of the pair's types are excited; near the vents the figure is 9–25%.
3. **Detailed balance cuts ordinary formation by the same factor.** Plain primary-pair Forms fall roughly 10²–10⁴× from D0 to D9; for example 1003 falls from 13 140 to 15, and 1034 from 151 367 to 56. A hard-to-break bond is equally hard to make by ordinary collisions.
4. **So the stock barely changes; it freezes.** The far pair stock stays near its G₁ = 0 level and stops turning over. Energy stored = coupled births × lifetime. Lifetime goes up; births stay rare, because energised atoms far from the vents are rare.
5. **Why Track A stored.** exp-012e's designed chemistry put the pair at high abundance, with E\* above the bond energy. That design maximised coupled births. In drawn chemistries the storage-capable pair is usually scarce, or already valence-saturated with other partners. For example, in the far zone, type 1 in 1007 and type 6 in 1029 spend 79% and 78% of the time valence-saturated (R3). The same figure is 22% for type 5 in 1003, 21% for type 1 in 1011, and 49% for type 0 in 1016. It is 1% for type 6 in 1034, the one chemistry with a sizeable far stock (40 bonds).

6. **Rate and lifetime are both small (reviewer note).** Far coupled flux is about 1e-6 to 3e-5 per scarce atom per τ. Even with a ~100 τ lifetime, that gives 1e-4 to 3e-3 per atom, or 0.1–4 bonds, which is the size of the excess actually seen.

**Interpretation.** Kinetic locks are a working storage mechanism, but in drawn chemistry the bottleneck is supply, not lifetime. Too few energised atoms reach the far zone to load the locks there. Per row 5, the next step is a design question with its own ADR, not more runs.

**Caveats.**
- N = 10⁴ and 1500 τ late window.
- Only one primary pair per chemistry is tested.
- Mode iii in 1011 and 1034 means a real but small (~4-bond) excess may exist below the floor.
