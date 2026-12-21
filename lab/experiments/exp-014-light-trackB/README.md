# exp-014: Track B with light (ADR-0024). Does a drive everywhere load the locks in the bulk, and does the bulk organise?

- **Status:** done 2026-12-21, **row 5** (1 of 6 stores: 1034, replicate confirmed). Preregistered 2026-12-21 (draft 04e981f). Ember prereg review: docs/reviews/2026-12-21-exp-014.md, **agree with fixes**; F1–F7 are applied as amendment A1, before any run. ADR-0024 is implemented in 54999bd.
- **Spec:** v0.5-draft (v0.4 plus ADR-0024 light, T_L = 3). **Track:** B (drawn).
- **Builds on:**
  - exp-013 (row 5: locks persist bond by bond, but energised atoms far from the vents are rare, so storage is supply-limited);
  - ADR-0024 and its review (docs/reviews/2026-12-21-adr-0024.md, R1–R8).

## Question
1. With light on, does drawn chemistry hold a standing far-zone excess of locked primary-pair bonds, relative to light off and to G₁ = 0?
2. Does the far bulk organise under light, beyond what light does without locks?

## Decision informed
- Accept or reject ADR-0024 (spec v0.5). The acceptance bar is set in the ADR: a lock excess above the floor in ≥ 3 of 6 chemistries, with ledgers closed.
- The STRATEGY queue after that: the condensate detector and an organisation study; or day/night and scale; or a new design question.

## Chemistries and pairs
- The **same six chemistries and primary pairs as exp-013**, for a direct before-and-after comparison: 1003 (4–5), 1007 (0–1), 1011 (1–1), 1016 (0–5), 1029 (2–6), 1034 (6–6). Secondary pairs are reported descriptively, as in exp-013.
- **Extension set** (row 4 only): exp-013's extension seeds, 1037, 1041, 1043, 1044, 1055, 1060. These are fresh: they have never been run on v0.4.

## Setup
**Physics.** Exactly as exp-013's D arms:
- N = 10⁴, L = 158.11σ;
- 4 vents with T_v = 3, R_v = 8;
- excitation on (G_x = 10, drawn E\*);
- arm A locks.

The only new factor is **light**: T_L = 3 for the Flip move (ADR-0024) when on.

**Arms** per chemistry s (2×2, light × lock):

| Arm | Light | G₁ | Source |
|---|---|---|---|
| L9 | on | 9 | **new run** |
| L0 | on | 0 | **new run** |
| O9 | off | 9 | **reused:** exp-013 run exp-013-c<s>-D9 |
| O0 | off | 0 | **reused:** exp-013 run exp-013-c<s>-D0 |

- **Why the reuse is valid.** With light off, v0.5 is v0.4 bit for bit (ADR-0024 R2, tested). The new runs use the same start states (exp-003 D, 700 τ), run seed 1, counters from step 700 000, length 3000 τ, and observation cadence as exp-013. So the light-off arms already exist. This halves the compute. The smoke checks it (below).
- **Late window** [1500, 3000] τ, 15 blocks of 100 τ, as exp-013.
- **Far zone:** d ≥ 4.7σ from the vent edge, as exp-013. With light on, the far zone is driven too. It is kept so that the numbers compare directly with exp-013. Whole-world versions are reported descriptively.

## Outcome → action
Per chemistry s, primary pair (a, b):
- X_s(G₁) = [far a–b bonds per far scarce atom, light on] − [the same, light off].
- **Δ_s = X_s(9) − X_s(0)** (difference of differences), from paired 100 τ blocks.
- **Stores** if Δ_s × (far scarce atoms in O0) ≥ 10 bonds **and** Δ_s ≥ 5% of the O0 stock per atom **and** z ≥ 3.5, and the last-500 τ Δ also clears the 10-bond floor.
  - z is the screen, with the AR(1)-corrected SE as in exp-013 A2/A3. The bond floors are the primary guard (exp-013 A4).
  - Every storing chemistry is confirmed with a **run-seed-2 replicate**: L9 and L0 at seed 2, against the seed-1 O arms. The replicate must clear both floors with the same sign. No z is required.
- **Organisation effect:** O1–O3 decision versions, which exclude storage-capable bonds (exp-013 R1, ADR-0024 R6).
  - The contrast is [L9 − O9], the effect of light in the full v0.5 world. It counts if |Δ| ≥ 0.02 relative to O9 and |z| ≥ 3.8.
  - [L0 − O0] (light without locks) and the interaction are descriptive.

Rows are applied in order; the first that matches decides.

| Row | Condition | Action |
|---|---|---|
| 1 | **Check fails:** a ledger does not close (including Q_light); the light-off smoke does not reproduce exp-013's D9 hash; the equilibrium smoke fails; or the far excited fraction in L0 is off the 1/(1 + e^{E*/T_L}) prediction by more than its stated tolerance in a dilute-type check. | Stop and debug. Nothing is interpreted. |
| 2 | ≥ 3 of 6 store, and ≥ 1 storing chemistry organises. | **Accept ADR-0024** (spec v0.5). Next: condensate detector and an organisation study on v0.5. |
| 3 | ≥ 3 of 6 store, none organises. | **Accept ADR-0024.** Record "light gives bulk storage; no organisation at N = 10⁴, 3000 τ". Next: day/night (light on and off in time) and scale (larger N), each value-checked. |
| 4 | Exactly 2 of 6 store. | Run the extension set (24 new runs; see A1 F5) and apply rows 2, 3 and 5 at ≥ 6 and ≤ 2 of 12. If it stays mixed, report the storing fraction with its CI and compare storers with non-storers. |
| 5 | ≤ 1 of 6 store. | ADR-0024 is not accepted as is. Diagnose with the R5 measurements: did light raise the far excited fraction, the coupled-Form rate, or neither? Next: a design question. |

## Hypothesis (predictions, before any run)
- **Supply rises.** The far excited fraction in L arms is 9–27% per type, following 1/(1 + e^{E*/3}), against 1–4% in O arms.
- **Coupled-Form rate.** Far coupled primary-pair Forms in L9 are 5–15× those in O9 (ADR-0024 R4).
- **Storage:**
  - rows 2 + 3 together at about 55%;
  - expected excess 20–60 bonds in the chemistries where the lock is strong (1003, 1011, 1034);
  - 1016 and 1029 likely stay sparse (stocks < 1 bond).
- **Organisation:** row 3 is more likely than row 2 (about 40% against 15%). Row 5 is about 30%. Row 4 is the remainder.

## Compute budget
- **New runs:** 6 chemistries × 2 arms = 12 runs × 3 M steps. The light channel adds flip work, so expect 0.7–1× exp-013's throughput: 3 batches of about 1–1.4 h ≈ **3–4.5 h**.
  - The budget may exceed 4 h only through slower throughput. The design is already halved by the reuse.
- **Seed-2 replicates:** about 0.5 h per storing chemistry (2 runs).
- **Extension (row 4 only):** 24 runs, because these chemistries have no exp-013 runs, ≈ 6–9 h. That will need its own reason if triggered.

## Pilot and stopping rule
- **Preconditions:**
  - the ADR-0024 oracle and engine tests pass;
  - the exp014 tool selftest passes;
  - **smoke** on c1003, each check for 20 τ:
    - light off reproduces exp-013-c1003-D9's first 20 τ (same state hash);
    - light on closes the ledger, including Q_light;
    - light on at T_L = 1 with T_v = 1 is at equilibrium.
- **Pilot:** 1003 and 1007, L9 and L0 (4 runs, 1 batch), full length; these runs are part of the main set. `analyze --pilot` reports only:
  - ledger checks;
  - far excited fraction per pair type (L against O);
  - far coupled primary-pair Forms in L9 against O9;
  - steps/s;
  - block SE (power note).
- **Stop rule:** stop and diagnose before the main set in either case:
  - in both pilot chemistries, the far excited fraction of the pair types in L arms is < 3× that in the O arms (light is not reaching the bulk);
  - far coupled primary-pair Forms in L9 are ≤ O9 in both (supply rose but conversion did not).

## Measurements
- **Primary:** Δ_s as above.
- **ADR-0024 R5:**
  - flip up and down counts with light;
  - far excited fraction per type against 1/(1 + e^{E*/T_L});
  - far coupled Forms and Breaks of the primary pair, and the coupled share of births;
  - branching (coupled Forms per flip-up);
  - S(100) of far primary-pair bonds in L9 and O9;
  - Λ̂ at coupled events;
  - Σ_env split into light and chemistry parts.
- **Descriptive:**
  - valence saturation of the pair types;
  - stock profile against d;
  - whole-world stocks;
  - near-vent (d < 4.7σ) organisation, the ADR-0024 option (a) add-on;
  - [L0 − O0] organisation.

## Pass / fail thresholds
The rows above. Floors are in bonds (10) and relative (5%). z is a screen.

## Pre-run amendment A1 (prereg review F1–F7; added before any run)
- **F1. Reuse smoke.** A light-off, 20 τ run of c1003, from the same export, seed and counters, must reproduce exp-013-c1003-D9 **bit for bit** in every ledger/progress value available at the matching steps: U, U_booked, Q per class, R and S. It must also pass exp-013's E\*/ΔG f32-equality check.
  - exp-013 kept no state hash at 20 τ, so these rows are the bit-level evidence. The compared values are recorded in smoke.json.
  - The ledger thresholds are exp-013's (progress ledger_error 0; nominal closure), now including Q_light.
- **F2. Seed-2 replicate: all four arms.** For every storing chemistry, L9, L0, O9 and O0 are all re-run at run seed 2, and Δ is computed entirely within seed 2. The chemistry counts as storing only if the replicate clears both floors (10 bonds, 5%) with the same sign. No z is required.
  - This costs about 1 h of GPU per storing chemistry.
- **F3. Row-1 excited-fraction check (mechanical).**
  - In L0, take the late-window far-zone excited fraction of **unbonded** atoms of each type with at least 100 sampled atom-snapshots. It must satisfy |f_obs − p\*_t| ≤ max(0.03, 3·SE), where p\*_t = 1/(1 + e^{E*_t/3}). The SE basis is stated by the tool (AR(1)/binomial).
  - Unbonded atoms are used because their excitation is set by Flips at T_L: radiative traffic is about 2 per τ, against at most about 0.05 per τ for coupled moves (ADR-0024 R4).
  - A failure by more than 0.1 absolute for any such type triggers **row 1**. Smaller misses are reported.
- **F4. Organisation attribution.** The decision contrast stays [L9 − O9].
  - For each organising chemistry, [L0 − O0] and the interaction [L9 − O9] − [L0 − O0] are also reported.
  - It is flagged **"lock-mediated"** if the interaction passes |Δ| ≥ 0.02 and |z| ≥ 3.8, and **"light-driven"** otherwise.
  - The row decision is unchanged, because ADR-0024 is about the light-plus-lock world. The flag goes into the Result.
- **F5. Extension set** (row 4) = 6 chemistries × 4 arms = **24 new runs** (≈ 6–9 h). These chemistries have no exp-013 runs. The >4 h reason: no reuse is possible.
- **F6. Definitions** (as exp-013, made explicit):
  - "far" means d ≥ 4.7σ from the vent edge, by bond midpoint for bonds and by position for atoms;
  - the scarce type is as in exp-013 R5;
  - the denominator is the mean far scarce-atom count in **O0** over the late-window snapshots;
  - the relative floor is 5% of the mean O0 far primary-pair stock per far scarce atom;
  - O1–O3 are composition-standardised to O0's far type fractions.
- **F7.** The exp014 tool selftest covers F1–F6. It must pass, and the smoke must pass, before the pilot.

## Pre-run amendment A2 (tool build and smoke findings; added before any run)
- **Tool:** engine/tools/exp014.py, which reuses exp013's statistics. Selftest 108/108. Smoke passes (smoke.json). The resolved ambiguities B1–B11 are in its docstring.
- **F1 evidence (B1).** exp-013 pruned its 20 τ snapshots, so the state hash comes from exp-013's own smoke D9 (same export, seed 1, 20 τ). The new light-off 20 τ run matches it bit for bit:
  - final positions, bonds and e;
  - all 21 snapshots;
  - event totals;
  - rxn_hist.

  It also matches exp-013-c1003-D9 itself in all 21 metrics.csv rows (29 columns) and all 21 ledger.csv rows, compared as strings. E\* and ΔG are equal exactly and at f32.
- **Equilibrium smoke (B2).**
  - It starts from exp-013-c1003-E9's final state. The export starts with every atom in the ground state, so it would show relaxation uptake.
  - It passes if:
    - it is bit-identical to its light-off twin;
    - |Q_L| ≤ 4·E\*max·√(flips);
    - Σ_env lies within ± 4 sd of exp-013-E9's 20 τ increments.
  - The README's "Σ_env ≈ 0" is replaced by this band, because the Langevin integrator residual books about 28 kT/τ even at equilibrium.
- **F3 data (B4).** Only the final snapshot records the excitation state. So the dilute check uses the far **unbonded** atoms of the seed-1 L0 run's final snapshot, with a binomial SE at p\*, testing types with n ≥ 100. A time-averaged all-atom far fraction is reported descriptively.
- **Row 1 (B3)** has no E-arm gradient check, because there are no E arms. It covers ledgers (with Q_light), configs, snapshots, the three smoke checks and the F3 check.
- **Not available (B9).** Λ̂ per coupled event is not available: the engine records no per-event catalyst sum. Λ at far primary-pair bonds comes from snapshots, as in exp-013.
- **Budget update.**
  - Throughput is about 1.0 h per batch of 4 light-on runs.
  - Pilot ≈ 1 h, main ≈ 2 h more.
  - The F2 seed-2 replicate is 4 runs, about **1 h** per storing chemistry (the draft said 0.5 h).
  - Extension ≈ 6 h.

## Deviations (added after running; never edit the sections above)

**Pilot record (2026-12-21 02:32; not a deviation).** 4/4 runs done, about 52 min. Stop rule not fired, so the main set runs unchanged. Details are in `pilot-diagnostics.json`.

- **Light reaches the far zone.** Far excited fraction with light on vs off, by pair type:
  - 1003: 13.1% / 14.6%, vs 0.9% / 1.3% off (ratio 14× / 11×);
  - 1007: 19.2% / 21.4%, vs 1.7% / 3.3% off (ratio 11× / 6.6×).
  - Every value matches p* = 1/(1+e^{E*/3}) to within 0.001.
- **Conversion rises.** Far coupled primary-pair Forms, L9 vs O9, whole run: 326 vs 29 (1003), 959 vs 115 (1007).
- **Ledgers close.** Every arm closes. Q_light equals the summed Flip heat exactly.
- **Power.** Min detectable Δ_s at z = 3.5 is 5.5 bonds (1003) and 5.0 bonds (1007), both below the 10-bond floor. ρ̂ is 0.26 and 0.39.
- **Blinding.** Δ_s was not computed.

## Result
**Row 5: 1 of 6 chemistries stores.** ADR-0024 is not accepted as is. Analysis: `exp014.py analyze` at d5e0026; `result.json`, `media/`. All row-1 checks pass (ledgers including Q_light, configs, snapshots, the L0 dilute check, and the smoke).

Each row is the far primary-pair bonds (late-window mean) in each arm, then Δ_s in bonds and the decision:

| Chem | Pair | L9 | O9 | L0 | O0 | Δ_s (bonds) | z | Last 500 τ | Stores | S(100) L9 / O9 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1034 | 6–6 | 87.4 | 40.3 | 36.7 | 35.8 | **+47.5** | 3.72 | 46.0 | **yes**; seed 2: +41.0, same sign, floors pass | 0.55 / 0.47 |
| 1003 | 4–5 | 16.4 | 4.6 | 3.5 | 3.1 | +11.3 | 3.87 | 9.4 | no (last-500 floor) | 0.40 / 0.33 |
| 1011 | 1–1 | 25.4 | 11.0 | 6.8 | 6.4 | +14.1 | 3.20 | 11.0 | no (z) | 0.76 / 0.78 |
| 1007 | 0–1 | 13.5 | 9.0 | 8.8 | 9.1 | +4.7 | 2.34 | 1.7 | no | 0.06 / 0.02 |
| 1016 | 0–5 | 1.4 | 0.5 | 0.4 | 0.4 | +0.9 | 3.41 | 0.6 | no (sparse) | 0 / 0 |
| 1029 | 2–6 | 0.6 | 0.5 | 0.4 | 0.5 | +0.2 | 1.71 | 0.3 | no (sparse) | 0 / 0 |

- **Organisation.** No chemistry organises. The largest |z| in the [L9 − O9] decision versions is 2.4 (1011 O2, Δ −0.042).

**Diagnosis (R5 measurements).**
1. **Light reaches the far zone.** The far excited fraction is 6–27× higher than with light off and matches p* in every chemistry.
2. **Coupled Forms rise about 10×.** But conversion per excitation is tiny:
   - far coupled Forms (all pairs) per far up-flip: 3e-4 to 2.4e-3;
   - for the primary pair: 2e-5 to 1e-4.
   - So almost all light energy returns as down-flips (radiative relaxation, about 0.5 τ) before an excited atom meets a valid partner with a catalyst strong enough.
   - Λ̂ is mostly ≈ 1–2 against G_x = 10 in the lock chemistries (1003, 1011, 1034).
3. **Storage needs a lock and supply together.**
   - In the three chemistries whose locks hold (S(100) 0.4–0.8: 1034, 1003, 1011), light multiplies the far lock stock 2.3–3.5× (L9/O9). The effect sits entirely in the lock arm: L0 − O0 ≈ 0, as the design intended.
   - In the three without a holding lock, light-made bonds fall apart (S(100) ≤ 0.06), or the primary pair barely forms (1016, 1029, sparse; partners saturated at 49–78%).
4. **Two of the lock chemistries miss narrowly.** 1003 fails only the last-500 floor (9.4 vs 10). 1011 fails only z (3.20 vs 3.5). Light did what ADR-0024 predicted in all three lock chemistries, but the absolute stocks are small: 25–90 bonds among about 1300–2300 far scarce atoms, a few percent.

**Interpretation.**
- The light law works as physics: it is uniform and ledgered, and it raises supply everywhere.
- Turning that supply into stored bonds is now limited by **conversion**: excitations relax about 1000× more often than they bond.
- Storage is also limited by **how often drawn chemistries have holding locks**: 3 of 6.
- **Below the prereg threshold for ADR-0024: 1 of 6 passes the floors.**
  - The pattern is positive in 6 of 6 chemistries and sits only in the lock arm. That is consistent with a weak effect.
  - The 6/6 sign count (one-sided sign test p ≈ 0.016) is **post hoc**: it was not preregistered and decides nothing.

**Review changes (docs/reviews/2026-12-21-exp-014-result.md, R1–R5; applied).**
- **R1. Secondary pairs and null modes.**
  - Secondary pairs are null: 1007 (3,3) +1.1 bonds, z 1.0; 1016 (3,5) +1.1, z 2.6; 1029 (2,7) −0.3, z −1.5.
  - Far valence saturation of the partner type in L9 is high where the primary pair is sparse: 1007 type 1 79%; 1016 types 0 and 3 49% and 74%; 1029 type 6 78%. It is low in the lock chemistries (1003 type 5 22%; 1011 type 1 22%; 1034 type 6 1%).
  - Null modes from the tool: 1003, 1007 and 1011 are iii (effect present but undetected at the bar); 1016 and 1029 are ii (sparse).
- **R2. Near-miss distances.**
  - 1003 misses only on the last 500 τ: 9.4 bonds vs the 10-bond floor (z 2.7 over 5 blocks). The full window passes: 11.3 bonds, z 3.87, min detectable Δ 5.5 bonds.
  - 1011 misses only on z: 3.20 vs 3.5. Δ is 14.1 bonds, the last 500 τ give 11.0 bonds, and the min detectable Δ is 6.6 bonds.
  - Both are within about one block's noise of their bar, so a rerun could flip either. Under the frozen table, the extension runs only at row 4, so the row stays 5.
- **R3. Dissipation.**
  - The light term in the environment entropy production (−Q_L/T_L, late window, L9) is −3.5k to −15.7k kT. The chemistry-and-vents term is 0.17M to 0.31M kT.
  - So the light's own entropy term is 2–7% of the total.
  - Of the ~4.4M far up-flips per late window (1034), ~11k end in a coupled Form. The rest relax back.
- **R4.** The interpretation is reworded as above.
- **R5. Row-1 audit numbers.**
  - Q_light equals the summed Flip heat with |diff| = 0 in every light arm.
  - The L0 dilute check passes for every tested type. The largest |f − p*| is 0.068 (1003, within its 3·SE tolerance); elsewhere it is ≤ 0.056.
  - Nominal ledger closure is ≤ 2e-11 kT (max 1.5e-11).

**Caveats.**
- N = 10⁴ and 3000 τ.
- The "stores" calls in 1003 and 1011 are near threshold. A rerun could flip either one; the extension (row 4) would have been needed to tell. Per the prereg, the row stands at 5.
