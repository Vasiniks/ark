# exp-015: Does capping crowd catalysis (ADR-0025, arm F) let self-catalysed pairs store?

- **Status:** preregistered 2026-12-21 (draft). The Ember prereg review is pending. No run has been made.
- **Spec:** the new arms are **v0.6-draft-FL**: v0.4 kinetic locks with arm F, Λ_eff = min(Λ, κ₀), plus light (ADR-0024 flag, T_L = 3). The A arms are v0.5-draft (exp-014). **Track:** B (drawn).
- **Builds on:**
  - exp-014 (row 5; result review R1–R5);
  - ADR-0025 and its review (docs/reviews/2026-12-21-adr-0025.md, R1–R7);
  - ADR-0023 (arms A and F, known limit R1).

## Question
In drawn chemistries whose storage-capable pair is catalysed by its own atom types, does arm F restore a standing far-zone lock stock that arm A lacks?

## Decision informed
- Accept or reject ADR-0025's arm F, gate (i).
- Whether the first drawn feedback loop (self-catalysis plus storage) is available for organisation studies, or whether the drive route goes to a written-up Track B map.

## Chemistries
- **Self-catalysed set.** Every seed in 1000–1119 (those with exp-003 start states) that has a storage-capable pair (exp-013 screen rule) whose own types catalyse it: λ_self = max(λ_a(a, b), λ_b(a, b)) ≥ 1.5.
  - The set is **1007, 1016, 1029, 1043, 1062, 1099**. No other selection.
  - Primary pair: the self-catalysed storage pair with the largest B (exp-013 rule), restricted to self-catalysed pairs:

| Chem | Pair | λ_self | B | Partner saturation (start state) | Pair bonds at start |
|---|---|---|---|---|---|
| 1007 | (0, 1) | 2.34 | 2.40 | type 1: 0.79 | 13 |
| 1016 | (0, 5) | 2.89 | 3.99 | type 0: 0.48 | 0 |
| 1029 | (2, 6) | 2.96 | 3.18 | type 6: 0.76 | 1 |
| 1043 | (0, 1) | 2.71 | 3.18 | type 0: 0.80 | 2 |
| 1062 | (1, 1) | 2.44 | 2.28 | type 1: 0.97 | 0 |
| 1099 | (1, 4) | 2.44 | 1.91 | type 1: 0.78 | 42 |

- Every self-catalysed chemistry has a saturated partner (0.48–0.97). This confound cannot be removed in the available set (ADR-0025 R1/R5) and is reported with the result.
- **Positive control:** 1034, pair (6, 6), λ_self 0.51. It stores under A (exp-014), and F must not destroy that.

## Setup
- Identical to exp-014 (N = 10⁴, 4 vents T_v = 3, light T_L = 3, 3000 τ from the exp-003 D final state, run seed 1, late window [1500, 3000] τ in 15 blocks of 100 τ, far zone d ≥ 4.7σ). The only exception is the lock arm.
- **Arms per chemistry:**

| Arm | Lock arm | G₁ | Source |
|---|---|---|---|
| F9 | F | 9 | new |
| F0 | F | 0 | new |
| A9 | A | 9 | exp-014 L9 for 1007, 1016, 1029, 1034; new for 1043, 1062, 1099 (same exp-014 code path) |
| A0 | A | 0 | exp-014 L0 likewise |

- At G₁ = 0 the lock is zero, but F still caps Λ. F0 is therefore the F-kinetics twin without a lock, and the double difference isolates the lock-attributable effect of F from F's slowdown of unlocked pairs in crowds (ADR-0023 consequence 1).
- **Run count.** 14 F runs + 6 new A runs = 20 runs, about 5 h at 4 jobs.
- **Why over 4 h:** the self-catalysed set is the whole available population, and three chemistries need their own A arms.

## Pilot and stopping rule
- **Pilot:** 1007 and 1099, F9 and F0 (4 runs, about 1 h). These are the two self-catalysed chemistries with pair bonds present at the start.
- **Stop** if far primary-pair S(100) in F9 (exp-013 definition) is ≤ 0.15 in **both**. The mechanism is then falsified: capping the crowd does not make these bonds persist.
  - Next step: record "storage and self-catalysis exclude each other for a reason other than crowd catalysis (candidate: saturation)", reject ADR-0025, and go to the Track B write-up.
- The pilot reports power (min detectable Δ at z = 3.5, from the AR(1) block SE) and the F vs A S(100). It does not compute Δ.

## Measurements
Per chemistry s, primary pair (a, b), scarce type = the less abundant of a and b:
- **Primary:** Δ_s = [F9 − F0] − [A9 − A0], with each term the far primary-pair bonds per far scarce atom, block-paired over the 15 late blocks. The SE is AR(1)-corrected, as in exp-013/014.
- **Persistence:** far primary-pair S(100) per arm.
- **Λ census per arm:** §6.3 sum Λ, F's Λ_eff, and the max-catalyst Λ̂ at far primary-pair bond instances (ADR-0025 R3).
- **Channels:** plain, coupled and Swap births and losses of far primary-pair bonds.
- **Within-chemistry stratification:** survival over 10 τ and 30 τ by Λ bin (as in ADR-0025), F9 against A9.
- **Descriptive:**
  - partner valence saturation (far, late);
  - far excited fraction;
  - ledgers (including Q_light);
  - the exp-014 organisation metrics O1–O3 (decision versions), [F9 − A9].

## Outcome → action
**Stores** (per chemistry) requires all of:
- Δ_s ≥ 5% of the A0 stock per atom;
- z ≥ 3.5;
- the last-500 τ Δ has the same sign and is at least half the full-window Δ.

The 10-bond floor (Δ_s × far scarce atoms) is reported for every chemistry. It decides only where the A0 far scarce count is ≥ 500 (R4: the sparse pairs are judged per atom).

Rows are applied in order; the first that matches decides.

| Row | Condition | Action |
|---|---|---|
| 1 | **Check fails:** a ledger does not close; the F/A smoke differs where it must be identical; the control 1034 loses storage under F (Δ_1034 < 0 with z ≤ −3.5, or F9 S(100) < 0.3) | Stop and debug or diagnose. Nothing is interpreted. |
| 2 | Pilot stop rule fired | Reject ADR-0025 (mechanism falsified). Write up the Track B map. |
| 3 | ≥ 3 of 6 store | **Accept arm F with light as the background** (gate i). Record the stores and their S(100). Next: (1) the no-light F gate (is F needed without light?), value-checked; (2) an organisation study on the storing self-catalysed chemistries; (3) day/night. |
| 4 | 1–2 of 6 store | Not accepted. Report per chemistry with saturation. If every storer is among the less saturated, record "saturation, not catalysis, limits" and go to the write-up. |
| 5 | 0 of 6 store, pilot passed | Reject ADR-0025: F makes bonds persist but no stock forms (supply- or saturation-limited). Write-up. |

## Hypothesis (predictions, before any run)
- **Pilot passes** (F9 S(100) > 0.15 in at least one): about 75%. In 1007, survival at Λ < 3 is 0.56–0.75 per 10 τ, and F holds every bond at Λ_eff ≤ 3.
- **Main outcome:** row 3 about 25%, row 4 about 40%, row 5 about 15%, row 2 about 20%. Saturation and sparsity (1016, 1062) make ≥ 3 of 6 hard.
- **Control:** 1034 keeps storage under F (> 90%). Its Λ is mostly < κ₀, so F barely touches it.

## Compute budget
- Pilot: 4 runs, about 1 h.
- Main: 16 runs, about 4 h.
- Total: about 5 h (reason above).
