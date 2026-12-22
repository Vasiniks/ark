# exp-019: Do worlds with many free partners store much more, and does that build anything?

- **Preregistered:** 2026-12-21, committed before any run of these chemistries under v0.6.
- **Ember review of the draft:** docs/reviews/2026-12-21-exp-019.md, **agree with fixes**; answered there and applied below.
- **Spec:** v0.6. No law, constant or density changes. **Track:** B (drawn chemistries, chosen by a stated rule).

## Question
The chemistries run so far under v0.6 store at most 135 driven bonds per 10⁴ atoms, and the three feedback storers build nothing around them (exp-017). Is that because their storing atoms rarely meet a free partner? Does a drawn chemistry with many free partners store far more, and does structure appear then?

## Evidence so far (exploratory, zero runs; exp-018 folder, screen_free_partners.py)
- For each exp-003 start state, meet = (p_a + p_b)·f_a·f_b·10⁴ for two types, and p_a·f_a²·10⁴ for a pair of one type. Here f is the share of atoms with that type and free valence, and p is the excited fraction under light.
- Across the 7 chemistries already run with cap + light, meet ranks the stock (rank correlation 0.86). This is **post hoc**: 7 points, looked at before the rule was written. It motivates the test; it is not evidence for the answer.
- Those 7 have meet between 0.03 and 106. The six highest of the 26 chemistries with a storage-capable pair have 169–1583, that is 1.6–15 times the highest so far.

## Decision informed
Whether free partners are the lever for a large stock, and whether a large stock is enough for organisation (STRATEGY).

## Setup
- **Chemistries:** the six highest by meet, one pair each: listed below. None is self-catalysed at the exp-015 level (λ_self ≥ 1.5).

  | Chem | Pair | Meet | Valences | Pair bonds in the start state | Ceiling set by valence and counts |
  |---|---|---|---|---|---|
  | 1115 | 0–0 | 1583 | 3 | 187 | 14271 |
  | 1103 | 1–1 | 856 | 3 | 139 | 10094 |
  | 1041 | 0–2 | 462 | 2, 2 | 52 | 3786 |
  | 1102 | 0–3 | 445 | 1, 3 | 28 | 3725 |
  | 1095 | 6–6 | 206 | 3 | 125 | 7150 |
  | 1094 | 2–2 | 169 | 2 | 36 | 3281 |

  Counts are per 10⁴ atoms. 1115 is an extreme case: 95% of its atoms are of type 0.
- **Arms:** F9 and F0 (cap + light, G₁ = 9 and 0), from the exp-003 start states. N = 10⁴, density 0.4, 3000 τ, run seed 1.
- **Seed 2:** both arms, for each chemistry that would decide row 2 or row 3.

## Outcome → action
Rows are applied in order; the first that matches decides.

| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop and debug. |
| 2 | An organisation effect in ≥ 1 chemistry, repeated on seed 2 | Study what forms there. This is the first drawn chemistry that organises. |
| 3 | No organisation, but ≥ 3 of 6 hold a stock ≥ 300 per 10⁴ far atoms, repeated on seed 2 | A large stock alone does not organise. Stop working on supply, and take the question "what else is missing" to a strategy review, with the write-up of the map as one option. |
| 4 | Fewer than 3 of 6 reach 300, and none of the others is still rising (see Steady state) | Free partners are not enough. Use the birth and loss budget to say what limits the stock. |

## Hypothesis
Row 2 or row 3: the stock rises to several hundred in at least three. Whether it organises is open. In 1115 and 1103 the stored pair joins atoms of one type, so stored bonds could link into chains.

## Measurements and thresholds
As exp-018 (A1, A2), at one density:
- **Stock:** S = [F9 − F0] far stored-pair bonds per 10⁴ far atoms, 15 late blocks, t-based z ≥ 3.5. On seed 2 it must reach 300 again; no z is required.
  - Both arms have the cap and light. The lock changes rates and never equilibrium (§6.3), so without a drive S would be about 0. A clearly positive S is driven.
- **Organisation (row 2), any of:**
  - O1 or O3 as [F9 − F0] relative to F0: |Δ| ≥ 0.02 and |z| ≥ 3.8, with the same sign both without and with the storage pairs;
  - O2 (molecule size) **computed without the storage-pair bonds**, same thresholds;
  - patches: C ≥ 1.5 with CI lower bound > 1, counting only neighbours that belong to **different molecules**, in the reference as well.
- **Why the last two are restricted.** Stored bonds that share an atom are neighbours by construction, and they join molecules. That is storage restated, not organisation.
- **Chains, reported separately:** the size of the clusters formed by stored bonds alone, O2 with all bonds, and the largest molecule. They do not decide the row. If row 3 holds and stored bonds link into long chains, those chains are the first thing to study.
- **Steady state.** A chemistry is "still rising" if its last-500 τ stock is > 20% above its full-window stock. If a chemistry below 300 is still rising and could change the row, it is rerun to 6000 τ (both arms, window 4500–6000 τ) before the row is decided.
- **Also reported:** pair bonds in the start state, S against time from t = 0, S(100), partner valence, births and losses by channel, and the stock as a share of its ceiling.

## Compute budget
12 runs, about 2.5–3 h at 4 jobs, after a 25 τ smoke of one chemistry (ledger, determinism, config). Seed 2 at most the same again. The total can pass 4 h only if a row fires, because the rule then needs the repeat.

## Known limits
- The chemistries are selected for free partners. The result says what is possible in drawn chemistry, not how common it is.
- The free fractions come from a start state made without locks or light, and meet treats excitation and free valence as independent.
- No self-catalysis, so no feedback loop. A positive result would lead to asking whether feedback and free partners can occur together.

## Pre-run amendment A1 (tool build, 98d204a; added before any run)
The tool was checked on exp-015's 1034 and 1007 runs. That showed three rules that could give a wrong answer.
- **A1.1 Stock bar without z.** The z ≥ 3.5 condition is dropped. It rejects the most stable large stock we have: 1034 has S = 141.9 ± 6.4, but its blocks drift slowly, so few are independent and z is only 2.2.
  - New rule: S ≥ 300 over the full window **and** over the last 500 τ, and again on seed 2.
- **A1.2 Patches must come from the lock.** C counts only if it passes its thresholds in F9 **and** F9's CI lower bound lies above F0's CI upper bound.
  - Reason: 1034 has C = 1.60 [1.52, 1.68] with the lock and 1.65 [1.38, 1.92] without it. Its stored pairs gather anyway.
  - If F0 has too few bonds for a C, that chemistry's C is reported and does not decide.
  - "Too few" includes C = 0 in F0, meaning that none of its stored bonds were neighbours. A high C in F9 is then reported as "gathers, cause unresolved" and does not decide.
- **A1.3 Molecule size needs both versions.** O2 must pass with the same sign without and with the storage-pair bonds, like O1 and O3. Otherwise stored bonds that merely use up valence could shrink the other molecules and count as organisation.
- **A1.4 Ledger tolerance:** 1e-9 kT, the tolerance of ADR-0024's ledger-loop test (R3). exp-015's 2e-11 is close to rounding error at its energies, and 1115 will hold more.
- **A1.5 When a longer run is requested:** only if it could bring the count to three, as the tool reads it. A single rising chemistry is listed under row 4.
- **A1.6 Unit.** The "at most 135 driven bonds per 10⁴ atoms" above is a raw count for 1034. Per 10⁴ far atoms, the unit of S, it is 142.

## Deviations (added after running; never edit the sections above)

## Result

### Seed 1 (2026-12-22 02:07; 12 of 12 runs, all checks pass; row not decided)

| Chem | S per 10⁴ far atoms | Last 500 τ / window | Share of ceiling | ≥ 300? | Organisation (seed 1) |
|---|---|---|---|---|---|
| 1115 | 1572 ± 30 | 1.02 | 11.0% | yes | none |
| 1103 | 383 ± 10 | 1.04 | 3.8% | yes | none |
| 1041 | 204 ± 3 | 0.98 | 5.4% | no | none |
| 1102 | 173 ± 3 | 0.98 | 4.6% | no | **O3 +6.4% (z 6.9) without, +40.4% (z 9.6) with the storage bonds** |
| 1095 | 1073 ± 21 | 1.01 | 15.0% | yes | none |
| 1094 | 73 ± 3 | 1.02 | 2.2% | no | none |

- **Stock:** three of six pass 300 on seed 1, and none is still rising, so no longer run is needed. Meet does not rank the six: 1095 is fifth by meet and second by stock.
- **Row 2 is open** on one effect: O3 (bond energy per atom) in 1102. O1 in the same chemistry does not pass (−2.0% without, +9.3% with: opposite signs).
- **Chains (do not decide):** clusters of stored bonds stay small (mean 1.0–1.5, largest 11).
- **Seed 2 needed:** 1102 for row 2; 1115, 1103 and 1095 for row 3. Both arms, 8 runs.

### A2 Swap null (2026-12-22 02:12; after seed 1 was seen, before any seed-2 result was read)
The rows, thresholds and seed-2 rules above stand and are reported as written. Added reading: 1102 passes on O3 because its stored bonds, which are high in energy, take the place of ordinary bonds. A1.3 does not catch that. So a row-2 effect is called organisation only if it is more than a change in the number of bonds of each type. O1 and O3 are such counts and never suffice alone. O2 must differ from F0 snapshots that were given F9's bond counts at random (`swap_null.py` in exp-019), by ≥ 2% with |z| ≥ 3.8 on seed 1 and ≥ 2% with the same sign on seed 2, in both versions. C is unchanged. Rule, review and seed-1 numbers: docs/reviews/2026-12-22-swap-null.md. **On seed 1 no effect passes it.**

### Result (2026-12-22 04:20; seed 2 of four chemistries, 8 of 8 runs, all checks pass)
**Row 2 as preregistered, on O3 in 1102 alone; it is not organisation beyond composition (A2). The three large stocks repeat.**

| Chem | S seed 1 | S seed 2 | Stock ≥ 300 on both seeds | Organisation as preregistered | Beyond the swap null |
|---|---|---|---|---|---|
| 1115 | 1572 ± 30 | 1566 ± 59 | yes | no | no |
| 1103 | 383 ± 10 | 411 ± 5 | yes | no | no |
| 1095 | 1073 ± 21 | 1079 ± 4 | yes | no | no |
| 1102 | 173 ± 3 | 178 ± 3 | no | **O3 +6.4% / +7.8%** (without storage bonds), +40% / +43% (with) | cannot be: O3 is a bond count |
| 1041 | 204 ± 3 | not run | no | no | not tested |
| 1094 | 73 ± 3 | not run | no | no | not tested |

- **Row 2 as written** fires on 1102's O3. In 1102 stored bonds use the single slot of type-0 atoms, which then make fewer strong 0–1 bonds. That is a change in bond counts, so by A2 it is not claimed as organisation.
- **Without that effect, row 3 would hold:** no organisation, and three chemistries with S ≥ 300 on both seeds.
- **The hypothesis held on the stock** (several hundred in at least three). Meet did not rank the six chemistries.
- **Left over in 1095 (reported, not claimed):** with the storage bonds, molecules grow by 28.5% and 25.4%, but random placement of the same bonds would give 34.7% and 32.7%. The left-over is −6.2% (z −2.1) and −7.3% (z −4.7). Seed 1 misses the bar, and the version without storage bonds misses it on both seeds.
- **Stored bonds do not gather:** C is 0.94–1.07 in the three large-stock chemistries. Chains stay short (largest 12 bonds).

