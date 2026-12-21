# exp-019: Do worlds with many free partners store much more, and does that build anything?

- **Status: DRAFT for review.** It becomes a preregistration when the review is applied and committed. Nothing has been run.
- **Spec:** v0.6. No law, constant or density changes. **Track:** B (drawn chemistries, chosen by a stated rule).

## Question
The chemistries run so far under v0.6 store at most 135 driven bonds per 10⁴ atoms, and the three feedback storers build nothing around them (exp-017). Is that because their storing atoms rarely meet a free partner? Does a drawn chemistry with many free partners store far more, and does structure appear then?

## Evidence so far (exploratory, zero runs; exp-018 folder, screen_free_partners.py)
- For each exp-003 start state, meet = (p_a + p_b)·f_a·f_b·10⁴. Here f is the share of atoms of a type with free valence, and p is its excited fraction under light.
- Across the 7 chemistries already run with cap + light, meet ranks the stock well (rank correlation 0.86, n = 7; seen before this was written).
- Those 7 have meet between 0.07 and 106. The six highest of the 26 chemistries with a storage-capable pair have 338–3166.

## Decision informed
Whether free partners are the lever for a large stock, and whether a large stock is enough for organisation (STRATEGY).

## Setup
- **Chemistries:** the six highest by meet, one pair each: 1115 (0,0), 1103 (1,1), 1041 (0,2), 1102 (0,3), 1095 (6,6), 1094 (2,2). None is self-catalysed at the exp-015 level (λ_self ≥ 1.5).
- **Arms:** F9 and F0 (cap + light, G₁ = 9 and 0), from the exp-003 start states. N = 10⁴, density 0.4, 3000 τ, run seed 1.
- **Seed 2:** both arms, for each chemistry that would decide row 2 or row 3.

## Outcome → action
Rows are applied in order; the first that matches decides.

| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop and debug. |
| 2 | An organisation effect in ≥ 1 chemistry, repeated on seed 2 | Study what forms there. This is the first drawn chemistry that organises. |
| 3 | No organisation, but ≥ 3 of 6 hold a stock ≥ 300 per 10⁴ far atoms | A large stock alone does not organise. Stop working on supply, and take the question "what else is missing" to a strategy review, with the write-up of the map as one option. |
| 4 | Fewer than 3 of 6 reach 300 | Free partners are not enough. Use the birth and loss budget to say what limits the stock. |

## Hypothesis
Row 2 or row 3: the stock rises to several hundred in at least three. Whether it organises is open. In 1115 and 1103 the stored pair joins atoms of one type, so stored bonds could link into chains.

## Measurements and thresholds
As exp-018 (A1, A2), at one density:
- **Stock:** S = [F9 − F0] far stored-pair bonds per 10⁴ far atoms, 15 late blocks, with the t-based z ≥ 3.5.
- **Organisation:** O1, O3 as [F9 − F0] relative to F0, |Δ| ≥ 0.02 and |z| ≥ 3.8, with the same sign both without and with the storage pairs; the patch ratio C ≥ 1.5 with CI lower bound > 1.
- **Molecule size (O2):** counts for row 2 under the same thresholds, and is reported separately as "stored bonds build larger molecules", because it can follow from storage alone.
- Largest molecule, S(100), partner valence, births and losses by channel.

## Compute budget
12 runs, about 2.5–3 h at 4 jobs. Seed 2 at most the same again. The 1007-type smoke is replaced by a 25 τ smoke of one chemistry.

## Known limits
- The chemistries are selected for free partners. The result says what is possible in drawn chemistry, not how common it is.
- No self-catalysis, so no feedback loop. A positive result would lead to asking whether feedback and free partners can occur together.
