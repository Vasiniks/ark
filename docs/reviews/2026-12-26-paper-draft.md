# Reviews of the paper draft (docs/paper/paper.md, ADR-0031)

Two independent Ember reviews on 2026-12-26 of the draft in commit fc0a02e. One checked the sentences against the evidence, the other wrote a referee report on the argument. Both could read the whole repository and were not told what we think of the draft.

## Round 1, against the evidence
Verdict: can stand after the changes below.

| Point | Checked by us | What we did |
|---|---|---|
| The rule for "organised" was met twice and overturned by a comparison added later; the draft did not say so plainly | True (docs/reports/2026-12-22-stored-energy.md, swap-null review) | 5.5 now says: by the rule as written the answer would have been yes |
| Molecule size was tested weakly in the carrier experiment | True (exp-012c README, up to 13%) | Said in 5.3 |
| Stocks are per 10⁴ *far* atoms | True | Definition in 3.5, "far" added in the text and Table 2 |
| "The same stock" in the larger world | True, 2–4% lower | "Nearly the same" |
| "Constants are drawn, not tuned" mixes two things | True: chemistries are drawn, the constants of the laws are ours | Abstract, 1, 3.4 |
| Compartments were not tested again under the final laws | Already in 5.6 | Also in 7 |

## Round 1, sceptical referee
Verdict: major revision.

| Point | Our view | What we did |
|---|---|---|
| 1. The conclusion is wider than the search | Agreed | The 104 chemistries and the 2.8% bound are in the abstract; the last sentence speaks only of what we could tell from the twin |
| 2. The blind spot (only exact copies) comes too late | Agreed | In the abstract and in 5.8 |
| 3. Twins start from a driven state, and only lit worlds with enough repeats got one | Agreed on the facts. It does not make the ratio useless: choosing by the lit value can only favour energy | Both said in 4 and 5.8 |
| 4. "The loop does not close" is an interpretation | Agreed | Rewritten as one; the sentence is gone |
| 5. "Far", size and the rule for "organised" are not defined | Agreed | 3.5 |
| 6. Picked chemistries are not marked where they are used | Partly: 5.4 and 7 had it | Also in Table 2, Figure 3 and 5.9 |
| 7. Compartments | Already in 5.6 | Also in 7; "a droplet is the better shape" now says "probably" |
| 8. Closest earlier work | Agreed that the order was wrong. The closest is DigiHive, not Ducharme; we read the thesis behind it | Section 2 rewritten |
| 9. The order of the results is historical | Partly. The order is the argument: each law answers the gap before it | 5.3 now gives the planned measure first |
| 10. Two sentences to cut | Agreed | Both cut |

## Found by us while checking the reviews
- The barrier that protects an excited atom was raised from 8 to 10 after an estimate, before any run with vents, so that the energy would travel far enough (ADR-0022, A1). It is a choice by hand that helps the result, and the draft did not mention it. Now in 3.4.
- In the large world of 1095 the atoms clump about a third more with energy. It is below the bar, and was in the report but not in the draft. Now in 5.9.
- The placed vesicle had twice the attraction that the laws allow. Now in 5.6.
- "The three with large stocks do not catalyse their own bond" was too strong: they are below the level that we call self-catalysed. Corrected in 8.
- Stocks at half the density were left out. Added in 5.5.

## Round 2, the revised draft
- **Referee:** accept. Eight points resolved, two partly (picked chemistries are now labelled; the order stays historical). They asked for a definition of the reach: added in 5.2, checked by us against exp-010b's README.
- **Against the evidence:** no problem left in the changed sentences or in the new entries of claims.py. "Draft can stand."
- **Limits of these reviews:** both come from a language model that could read our own reports. No person and no expert in the field has read the draft.
