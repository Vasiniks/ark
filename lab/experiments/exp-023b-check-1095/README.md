# exp-023b: Is the PC's engine right about chemistry 1095?

- **Preregistered:** 2026-12-25, committed before any run beyond the smoke. **Decision:** ADR-0029.
- **Spec:** v0.6, frozen. **Track:** B. **Machine:** the PC only: engine on the RTX 5070, oracle on the CPU.

## Why
exp-023 ended in row 2: the scatter test flagged molecule size. One world causes it. In 1095 lit the Mac's only value is 3.4% below three PC values that agree within 0.5%. The other seven worlds agree. Row 2 says: no PC result counts, find the cause.

## Known before the runs (looked at after exp-023's result, so exploratory)
- The scatter test pools the spread of all eight worlds. Most are steady; 1095 is not. Inside one 1095 run the error of the mean size is 1.3–2.2%, against the pooled 0.44%.
- The Mac's 1095 start state looks like the PC's (molecules, kinds, molecules of ≥ 8 atoms).
- **A sign against "just noise":** the largest molecule of 1095 (1500–3000 τ) averages 55.3 and 57.2 on the Mac and 53.4, 51.8, 53.6 here. That is the opposite direction from the size.
- On a grown 1095 world the engine and the oracle give the same random numbers, forces (3 × 10⁻⁶ relative) and motion over 100 steps.

## Question
Does the PC's engine treat 1095 as the oracle does? The oracle is the project's reference (ADR-0014, ADR-0029), so this is a better judge than the Mac's single run.

**Different from exp-023's row 2**, which names the Mac's start states first: they are only on the Mac. The oracle needs no file from there, and testing against it is the step after that one.

## Setup
- **A. Engine against oracle.** One start state (exp-023's 1095 lit, seed 11, at 700 τ), continued for 1500 τ by the engine (run seeds 201–208) and by the oracle (101–108). Same start, laws, windows and measuring code.
- **B. Fresh worlds.** 1095 lit from new start lattices, seeds 17–22, by exp-023's own chain (700 τ, then v0.6 for 1500 τ), on the engine.
- Tool: `engine/tools/exp023b.py`. The engine binary is the one that ran exp-023.

## Measures and rule
**A.** Bonds (allowed 1%), mean molecule size (2%), largest molecule (10%), bond breaks (3%), entropy production (5%), size (5%), kinds (5%), molecules of ≥ 8 atoms (7%), all over the last 800 τ (breaks and entropy as totals over it), and energy taken from the light (3%) over all 1500 τ. The limits are exp-023's. Per quantity, in logs, the shift is oracle minus engine with a 95% interval from the spread between the worlds of each side (14 degrees of freedom).
- **Same:** the interval lies inside the allowed range. **Different:** it lies wholly outside. **Unclear:** anything else.
- A shift inside the range counts as the same, but if p < 0.01 it is named in ADR-0029 with its size. For molecule size it has its own row (4), because a bias of the size seen in exp-023 (3.4%) would fit inside the 5%.

**B.** Could the Mac's size (8.933) be one more such world? t test of that value against the six fresh ones, in logs (p from 10⁶ random draws, fixed seed). **Not plausible** if p < 0.01.

## Outcome → action (first match decides)
| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails | Stop, debug, rerun. |
| 2 | A: any quantity different | The engine is wrong here, on this PC or everywhere. No PC result counts. Switch the laws off one at a time against the oracle until the cause is found. If it is not specific to this PC, the Mac's results are in question too; tell the owner. |
| 3 | A: none different, some unclear | Eight more worlds on each side, once. What is still unclear is named in ADR-0029, and no PC result may rest on it. |
| 4 | A: all same, but size shifted with p < 0.01 | A small real difference between engine and oracle, within the limits set before exp-023. The PC is accepted, with this bias named. No size difference below twice the bias may be claimed from the engine, and its cause is looked for. |
| 5 | A: all same; B: plausible | exp-023's alarm came from assuming that all chemistries vary equally. The PC is accepted (ADR-0029). |
| 6 | A: all same; B: not plausible | The PC is accepted, because it agrees with the reference. The Mac's 1095 run is then the odd one: its numbers are not used until it is explained, first with its own start state. |

exp-023 keeps its row 2. It is not re-scored.

## Prediction
Row 5. Size varies by 1–2% between 1095 worlds.

## Budget
A: 8 oracle worlds side by side on the CPU, about 2 h; 8 engine worlds, about 45 min. B: about 45 min on the GPU. Time box: result by 2026-12-25 22:00, at most 2 GPU hours; row 3 may add 2 h once. A pause for the owner's own use of the PC moves it by its length.

## Known limits
- One chemistry and one start state for A. The other chemistries agreed with the Mac in exp-023.
- A does not test the first 700 τ. There, all six quantities agreed with the Mac in exp-023, scatter included.
- B has little power: with a spread of 1.6% it calls only a gap of about 7% implausible.
- The oracle and the engine visit bonds in a different order (ADR-0014). A small shift from that would show on the Mac too.
- A shift smaller than the allowed range is not excluded.
- If the light energy varies here as in exp-023 (2.3%), equal machines still give "unclear" in about half the cases. Row 3 is for that.

## Smoke (2026-12-25, passed)
50 τ of one world on each side. The oracle, stopped and resumed, gives the same bits as without a stop. The engine passes its checks and reads the same start. On a grown 1095 world (3000 τ): random numbers identical, forces within 3 × 10⁻⁶ and energy within 2 × 10⁻⁸ (relative), positions within 0.0006 σ after 100 steps. On made-up data the rule never calls equal machines different (0 of 360) and never passes a shift of twice the limit (0 of 360).

## Review (Ember, before launch): agree with changes
docs/reviews/2026-12-25-exp-023b.md. Row 4 was added because of it, and three texts were made exact.

## Deviations (added after running; never edit the sections above)
- **2026-12-25 20:15, first look: row 3.** Eight quantities same, none different, entropy production unclear (shift +3.2%, 95% −1.3% to +7.6%, allowed ±5%; its spread between worlds is 4.1%, against 2.4% in exp-023). Kept in `result-first8.json`.
- **Written before the added worlds ran:** eight more on each side (engine seeds 209–216, oracle 109–116), same start, binary and tool. The rule is then applied once to all 16 per side, for all nine quantities, and rows 1, 2 and 4–6 are read as they stand. A quantity still unclear is named in ADR-0029 and does not block acceptance; a quantity different on 16 is row 2, also if it was "same" on 8. There is no third look. Time box now 2026-12-26 00:15.
- The oracle's workers were set to a lower Windows priority during the first run (the tool's own call had failed). This changes speed only.

## Result

**2026-12-25 22:08. Nothing differs; entropy production stays open after the one allowed extension. Molecule size is not shifted and B is plausible, so the PC is accepted (rows 3 and 5), with entropy production named in ADR-0029.** 16 worlds per side, last 800 τ, oracle minus engine:

| Quantity | Verdict | Shift (95%) | Allowed |
|---|---|---|---|
| bonds | same | −0.1% (−0.3 to +0.2) | 1% |
| mean molecule size | same | −0.1% (−0.4 to +0.2) | 2% |
| largest molecule | same | +0.0% (−3.6 to +3.6) | 10% |
| bond breaks | same | +0.2% (−0.3 to +0.8) | 3% |
| size (weighted), exp-023's alarm | same | −0.1% (−1.2 to +0.9) | 5% |
| kinds | same | 0.0% (−0.3 to +0.3) | 5% |
| molecules of ≥ 8 atoms | same | −0.1% (−0.8 to +0.5) | 7% |
| energy taken from the light | same | +1.0% (−0.8 to +2.8) | 3% |
| **entropy production** | **unclear** | **+3.8% (+0.5 to +7.0), p = 0.026** | 5% |

**B.** Six fresh 1095 worlds: size 9.11 to 9.56, spread 1.7%. The Mac's 8.93 is 3.5% below their mean, p = 0.11: plausible. The prediction (row 5, spread 1–2%) held, apart from the open quantity.

**Entropy production, looked at afterwards (exploratory).** The gap is only in the judged window: −0.5% over the first 700 τ, +3.8% over the last 800 τ, +1.7% over all 1500 τ (p = 0.21). It sits in the heat from the vents, not in the light. With nine quantities, one p of 0.03 is not surprising. Most likely noise, but a small real difference is not excluded.

**Review (Ember): agree with changes**, both made. docs/reviews/2026-12-25-exp-023b-result.md
