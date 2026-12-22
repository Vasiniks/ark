# Draft for review: what a "yes" must rule out (exp-018 A3, exp-019 A2)

Written 2026-12-22 02:15, **after** seed 1 of both experiments was analysed and **before** any seed-2 result was looked at.

**Problem.** Row 2 of both experiments asks for a change of ≥ 2% in O1 (bonds per atom), O3 (bond energy per atom), O2 (molecule size) or C (patches). exp-019's A1.3 was meant to stop stored bonds that merely use up valence from counting. It does not stop all of them:
- **O3, 1102 (+6.4% without, +40.4% with the storage bonds).** Per 10⁴ far atoms, F9 has 181 more 0–0 and 173 more 0–3 bonds (both storage pairs, B = +2.5 and +3.8), 102 fewer 0–1 bonds (B = −2.8), and 25 more 1–1 (B = −3.2). Type 0 has valence 1. Stored bonds are high in energy, so both versions of O3 rise whenever one displaces an ordinary bond.
- **O2, 1007 at density 0.2 (−12.0% with, −11.7% without the storage bonds).** F9 has 54 more 0–1 stored bonds, 43 fewer 0–3, 19 fewer 0–4 and 24 fewer 1–1.

**Proposed reading.** The rows, thresholds and seed-2 rules stay as preregistered. Added: a row-2 effect is *claimed as organisation* (ADR-0026 "yes") only if it is more than a change in the number of bonds of each type.
- **O1 and O3** are sums over bond counts by type, so alone they never support the claim. They are reported as displacement.
- **O2** must differ from the **swap null**: F0 snapshots given F9's bond counts per type pair by random removal and random addition between close atoms with free valence (`lab/experiments/exp-019-free-partners/swap_null.py`). Needed: |F9 − null| ≥ 2% of F0 with |z| ≥ 3.8 on seed 1, and ≥ 2% with the same sign on seed 2.
- **C** is unchanged: it already compares positions with a random placement.
- If row 2 fires as written but the claim fails, the report says so, and the next step is chosen from the remaining rows (exp-019: row 3 if three stocks ≥ 300 repeat).

**Seed 1 under the null** (change in O2 against F0; F9, then null):

| Run | with, F9 | with, null | without, F9 | without, null |
|---|---|---|---|---|
| 1007, density 0.2 | −12.0% | −8.1% | −11.7% | −7.9% |
| 1095 | +28.5% | +31.6% | −2.6% | −2.1% |
| 1115 | +12.3% | +19.4% | +0.9% | +1.1% |
| 1102 | −1.9% | −3.9% | +0.6% | −1.7% |

The preregistered z for 1007's −12.0% is 4.3, so its standard error is roughly 3%, and the 3.9% left over is not significant.

**Known weaknesses.** The null was built after seeing seed 1. In 1007, 19% of the bonds to be added found no place. The null uses the time-averaged ratio of bond counts.
