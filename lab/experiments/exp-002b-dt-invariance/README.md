# exp-002b: Δt invariance of driven entropy production (v0.2.3)

- Preregistered: 2026-12-19, before any v0.2.3 run · Spec v0.2.3 · Track: control

## Question
With reaction attempts defined per unit time (ADR-0015), is the driven excess entropy production Σ̇(D) − Σ̇(E) independent of Δt?

## Setup
- Chemistries 101 and 102 (102 failed exp-002 H1(c)).
- D (two vents, T_v = 3, R_v = 8) and E twins, exactly as in exp-002.
- Δt = 0.0005 for 6×10⁵ steps, i.e. 300 τ, with p_att = 0.05 by the v0.2.3 rule.
- Compare against the exp-002 Δt = 0.001 runs (p_att = 0.1, already v0.2.3-equivalent).
- Second half, SE from 20 paired blocks.

## Pass / fail
For each chemistry, |Δ(0.0005) − Δ(0.001)| / Δ(0.001) ≤ 20%, AND the Break rate per τ of the D runs agrees within 15% between the two Δt.

## Deviations
(none yet)
