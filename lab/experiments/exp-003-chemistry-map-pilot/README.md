# exp-003: Random-chemistry map, pilot (Track B)

- Preregistered: 2026-12-19, before any run · Spec v0.2.3 · Engine: GPU (Metal, M2 Pro) · Track: B (headline series, ADR-0004)

## Question
Across random chemistries drawn from the §3.5 prior, what fraction reach each level of organisation, and how often does hot-vent driving change that organisation compared with an equilibrium twin?

## Hypotheses (predictions, recorded to be checked)
- P1: outcome class fractions in driven runs: gas 15–40%, clusters 50–80%, gel 0–20%.
- P2: driven bond turnover exceeds the twin in at least 90% of chemistries (exp-002: 12/12).
- P3: at least one organisation measure differs from the twin in 20–60% of chemistries (exp-002: 5/12).
- P4: largest-molecule size differs from the twin in at most 10% of chemistries (exp-002: 0/12).
- No compartments are measured in this pilot (the detector is M3).

## Setup
- 120 chemistries, seeds 1001–1120 (§3.5 prior).
- Per chemistry, two runs from the same initial state and run seed 1:
  - (D) driven: 4 vents, T_v = 3, R_v = 8, centred at (L/4, L/4), (3L/4, L/4), (L/4, 3L/4), (3L/4, 3L/4);
  - (E) equilibrium twin, T_v = 1.
- N = 10,000, density 0.4 (L ≈ 158.1, rounded to f32), Δt = 0.001, k_att = 100.
- 5×10⁵ warm-up steps, then a 2×10⁵-step window (700 τ total).
- Observables every 1,000 steps. Render D runs every 5,000 steps; keep mp4s only for runs selected as samples.
- Engine: ark-engine, run concurrently up to the throughput optimum (measured before launch, not a scientific parameter). Device string recorded.

## Measurements (window, D vs E, SE from 20 paired blocks)
- Outcome class (driven run): gas if mean molecule size < 1.5; gel if largest molecule > 50% of atoms; otherwise clusters.
- Break rate per τ; mean molecule size; distinct molecule hashes; largest molecule; bonds by type pair.
- Σ̇(D) − Σ̇(E) as a sanity check (must be > 0 beyond 3 SE in every chemistry, as in exp-002 H1(a)).
- **Difference rule:** |Δ| > 3·√(SE_D² + SE_E²) AND |Δ| > the twin's own window drift (OLS slope × window length). Report the count with Holm correction across chemistries (α = 0.01) and without.

## Pass / fail
- **Hard check (physics):** the Σ̇ sanity check holds in all 120 chemistries; invariants hold (conservation exact, ledger within the §10.6 tolerance). Any failure here is a bug.
- P1–P4 are predictions; the result records which held, with exact fractions and 95% Wilson intervals.

## Outputs
result.json; a class-fraction bar chart; scatter plots of D−E effect sizes; a contact sheet of final D frames (120 thumbnails); the 4 most "driven-organised" chemistries as sample mp4s (≤ 3 MB each), also copied to lab/samples/.

## Amendment A1 — 2026-12-19, after launch, before any analysis beyond a 2-chemistry pipeline smoke test
These are interpretation choices the preregistration left open, fixed now before results exist:
- **Deciding count:** P2–P4 are decided by the Holm-corrected count (α = 0.01 across 120 chemistries); uncorrected counts are always reported beside it.
- **P3 family:** within each chemistry, p = min(1, 3·min p) over the three organisation measures (mean molecule size, distinct hashes, largest molecule); then Holm across chemistries.
- **Drift gate:** p is set to 1 when |Δ| ≤ |E-twin drift over the window|.
- **Runner:** 4 concurrent engine processes, chosen by a throughput test (not a scientific parameter). Engine ledger rows now check atoms and bonds for real; this had been hard-coded in the phase-2 commit and was fixed before launch.

## Deviations
(none yet)

## Result — 2026-12-19 11:38: hard checks PASS; P3 held (Holm); P1, P2, P4 not held (result.json)
- **Hard checks:** 168,240 invariant checks over 240 runs with 0 violations. Driven entropy production exceeds the twin in **120/120** chemistries (5–93 SE; Δ = 45–453 k_B/τ).
- **P1 not held.** Driven classes: gas 12/120 = 10% (95% CI 5.8–16.7%; predicted 15–40%); clusters 108/120 = 90% (83–94%; predicted 50–80%); gel 0/120 (0–3.1%). The equilibrium twins give exactly the same split, 12/108/0, and no chemistry changes class under driving. The §3.5 prior is dominated by clustering chemistries.
- **P2 not held, narrowly.** Driven bond turnover > twin in 107/120 = 89.2% (82–94%), against the ≥ 90% prediction. 114/120 have z > 3 before the drift gate. Median Break-rate ratio D/E is 1.07 (range 1.00–2.13). The drive speeds chemistry modestly almost everywhere.
- **P3 held (Holm), not held uncorrected.** At least one organisation measure differs in 63/120 = 52.5% (Holm) or 74/120 = 61.7% (uncorrected), against the predicted 20–60%. Mean molecule size differs in 52 (uncorrected); in 37 of those, driven molecules are *smaller*.
- **P4 not held.** Largest-molecule size differs in 14/120 = 11.7% (Holm), against ≤ 10% predicted.
- **Compartment census (ADR-0016 detector, final snapshots only; compartment-census.txt):** bond-wall compartments in 8/120 D and 4/120 E final states, 25 in total, typically 20–57σ². The largest is 146σ² in c1086-D. Given exp-004 (median lifetime ≤ 5 τ), these are almost certainly momentary floc pockets; with single snapshots no lifetime can be measured.
- **Samples:** lab/samples/exp003-{1109,1115,1015,1028}.mp4 (the most driven-organised).
- **Summary:** across 120 random chemistries the hot-vent drive is always thermodynamically real but organisationally weak. It changes bond turnover and small organisation measures in about half the chemistries, never changes the outcome class, and does not create persistent structure.
