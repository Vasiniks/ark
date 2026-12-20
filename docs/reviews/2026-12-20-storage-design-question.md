# Review: Storage design question (2026-12-20)

- Reviewer: Ember (independent).
- Evidence given: docs/research/2026-12-20-storage-design-question.md, spec v0.3 (§3.4, §6.2–§6.4, §6.7, §9 constants table, §8.3), oracle/ark_oracle/chemistry.py, reactions.py, excitation.py, config.py, ADR-0019, ADR-0021, ADR-0022 + A1 and its acceptance review, exp-012a/b/c READMEs and Result sections, STRATEGY (Diagnosis: storage), runs/exp-012c-c1044-D/config.json and snapshots/ layout, earlier reviews. Conclusion was in the document under review; this review re-derives it from primary sources.
- **Verdict: agree with changes.**

## 1. Structural claim — does v0.3 really have no long-lived bond-level storage?

**Confirmed. No counterexample found.**

- Spec §6.3: Form/Break G‡ = max(0, G₀ − Λ(i,j)), Λ = sum of λ over catalysts within r_cat of midpoint. Code `catalysis_pair` in reactions.py and `G = max(0.0, G0 - ...)` matches.
- Spec §6.4 acceptance: P = exp(−[max(Ei,Ef)+G‡−Ei]/T). For downhill Break (Ef < Ei), P = exp(−G‡/T). At T₀=1, lifetime ~ exp(G‡)/k_att per attempt pathway. Since G‡ ≤ G₀ = 4, max uncatalysed lifetime is exp(4)/100 ≈ 0.55 τ per bond per valid partner fraction; with ~0.4 partner fraction and p_att=0.1 path, ~0.5–1 τ as stated.
- Catalysis only makes it faster: Λ ≥ 0, so G‡ ≤ G₀. In dense clusters Λ ≥ G₀ → G‡=0 is common (exp-012a measured turnover only 3.2× B8 vs 55× barrier-only expectation). So cluster storage is strictly worse.
- Swap path: §6.3 Swap G‡ = max(0, G₀ₛ − (Λ(a,b)+Λ(b,c))/2), G₀ₛ=3 < G₀. Also ≤ 3. No loophole — Swap replaces one bond with another, cannot hide energy when both barriers ≤4.
- Multi-bond molecules: molecule identity is connected-component; each bond still independently breaks with barrier ≤4. Cooperative "all bonds must break" argument fails because Swap can rearrange without fully breaking connectivity, and Break only needs one bond. The molecule's fragmentation rate is sum of individual bond rates — shorter, not longer, lifetime for larger molecules.
- Excitation held in clusters: v0.3 excited state lives 100–400 τ (G_x=10, uncatalysed flip; coupled loss via Λ̂=max capped at G_x−κ₀=7). But excitation is on atoms (e_i), not on bonds. Once used via coupled Form, the resulting bond's persistence is via G₀=4 path. exp-012b/c measured exactly this: use flux detected (4.4e-5 per X per τ), standing excess null, lifetime about 1 τ.
- Bottom line: the only barrier above ~7 in v0.3 is G_x, on atom internal state, not on bonds. No bond-level structure can persist ~1000 τ. Storage for 1000 τ needs ~11.5 kT (ln(1000·k_att) with k_att=100, adjusted for partner fraction). Calculation in document correct.

Minor numerical note: document says "0.5 τ per attempt" — more precisely 0.55 τ per ideal attempt at T₀, divided by valid-partner probability (~0.4) and proposal coin (0.5), giving attempts ~20/τ; lifetime ~ exp(4)/20 ≈ 2.7 τ at best before catalysis. Observed ~1 τ in exp-012b is consistent. The order-of-magnitude claim stands.

## 2. Options A–D

### Correctness and completeness

Options cover the natural axes: (A) make G₀ heterogeneous via chemistry, (B) change catalysis aggregation rule, (C) put excitation on bonds, (D) stop. They are not exhaustive — see missed option below — but are the highest-VOI candidates.

### Law compliance

- **Detailed balance:** A: barrier depends only on pair type and catalytic environment (positions+types), forward/reverse share same Λ, same as current §6.3. OK. B: Λ̂=max also position+type only, already validated in v0.3 coupled channel. OK. C: e on bond needs careful proposal symmetry (which atom's visit proposes which bond excitation), analogous to ADR-0022 review R1/R3; feasible but more state, not a DB violation per se.
- **"No biology programmed in":** All options satisfy. A is a kinetic property drawn from chemistry (analogous to real variation in activation energies). B is a physical assumption about catalytic saturation (max vs sum — both are abstract). C is an internal state. None names metabolism, reproduction, etc.
- **"Constants drawn, not tuned" (law 7):** A explicitly draws G₀(a,b) from chemistry seed — compliant. Must come from CHEM stream, new group (group 5), to keep existing tables frozen (same pattern as ADR-0022 group 4). B changes constant aggregation, not drawn per se, but G₀(a,b) is drawn if combined with A; G₀ constant alone is a physical constant like G_x. Compliant.
- **Nesting:** Document correctly notes A breaks nesting of v0.2.3 unless G_lo=G_hi=4. Same for B. C also breaks nesting if e-on-bond exists at p_x>0. D preserves nesting.

### Costs

- A alone: invalidates all v0.2.3 Track B turnovers and reach maps; earlier results stay valid as labelled v0.2.3 but cannot be pooled. Requires re-running exp-012a-style calibration.
- B alone or A+B: core law change altering all equilibrium kinetics (§6.3 sum→max). Exp-003 detailed-balance and turnover checks must be re-done. Larger invalidation than A.
- C: new state on bonds (not atoms), new moves, forces unchanged per ADR-0022 pattern. Similar code cost to ADR-0022, plus proposal-symmetry argument for bond-state. Energy still not in "structure in useful sense" — document's con is correct.
- D: no code cost, but leaves ladder at "drive without organisation".

### Missed / smaller option

- **Option E (smaller than A): kinetic asymmetry via B₁-driven contrast.** If high-G₀ bonds correlate with exergonic B_ab (negative B), then uphill products that persist are the exergonic ones that would form anyway. Not storage. What would help is anti-correlation plus type-specific catalysis: but that is already A (high G₀) plus existing λ specificity.
- **Option F (intermediate between B and current): cap Λ at κ_cap.** E.g., Λ_capped = min(Λ, 2·κ₀). Then G‡ ≥ G₀−2κ₀ = −2→0? Actually G₀=4, κ₀=3, so floor 0 anyway for uniform G₀. With A (G₀ up to 12), cap at e.g. 3 gives floor 9. This is a one-parameter change that interpolates between sum and max, and is physically plausible (enzyme active-site occupancy saturates). Simpler than full max replacement and less invasive. Should be mentioned as variant of B.
- **Option G: asymmetric catalysis (λ_Form ≠ λ_Break).** Rejected — breaks detailed balance unless compensated by cycle, which would be non-equilibrium driving hidden in catalysis. Violates law 3. Do not pursue.
- **Smallest true option is A with narrow range**, e.g., G₀(a,b) ~ U[3,6] initially, to test clamp hypothesis before wider range. But document already proposes cheap Λ reanalysis first, which is even cheaper.

## 3. Proposed Λ reanalysis

### Is it right discriminating step?

Yes, highest VOI/hour. ~1 min per run, 8 runs, no new simulation. Directly measures whether A suffices in far bulk (low Λ → high G₀ bonds survive) or B needed (high Λ clamps even far from vents). Decision between A and B before any ADR — correct order per ADR-0020.

### Is it specified well enough?

Not yet. Required specification added below.

- **Snapshots contain what is needed:** runs/exp-012c-c1044-D/snapshots/ has pos_*.f32 (positions, N=10000, 8 bytes per float? Actually f32 = 4 bytes, 2 coords) and bonds_*.i32, e.i8, types.i32, etc. From exp-012c README and file listing, snapshots are engine format (pos.f64, bonds.i32, e.i8, types.i32). Need Λ distribution at bonded pairs and candidate pairs within r_b. Positions+types+chemistry lam table are sufficient to recompute Λ via catalysis_pair logic (sum over atoms within r_cat=2.0 of midpoint). So snapshots are sufficient — no engine rerun needed. Config.json contains chemistry seed and physics, so lam table reconstructible.

- **What it does NOT contain:** direct Λ values; must be recomputed. Also no "far-zone" label in snapshot — need T(x) or vent positions + distance to infer d ≥ ℓ_S = 4.7σ. Vent positions are in config.json (experiment spec), or can be reconstructed from temperature module: 4 vents at quarter points, R_v=8, L=158.11. So far-zone computable.

### Exact statistic and threshold

Current text says "If Λ is mostly well below about 7 in the far bulk, the clamp is not binding there, and A is enough." G₀(a,b) does not exist yet, so threshold relative to what? Required:

- For A: G₀(a,b) ~ U[G_lo, G_hi], say [2,12] mean 7. Storage needs G₀(a,b) − Λ ≥ G_need ≈ 8–10 for 100–1000 τ persistence (exp(G)/k_att). Drawn G₀ above mean (7–12) would store only if Λ < G₀ − 8.
- Define statistic: for each far-zone bonded pair (and optionally candidate pair within r_react), compute Λ via §6.3 sum. Build CDF of Λ in far zone, per stratum, pooled over snapshots (late window, 100 snapshots per run). Report percentiles: p50, p90, p95, p99, and fractions with Λ ≥ 4, ≥7, ≥8, ≥10.
- Decision threshold:
  - If P(Λ ≥ 8) < 0.2 in far bulk (i.e., >80% of far pairs have Λ < 8), then for G_hi=12, P(G₀−Λ ≥ 4) is still high for high-G₀ pairs. But need G₀−Λ ≥ 10 for 1000 τ. Actually need P(G₀−Λ ≥ 10) non-negligible. With G_hi=12, need Λ ≤ 2. So more precise: compute expected survival probability E_{G₀∼U[2,12]}[exp(−(G₀−Λ)⁺)] or simply fraction with Λ ≤ 2, ≤4.
  - Propose: **A suffices if far-zone median Λ ≤ 2 and p90 ≤ 5.** Then max barrier 12−5=7 gives ~100 τ median for high-G₀ draws, enough to see organisation in 5000 τ runs. If far-zone p90 ≥ 8, then even G_hi=12 gives G‡=4 for 90% of pairs — same as today — and B (or capped Λ) needed.
  - Report also far-vs-near Λ: near vents and clusters likely higher, showing clamping is environment-dependent.

- Implementation: ~100 snapshots × 10000 atoms × ~1–2 bonds per atom → ~1e6 Λ evaluations per run, each scanning ~5 neighbours within r_cat. ~5e6 ops per run, ~1 sec in Python with cell lists? Without cell lists O(N²) impossible. Need oracle's cell-list or engine's. Use oracle's catalysis_pair with cell lists, or approximate with neighbour search. Must be <1 min per run — use numba or reuse existing analysis code pattern.

## 4. Value of information — is adding storage law right next move vs D?

**D (stop, map boundary) as published minimum is defensible, but B/A Track A existence proof has higher VOI per compute hour for the project goal.**

Reasoning:

- Project goal: how far up ladder fixed simple laws go. v0.3 currently stops at "drive without organisation at 5000 τ" — already a publishable boundary (Track B map). Exp-012c was well-powered (O1/O3 detectable 0.1–1.4%, 3–30× below floor). Extending runs or adding chemistries without storage has low VOI (confirmed by review 2026-12-20-exp-012c-result.md S1–S4).
- Adding storage law (A or B) is minimal law increase (one drawn constant per pair, or one-line catalysis aggregation change), analogous to ADR-0022. It directly addresses diagnosed bottleneck: persistence, not delivery. Without it, no metabolism/heredity step is reachable — ladder stops.
- Option D's alternatives (§3.5 prior review, N=1e5 cross-check) are:
  - Prior review: low cost, moderate VOI, but does not change barrier ceiling. May shift cluster fraction but not storage lifetime. Should be done in parallel (CPU task, <1 h) — not mutually exclusive with storage ADR.
  - N=1e5 cross-check: high compute (GPU hours), low VOI because organisation upper bound already 1–2% at N=1e4 with paired controls. Rare fluctuations scale as 1/√N, not new physics. Lower priority.
  - Engine efficiency tasks: not research VOI.
- Therefore: Λ reanalysis (minutes) → ADR for chosen option (A or B or capped variant) → Track A existence proof (designed chemistry with high-G₀ endergonic pair that coupled channel can make, measure persistence 100–1000 τ) → only then Track B. This sequence has highest VOI. D should be recorded as "v0.3 boundary" regardless, so stopping is not loss — we already have the mapped negative. Adding law does not erase it (nesting via p_x=0 still holds for v0.3 results, but v0.4 with G₀(a,b) does not nest v0.2.3 — results must be labelled by spec version per ADR-0021 Consequences).

## Required changes

| # | Required change | Why |
|---|---|---|
| R1 | Fix Λ reanalysis spec: define exact statistic as CDF of §6.3 Λ at far-zone bonded pairs (d ≥ 4.7σ) and at candidate pairs within r_react, per stratum, pooled over 100 late snapshots per run. Report p50, p90, p95, fractions Λ ≥2,4,7,8,10. Decision rule: if far-zone p90 ≤5 and P(Λ ≤2) ≥0.3, A may suffice (G_hi=12, survival ≥100 τ for high draws); if p90 ≥8 in far bulk, A fails in clusters and B or capped-Λ variant needed. Include implementation note: must use cell lists (oracle's catalysis_pair or engine reader) to stay <1 min per run. | Current proposal lacks threshold and feasibility detail; G₀(a,b) does not exist so "below 7" is not anchored |
| R2 | State that snapshots contain sufficient data (positions, bonds, types, e) and config.json contains chemistry seed + vent geometry to reconstruct Λ and far-zone label (d from nearest vent edge, vents at quarter points L/2 periodic, R_v=8, r_e=9.6). No new runs needed. Also state method to reconstruct lam table: Chemistry.from_seed(seed, physics). | Reviewer must verify data availability from runs/exp-012c-c1044-D/ |
| R3 | Add Option F (capped Λ) as intermediate: Λ_capped = min(Λ, Λ_cap) with Λ_cap ~ κ₀ or 2κ₀, giving G‡ floor G₀−Λ_cap. One extra physical constant, interpolates A and B, less invasive than full max replacement. Mention anti-correlation caveat for A (high G₀ must not correlate with exergonic B that forms anyway). | Options incomplete; capped sum is smaller change than sum→max and physically plausible (active-site saturation) |
| R4 | In ADR that follows, require CHEM group 5 draw for G₀(a,b) (if A chosen), frozen groups 0–4, hash test v0.3 tables unchanged — same pattern as ADR-0022 group 4. Record spec version as v0.4-draft with nesting note: v0.4 at G_lo=G_hi=4 is bit-identical to v0.3 at p_x conditions. Earlier Track B results stay valid as labelled v0.2.3/v0.3 results, never pooled. | Law 7 + nesting requirement from ADR-0021/0022 precedent |
| R5 | Clarify VOI ranking in ADR preregistration: (1) Λ reanalysis (minutes), (2) §3.5 prior review (CPU, <1 h, parallelizable), (3) Track A storage existence proof (GPU, ~1–2 h), (4) N=1e5 cross-check only if storage proof shows organisation (low priority now). Explicitly state that D's "drive without storage" remains the v0.3 boundary claim regardless of v0.4 outcome. | Project goal requires explicit VOI ordering per ADR-0020 |
| R6 | Correct lifetime arithmetic: state exp(G‡)/(k_att·f_valid) not exp(G‡)/k_att, with f_valid≈0.4 partner fraction and p_att coin 0.5, so effective attempt rate ≈20/τ, giving uncatalysed G₀=4 lifetime ≈2–3 τ ideal, ~1 τ observed due to catalysis. This does not change conclusion but fixes quantitative statement. | Factual accuracy |
| R7 | Explicitly rule out Swap and multi-bond cooperative storage as counterexamples: Swap barrier ≤3, and multi-bond molecule fragmentation rate is sum of bond rates, so larger molecules are less stable, not more. Include this in ADR's "why needed" section. | Closes structural-claim loopholes |

## Optional suggestions

- S1: Before ADR, run Λ reanalysis on one gas chemistry (1109) and one cluster chemistry (1015) to get quick far-vs-near contrast; include histogram of Λ vs distance.
- S2: In Track A proof, design chemistry where high-G₀ pair has B>0 (endergonic) and is catalysed by an independent type, so persistence is not confounded with exergonic bonds forming anyway. Measure bond lifetime distribution directly, not just standing excess.
- S3: Consider whether G₀(a,b) should be symmetric and clipped at 0 (G‡=max(0,G₀−Λ) already clips). Prior U[2,12] gives mean 7; alternative log-uniform may give better contrast. Preregister one prior choice.
- S4: Plot exp-012a turnover vs Λ: turnover dropped 4.5× base→G₀=7 at κ₀=3, not 20×, showing sum saturation. This figure belongs in ADR as evidence for R-x1 analog (storage needs cap).
- S5: Keep condensate detector parked until Track A storage proof passes — re-reading exp-012c organic null at 0.1–1.4% sensitivity, no detector would have changed row 5.

## Summary

Structural claim confirmed: downhill Break barrier ≤ G₀=4, no bond-level storage in v0.3; Swap does not provide loophole. Options A–D are law-compliant (DB, no biology, drawn constants if group 5 used), but incomplete without capped-Λ variant (F). Λ reanalysis is right next step, cheap, and specified above with exact CDF statistics and anchored thresholds (p90 ≤5 vs ≥8). It needs cell-list implementation to stay <1 min per run. After that, adding storage law (A or capped variant) has higher VOI than D's alternatives, because v0.3 boundary is already mapped as publishable negative and further runs without storage cannot climb ladder. Fix R1–R7 before ADR draft.
