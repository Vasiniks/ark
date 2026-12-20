# exp-010a: How far does the vents' chemical disequilibrium reach? (reanalysis of exp-003 saved states)

- Preregistered: 2026-12-19, before any profile was computed (commit before running) · Data: spec v0.2.3, exp-003 runs (engine commit 4488ec1) · Analysis: CPU, read-only · Track B (the 120 random chemistries of exp-003)
- Ember review: docs/reviews/2026-12-19-exp-010a.md (ADR-0020), **agree with changes**. Required changes R1–R3 were applied before any result was seen: G2 takes the minimum over O1 and O2; the pilot wording was clarified; the scratch path was fixed. Optional advice (simplify the robustness rule) was declined so the decision table stays exactly as preregistered.
- Script: `oracle/scripts/exp010a.py`. Helpers: `oracle/ark_oracle/reach.py` (observation only, law 6). Tests: `oracle/tests/test_reach.py`.

## Question
In exp-003 the hot-vent drive raised entropy production in 120/120 chemistries but barely changed organisation: the median Break-rate ratio D/E was 1.07, and no chemistry changed outcome class. In v0.2.3, the only way vent free energy can travel is as chemical disequilibrium: bond states made hot in a vent that relax after the atoms leave. This experiment asks: **how far from a vent does that per-atom chemical disequilibrium persist, at the same local density?** We call this distance the reach ℓ. It also asks whether a minority of chemistries carries a long reach that the pooled answer hides, because of how the §3.5 prior draws chemistries.

## Decision informed
This is item 2 of the ranked queue in docs/STRATEGY.md. It decides which route comes next:
- **exp-011a:** vent geometry. This is a world setting and needs no law change.
- **exp-012:** an energy-carrier law. This is a law change and goes through ADR-0005.
- **§3.5 prior review:** the prior, not the drive, explains the weak organisation.
- **exp-010b:** GPU time series plus a reactions-off control, used if this snapshot reanalysis cannot decide.

**A refinement of STRATEGY.md's wording, stated before any result:** STRATEGY.md compares ℓ with "the vent spacing". The current spacing is 79σ, so any ℓ of a few σ is "≪ spacing". But exp-011a would *change* the spacing, so the useful comparison is with the spacing that a feasible equal-area vent layout could reach. The thresholds below are set that way.

## Outcome → action
Rows are checked in this order; the first that applies decides. The quantities are defined under Measurements; the numbers are under Pass / fail thresholds.

| # | Outcome | Action |
|---|---|---|
| 1 | **Gate fails.** G2: density-support coverage beyond the vent edge is < 90%. Or G1: the sham-vent contrast's 99% CI excludes 0 for O1 or O2. | Do not interpret. Fix the analysis (Deviations section, before looking at the profiles again) and rerun. If it can't be fixed → exp-010b. |
| 2 | **Source-null.** Neither O1 nor O2 has a significant aligned vent-interior effect (A_core) or edge-bin effect (A_edge). Also this row: A_core is not identifiable (in-vent support < 50%) and A_edge is null. | exp-010b. A snapshot of bond state cannot see the drive, or cannot tell "no source" from "source with ℓ < 1σ". This needs time series of turnover and a reactions-off control. |
| 3 | **Pervasive.** Far-field ratio ρ_far (d ≥ 30σ): the 95% CI lower bound is ≥ 1/e for O1 or O2. | Reach is not the bottleneck: the disequilibrium is already everywhere and still doesn't organise. Do the §3.5 prior review first; consider exp-012 only if that review finds nothing. Rewrite the STRATEGY.md diagnosis. |
| 4 | **Long reach.** Pooled ℓ_lo ≥ 7σ for O1 or O2. | exp-011a, standard arm: 16 vents with R_v = 4 at equal total vent area. Keep the current 4 × R_v = 8 as reference. |
| 5 | **Intermediate reach.** 3.5σ ≤ pooled ℓ_lo < 7σ for O1 or O2. | exp-011a, small-vent arm: 64 vents with R_v = 2 plus 16 vents with R_v = 4, at equal total vent area. |
| 6 | **Prior-dominated.** Pooled ℓ_lo < 3.5σ, but either (a) at least one of the 17 preregistered subgroups has ℓ_lo ≥ 3.5σ (O1 or O2) at the one-sided Bonferroni level α = 0.05/17, or (b) ≥ 12/120 chemistries show Holm-significant reach in the band d ∈ [3.5, 9)σ (O1 or O2). | §3.5 prior review first, aimed at the traits of the qualifying subgroup or chemistries. exp-011a and exp-012 wait. |
| 7 | **Short reach.** Pooled ℓ_hi ≤ 3.5σ for both O1 and O2. In addition, no global far-field offset and no "edge null but outer signal" flag. | exp-012 (energy-carrier law): the ADR-0005 path, with a Track A existence proof first. |
| 8 | **Ambiguous.** Anything else: the bounds straddle 3.5σ, the ratio CI is too wide, a global offset is seen without pervasive reach, or a flag is set. | exp-010b (GPU time series + reactions-off control, about 12 chemistries). |

**Robustness rule.** The decision uses density radius r_ρ = 3σ. The same table is also evaluated at r_ρ = 2σ and r_ρ = 5σ. If neither of those gives the same row as r_ρ = 3σ, the final row is 8.

These outcomes lead to four different actions, so the experiment passes the value-of-information gate (ADR-0020).

## Hypothesis (predictions, mine, recorded to be checked)
These are back-of-envelope rates from spec §6 and §9. Per atom there are k_att = 100 attempts per τ; half are pair moves, and each picks one of about 3–6 neighbours within r_react. This gives roughly 10–20 τ⁻¹ attempts per adjacent pair.
- **O1 (saturation).** Free valence left by the vent re-bonds with P_acc ≈ e^{−G₀} = e^{−4} ≈ 0.02. So τ_relax is a few τ. Free atoms have D = 1 σ²/τ, so ℓ ≈ √(Dτ) to √(4Dτ) ≈ 2–4σ.
  - **Prediction:** pooled ℓ for O1 within [1, 3.5]σ.
- **O2 (mean bond energy).** In the vent, the bonds a hot atom carries are less selective (higher mean B). Relaxing them needs a stable bond to break, which costs e^{−(G₀+|B|)} ≈ 10⁻³ at B = −3. So τ_relax is tens of τ, partly shortened by Swap (G₀ₛ = 3). Molecules diffuse slower (D ≈ 1/size).
  - **Prediction:** O2 has the longer reach, ℓ ≈ 3–8σ.
- **Predicted outcome:** row 5 or row 8; row 7 is also plausible. Rows 3 and 4 are not expected.
- **Density.** The D/twin density ratio is about 1/3 in the vent core (thermophoresis, §5.2). Exp-002 saw dense rims at r ≈ 14σ in clustering chemistries; I expect the same here.
- **Subgroups.** The high-catalytic-capacity tertile should have a shorter reach (faster relaxation). The high E-saturation tertile should have a smaller source amplitude.

## Setup
- **Data: reuse only; no new simulation.**
  - **Chemistries:** 120 pairs, seeds 1001–1120. All 240 runs are present in `runs/exp-003-c<seed>-{D,E}`, as listed on 2026-12-19.
  - **D (driven):** 4 vents with T_v = 3, R_v = 8, at (L/4, L/4), (3L/4, L/4), (L/4, 3L/4), (3L/4, 3L/4).
  - **E (twin):** the same vent entries with T_v = 1, so T = T₀ = 1 everywhere. I checked the twin's config.json: there is no temperature structure at all.
  - **Shared settings:** both runs start from the same initial state with the same run seed 1. N = 10,000, L = 158.11σ, density 0.4, Δt = 0.001.
  - **Snapshot:** one final state at step 700,000 (700 τ): `final_state/{pos.f64 (N×2), bonds.i32 (N×4, −1 = empty), types.i32, meta.json}`. meta.json holds the chemistry tables (valence, B, ε, λ) and the type counts.
  - **Outcome class:** read from exp-003 result.json (`metrics.outcome_labels[seed].D`).
- **Geometry.**
  - Vent edge, where T reaches exactly T₀ (§7.1, q ≥ 1.2): r_e = 1.2·R_v = 9.6σ. The reach coordinate is d = r − r_e, where r is the torus distance to the nearest vent centre.
  - Vent centre spacing is L/2 = 79.06σ, and the edge-to-edge gap is 59.9σ. The midpoint between two adjacent vents is at d = 29.9σ. The farthest point from every vent is at r = 55.9σ (d = 46.3σ).
  - Vents take up 4.6% of the area.
- **What the data can't give, which limits the design (fixed now):**
  1. **One snapshot per run.**
     - There is no time series, so τ_relax and D can't be measured separately, and ℓ can't be fitted per chemistry.
     - ℓ is only *bounded*, from the pooled spatial profile. This assumes the vent–bulk exchange is stationary at 700 τ, which holds for fast variables (τ_relax ≪ 700 τ).
     - Slow variables may not be stationary: atoms move about 37σ over the run, so slowly relaxing vent products can spread across the whole box. That would show up as a global far-field offset (row 8), not as reach.
  2. **No reactions-off control with exp-003's geometry.**
     - exp-002's motion-only (M) runs use N = 4,000, 2 vents, an older spec and other chemistries, so they are not comparable.
     - Instead, the per-atom observables are density-standardised against the twin (below).
     - This conditions on local density, and local density partly *responds* to bonding (bonds hold atoms at r₀ = 1). The standardisation can therefore absorb part of a real driven effect. The bias is toward the null, i.e. toward a shorter ℓ.
     - Type-composition (Soret-like) shifts near vents are *not* removed. They count as "driven effect".
  3. **The vent interior is sparse and depleted.**
     - Each run has about 200–300 atoms inside r_e, at about 1/3 of the bulk density in the core. Twin atoms rarely sit at such low local density, so standardisation inside the vent may need atoms outside the twin's density range.
     - Hence: (a) atoms outside the twin's 1–99% density range for their type are excluded, on both sides; (b) the vent-interior amplitude A_core counts only if ≥ 50% of in-vent atoms are in that range; (c) the reach is normalised to the first bin *outside* the vent (d ∈ [0, 1)σ, about 100 atoms per run, at T = T₀ and near-bulk density), not to the vent interior.
  4. **Turnover is invisible in a snapshot.** A drive that only speeds up bond cycling without changing the bond state reads as null. That case goes to row 2 → exp-010b.
     - events.json has Form/Break counts binned by bond length, not by position, so it can't localise rates.
     - metrics.csv and molecules.jsonl are global time series.
  5. **The twin is an ensemble twin, not a pointwise one.** D and E share the initial state and seed but diverge within a few steps. Comparisons are statistical; for each chemistry, the twin supplies the equilibrium relation "bond state at a given type and local density".
  6. **Within one chemistry there are only 4 vents,** i.e. 4 spatially independent replicates. Bonded neighbours are correlated, so atom-level standard errors are anticonservative. Per-chemistry tests are therefore calibrated on a sham-vent null (below), and pooled inference resamples whole chemistries.
  7. **Small subgroups.** The gas class has only 12 chemistries, so its subgroup bootstrap is coarse.

## Compute budget
- **Machine:** CPU (oracle venv, numpy + numba). There is no simulation.
- **Time:** about 1 s per chemistry pair (measured on one pair: 0.8 s), plus about a minute for 10⁴ bootstrap replicates. The total is under 10 min wall. GPU: none.
- **Scheduling:** run it after the exp-009 sweep frees the CPU. It is a single process, so running it alongside is also harmless.

## Pilot and stopping rule
- **Preconditions** (both done 2026-12-19, before any real profile):
  - `pytest tests/test_reach.py` passes.
  - `python scripts/exp010a.py selftest` passes. This runs the whole pipeline on synthetic D/E pairs with a known answer:
    - injected reach ℓ = 5σ (1/e point at d ≈ 5.5σ) → bounds [5, 7]σ, row 5;
    - a pure density confound with no drive effect → standardised edge effect null, row 2, while the unstandardised comparison does see the vents.
- **Pilot:** `analyze --seeds 1001-1012 --diagnostics-only` (12 chemistries, 10%). It writes `pilot-diagnostics.json` with only support coverage and atom counts per bin. The per-chemistry sums are built in memory, but no profile, contrast or reach is computed from them, written, or looked at.
- **Stopping rule.** If the pilot shows any of the following, amend this README in Deviations before the full run:
  - beyond-edge coverage < 0.90 (for example, change MIN_CELL or the support quantiles);
  - fewer than 50 D atoms per chemistry, on average, in the edge bin d ∈ [0, 1)σ (then widen the edge bin to [0, 2)σ);
  - in-vent coverage < 0.5 (then declare now that A_core is not identifiable).

  Otherwise run all 120.
- The full run costs minutes, and 120 is all the data there is, so there is no "scale up" decision to make.

## Measurements
All constants are fixed in `exp010a.py` (block "preregistered constants").

**Per-atom observables** (from the final snapshot; `reach.atom_observables`):
- **O1, saturation:** k_i/v_{t_i}, where k_i is the number of bonds and v the valence. Primary.
- **O2, mean bond energy:** the mean of B_{t_i t_j} over atom i's bonds; defined for k_i ≥ 1. Primary.
- **O3, endergonic fraction:** the fraction of i's bonds with B > 0. Secondary.
- **O4, molecule size:** log₂ of the size of i's molecule (§11.1 components). Secondary.

**Local density.** n_i is the number of other atoms within r_ρ, on the torus (`reach.local_count`). The primary radius is r_ρ = 3σ (about 11 atoms at bulk density); sensitivity runs use 2σ and 5σ. The "type_only" variant (no density conditioning) is reported for comparison only, to show how much of the raw signal is density.

**Density standardisation** (`reach.standardise`). For each chemistry and observable:
- **Reference relation:** g(t, cell) is the twin's mean of the observable over its atoms of type t in local-density cell `cell`. Cells are adaptive integer ranges of n holding ≥ 20 twin atoms each (`density_edges`).
- **Residuals:** δ_i = O_i − g(t_i, cell(n_i)), for every D atom and (in-sample) for every E atom.
- **Support:** atoms whose n_i lies outside the twin's [1%, 99%] range for their type are excluded, on both sides.
- This compares atoms of the same type at the same local density. "Fewer atoms near the vent" changes how many atoms fall in each cell, not the comparison inside a cell.

**Binning.**
- **Distance:** r is the minimum-image distance to the nearest vent centre.
- **Vent bins:** r/R_v ∈ [0, 0.4), [0.4, 0.8) (the core, where s = 1), [0.8, 1.0), [1.0, 1.2) (the ramp).
- **Beyond-edge bins:** d = r − r_e, with edges 0, 1, 2, 3.5, 5, 7, 9, 12, 15, 20, 25, 30, and ≥ 30 (far field).
- **Vent rows:** every atom, in D and in E, belongs to the "row" of its nearest vent. Row A is the two vents at y = L/4; row B is the two at y = 3L/4.

**Driven minus twin, cross-fit sign alignment.**
- **Per row and bin:** Δ_{c,row}(bin) = mean δ over D atoms − mean δ over E atoms. A bin needs ≥ 5 atoms on each side.
- **Why align:** chemistries can respond with opposite signs. For example, the vent breaks exergonic bonds in one chemistry and makes endergonic ones in another, so a plain average could cancel. Each row's profile is therefore multiplied by the sign of the *other* row's Δ in the sign region d ∈ [0, 3.5)σ, and the two rows are averaged.
- **Why cross-fit:** the sign comes from atoms near different vents, about 79σ apart. So noise in the sign is independent of noise in the profile, and a null profile stays centred on 0.
- **Vent interior:** A_core uses the same cross-fit, with the sign taken from the in-vent region r < r_e.
- **Unaligned profile:** a raw-signed profile (rows pooled) is also reported.

**Pooling and uncertainty.**
- **Pooled profile:** the mean over chemistries of the aligned per-chemistry profile. Each chemistry counts once in each bin where it has data.
- **Bootstrap:** 10,000 replicates over chemistries (resampling with replacement), seed 10101. CIs are percentile intervals.

**Reach bounds from one snapshot.** These are bounds, not a fit.
- **Edge amplitude:** A_edge is the pooled aligned Δ in the edge bin d ∈ [0, 1)σ. It is significant if its 95% CI lower bound is > 0.
- **Ratio profile:** ρ(d) = pooled Δ(d) / A_edge, computed inside each bootstrap replicate.
- **ℓ_lo:** the outer edge d of the last bin in the run of consecutive bins, starting at d = 1σ, whose 95% CI lower bound of ρ is ≥ 1/e.
  - If A_edge is significant but the bin [1, 2) already fails, then ℓ_lo = 1σ.
  - If A_edge is not significant, then ℓ_lo = 0.
- **ℓ_hi:** the inner edge d of the first bin (d ≥ 1σ) from which every bin out to d = 30σ has a 95% CI upper bound of ρ < 1/e.
  - If no bin qualifies, then ℓ_hi = ∞ ("not bounded within the half-gap").
  - If A_edge is not significant, then ℓ_hi = 1σ: no disequilibrium is detectable beyond the vent edge.
  - If A_edge is not significant *and* some outer bin's Δ is significantly > 0, the flag "edge null but outer signal" is set (row 8).
- **Interpretation:** the 1/e-reach is the distance beyond which the disequilibrium is provably below 1/e of what leaves the vent. For an exponential decay from the edge it equals the decay length to within one bin (≤ 2σ up to d = 9σ).
- **Detectable reach** (reported): consecutive bins from the edge whose Δ CI lower bound is > 0.
- **Far field:** Δ_far is the aligned Δ at d ≥ 30σ.
  - "Global offset": its 95% CI lower bound is > 0.
  - "Pervasive": the 95% CI lower bound of ρ_far is ≥ 1/e.

**Vent amplitude.** A_core is the aligned Δ pooled over r < r_e. It is significant if its 95% CI lower bound is > 0. It counts only if in-vent support coverage is ≥ 50%.

**Sham vents (null; gate G1).**
- **Placement:** the same pipeline runs with the vents shifted by (L/4, L/4). This puts them at the four points farthest from every real vent (r_real = 55.9σ).
- **Statistic:** the sham contrast is the aligned Δ over r_sham < r_e + 1σ minus the aligned Δ over d_sham ∈ [3.5, 15)σ. If there is no artefact it is 0, even when a global offset exists.

**Per-chemistry band test** (for row 6b).
- **Statistic:** Z_c is the aligned D−E residual difference over d ∈ [3.5, 9)σ, divided by its atom-level SE.
- **Calibration:** Z_c is divided by the sham null scale, 1.4826·median|Z_sham| over chemistries. This absorbs the correlation between bonded neighbours.
- **Test:** one-sided normal p, then Holm at α = 0.05 across the 120 chemistries.
- **Reported:** both the count and the seeds.

**Prior subgroups** (17, fixed now; row 6a).
- Outcome class: gas (12) and clusters (108), from exp-003.
- Tertiles (ties broken by seed) of four traits, plus three K bands:
  - E-twin mean saturation, the equilibrium bond saturation;
  - composition-weighted mean bond energy Σ x_a x_b B_ab;
  - catalytic capacity Σ x_c x_a x_b λ_c(a, b);
  - composition-weighted mean valence;
  - K bands {3–4, 5–6, 7–8}.
- Each subgroup gets ℓ_lo for O1 and O2 at one-sided level 0.05/17 (A_edge significant and ρ lower bound ≥ 1/e at that level), from its own chemistry bootstrap.

**Also reported (descriptive, not decision inputs):**
- the D/twin atom-density ratio by r-bin (thermophoretic depletion and rims);
- O3 and O4 profiles;
- the type_only and raw-signed profiles, i.e. how much of the raw D−E signal is density.

**Outputs.**
- `result.json`: decision row and action, gates, all profiles with CIs, ℓ bounds per variant and observable, subgroups, per-chemistry counts, the traits table, constants, and commits.
- `media/`: profile_{sat,meanB,endo,logsize}.png, density_ratio.png, subgroups.png.

## Pass / fail thresholds (numeric, fixed now)
- **ℓ_long = 7σ.** This is the reach at which a 16-vent R_v = 4 layout with the same total vent area (16·4² = 4·8²) brings ≥ 25% of the T₀ area within reach (24.5% at 7.0σ, 25% at 7.1σ). With the current 4 × R_v = 8 layout, the same ℓ covers only 9.7%.
- **ℓ_short = 3.5σ.** This is the reach at which even 64 vents with R_v = 2 (equal area) cover only 25% of the T₀ area (24.5% at 3.5σ). R_v = 2 is the smallest sensible vent: its core radius, 1.6σ, is just above r_react = 1.5σ. Below this, no discrete-vent layout at this heat budget brings a useful fraction of the bulk within reach.
  - For reference, the current layout needs ℓ = 14.2σ for 25% coverage.
- **"Useful fraction" of space:** ≥ 25% of the T₀ area within ℓ of a vent edge, for some feasible equal-area layout.
- **"Useful fraction" of chemistries:** ≥ 12/120 (10%) Holm-significant chemistries, or one preregistered subgroup (≥ 1/3 of the prior for the tertiles).
- **Reach cut:** 1/e (0.368) of the edge-bin amplitude.
- **Gates:**
  - G2: beyond-edge support coverage ≥ 0.90, taking the minimum over O1 and O2.
  - G1: sham contrast 99% CI includes 0, for both O1 and O2.
  - A_core identifiable: in-vent support coverage ≥ 0.50.
- **Confidence levels:** pooled two-sided 95% (bootstrap percentile). Subgroups one-sided 0.05/17. Per-chemistry Holm 0.05. G1 two-sided 99%.
- **Reading the rows:** row 7 needs ℓ_hi ≤ 3.5σ for both O1 and O2. Rows 4 and 5 need ℓ_lo above the threshold for either one, because a carrier exists if any per-atom state carries it.
- **Bin alignment:** 3.5 and 7 are bin edges, so "ℓ_lo ≥ 3.5" means the bins out to d = 3.5σ all have ρ ≥ 1/e.

## Deviations (added after running; never edit the sections above)
- **D1 (2026-12-19 20:58, after the gate result, before any profile was viewed).**
  - The Ember review fixes R1–R3 were applied before the pilot (see the header).
  - **Pilot:** beyond-edge coverage 0.986; in-vent coverage 0.87; about 99 D atoms per chemistry in the edge bin. All pass, so the full run went ahead unchanged.

## Result
- **Row 1: gate fail (G1).** Not interpreted. Data: result.json (120 chemistries, 10 s). The profile plots in media/ were **not looked at** for this decision.
- **Gate values:**
  - G2 coverage: 0.985, pass.
  - G1 sham contrast, primary variant r_ρ = 3σ:
    - O1 (sat): point −0.0060, 99% CI [−0.0116, −0.0007]. Excludes 0, so **fail**.
    - O2 (meanB): point −0.0089, CI [−0.038, 0.016]. Pass.
  - In the r_ρ = 2σ and 5σ variants and in type-only standardisation, O1 includes 0, but only narrowly: the upper bounds are +0.001 to +0.006.
- **Why it can't be fixed within 010a.** The sham contrast compares the sham vent core with a band 3.5–15σ from the sham edge. That band is up to about 24σ closer to the real vents than the sham core is. So a real long-range effect of the drive, with reach of tens of σ, gives a nonzero sham contrast, just as an analysis artefact would.
  - With one snapshot per run and no reactions-off control, we cannot tell these apart.
  - Changing the sham placement or the band after seeing the gate fail would be moving the goalposts.
  - The README's own fallback therefore applies: **→ exp-010b.** That means time series of reaction events by position on the GPU engine, plus a reactions-off control at the same geometry. It separates "drive reaches far" from "artefact" directly.
- **What this does tell us:** a snapshot of bond state is too weak an instrument for this question. The weak and possibly long-range signal fits exp-003's 1.07 median turnover ratio, but it is not evidence for any reach value.
