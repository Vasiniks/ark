# exp-012b: Track A existence proof. Does the excited-state carrier deliver vent energy beyond the vents?

- Preregistered: 2026-12-20 (committed before running) · Spec: v0.3-draft (ADR-0022 law on) · **Track A** (designed chemistry, labelled)
- Ember review: docs/reviews/2026-12-20-exp-012b.md (ADR-0020), **agree with changes**. R1–R5 were applied before any run. R1 led to ADR-0022 amendment A1 (G_x = 10), which has its own review.
- Runner and analysis: `engine/tools/exp012b.py`. It reuses exp-010b's K0 fit, thresholds and statistics.

## Question
The ADR-0022 law (with amendment A1, G_x = 10) sets an effective carrier lifetime of about 70 τ in this chemistry. In a chemistry built to give it a fair chance (a mobile carrier, no catalysed sink in the bulk), does the drive reach ℓ ≥ ℓ_S = 4.7σ? And does the carrier pay for an endergonic bond away from the vents?

## Decision informed
Whether ADR-0022 is accepted into spec v0.3 for Track B use, revised, or rejected.
- If the law cannot reach ℓ_S even in Track A, no random chemistry will.
- A positive result here is an existence proof only. It says nothing about how often random chemistries reach it; that is exp-012c, Track B.

## Outcome → action
**Primary statistic:** ℓ of the **total nominal chemical energy flux** (bond energy plus excitation energy), from the D runs, pooled over run seeds.

| # | Outcome | Action |
|---|---|---|
| 1 | G1 fails: the E twin's vent uptake or near release has \|z\| > 2.576 | Fix the pipeline once and re-analyse (Deviations). If it can't be fixed, the result is uninterpretable: report it and redesign. |
| 2 | **Reach:** ℓ_lo ≥ ℓ_S | **ADR-0022 accepted** (spec v0.3 written; Ember review of the acceptance). Next: preregister exp-012c, Track B reach and organisation at ≥ 5000 τ (exp-010b modifier). |
| 3 | **Short:** ℓ_hi < ℓ_S | Not accepted as is. Diagnose with the descriptive split: τ_eff measured against the predicted 70 τ, D_X measured, flip loss against coupled loss. Then: **(3a)** if √(D_X·τ_eff,meas) ≥ ℓ_S but the flux reach is short, the pipeline or geometry is suspect. Re-analyse once (Deviations); no law change. **(3b)** if τ_eff or D_X is the limit, *at most one* further amendment (A2) is allowed, under fixed constraints (review R2): G_x ≤ 12; the value is computed from the measured τ_eff and D_X with the A1 formula to give a predicted ℓ = 2·ℓ_S; same chemistry; same seeds 1–4 run afresh; an ADR amendment and an Ember review before the rerun; the same table, applied once. **(3c)** if 3b's rerun is still short, or 3b is not applicable: reject ADR-0022 and park the excited-carrier route. |
| 4 | Ambiguous: ℓ_lo < ℓ_S ≤ ℓ_hi | Double the window, with the same seeds continued, and apply the same table once. Still ambiguous → row 3. |

**Secondary (use).** Excess X–A bonds (D minus E, per atom) at d ∈ [5, 15)σ from the vent edge, compared with the law-off control D0.
- Reported with a CI. It is not a decision input.
- It confirms or denies that the carrier pays for endergonic chemistry at a distance.
- If row 2 holds but the excess is absent, this is noted in the ADR acceptance as "reach without use", and exp-012c must address it.

## Hypothesis (predictions)
- **Loss channels** (ADR-0022 A1 arithmetic; review R1). Excited X is lost by:
  - **flips:** 50·e^{−10} = 0.0023/τ;
  - **coupled Forms with a free A:** about 20/τ attempts (valid-partner fraction ≈ 0.4), accepted at e^{−7} next to a C and e^{−10} otherwise.
- C is **20%** of atoms, so P(≥ 1 C within r_cat) ≈ 1 − e^{−0.2·0.4·4π} ≈ 0.63. That gives a coupled loss of 20·(0.63e⁻⁷ + 0.37e⁻¹⁰) ≈ 0.012/τ.
- τ_eff ≈ 1/(0.0023 + 0.012) ≈ 70 τ.
- X has no attractive contacts (a gas atom) and is mostly unbonded, so D_X ≈ 0.8–1 σ²/τ.
- **Prediction:** ℓ ≈ √(D·τ_eff) ≈ 7.5–8.4σ, i.e. **row 2**.
  - A short result (row 3) would mean the loss model is wrong. For example, D_X is much lower than assumed, or coupled loss is concentrated near the vents.
  - For comparison, at the original G_x = 8 the same arithmetic gives ℓ ≈ 3σ.
- **Use:**
  - Coupled Form (X–A formation paid by E*) happens at about 0.018/τ per excited X next to a C, i.e. at ≈ 0.6 × 0.018 ≈ 0.011/τ per excited X in the bulk.
  - Prediction: an X–A excess in D at d ∈ [5, 15)σ, and none in D0 beyond about 1σ, as in exp-010b.
## Setup
**Chemistry (Track A, designed; label "exp-012b carrier").** K = 3, all valence 1, N = 10,000.

| Type | Role | Fraction | E* (kT₀) |
|---|---|---|---|
| X | carrier | 0.4 | 5 |
| A | acceptor | 0.4 | 20 (it effectively never excites: at T_v = 3 the fraction is ≈ e^{−6.7} ≈ 0.001) |
| C | catalyst | 0.2 | 20 |

- **ε:** all 0 (no contact attraction; a gas). The core repulsion stays.
- **B:**
  - B_XA = +3 (endergonic: the "charged" product);
  - every other pair +4 (disfavoured, so mostly monomers).
- **λ:**
  - λ_C(X, A) = 3, so a coupled X*–A Form next to a C has G‡ = 5, and a plain X–A Break next to a C has G‡ = 1;
  - every other λ is 0.
- **Driving and world:** as exp-010b.
  - L = 158.11σ, density 0.4, Δt = 0.001, k_att = 100/τ, so p_x = 0.1.
  - 4 vents, R_v = 8, at the quarter points, T_v = 3.
  - **G_x = 10** (ADR-0022 A1), set explicitly in every export. G₀/G₀ₛ/κ₀ stay at v0.2.3 values.
- **Arms**, each with run seeds 1–4:
  - **D:** law on, T_v = 3.
  - **E:** law on, T_v = 1, uniform T. This is the exact null twin.
  - **D0:** law off (p_x = 0), T_v = 3, for the use comparison only.
- **Start:** random non-overlapping placement (INIT stream), all atoms ground, no bonds.
  - Burn-in 400 τ, about 5.7 τ_eff (review R5).
    - E starts all-ground. Its equilibrium excited fraction of X at T₀ is 1/(1 + e⁵) = 0.0067, and the gap closes on the τ_eff scale.
    - Bonds relax on the G₀ = 4 scale, in a few τ.
  - Window 600 τ, as 24 blocks of 25 τ.
- **Observation:** exp-010b flags plus the excitation histogram (engine README, "Excitation law"); `--rxn-hist-width 0.4 --rxn-hist-bins 141 --hist-every 25000 --profile-every 1000`.

## Compute budget
- Law on: about 2600 steps/s for a single process at N = 10⁴. With 4 concurrent jobs, about 3500 steps/s in aggregate (to be measured in the pilot).
- 12 runs × 1000 τ = 12 M steps, about 1 h. Row 4 adds about 1 h. Worst case about 2 h, under 4 h.
- Analysis: seconds, on the CPU.

## Pilot and stopping rule
**Pilot:** run seed 1, D and E, for the full 1000 τ (these are part of the main set). `analyze --pilot` reports only:
- the source S and its z;
- the E baseline;
- the excited fraction in the vent and in the bulk;
- the measured τ_eff, from the bulk loss counts: (flips down + coupled Forms) / excited atom-time.

**Source power (review R4).**
- Expected vent loading: about 0.16 of X in the vents excited (1/(1 + e^{5/3})), about 20 excited atoms at a time.
- About 0.3–0.6 excited X leave the vents per τ, carrying 5 kT each. Add the X–A bond term.
- Expected S ≈ 2–4 kT/τ, with SE ≈ 0.6 kT/τ per seed over 600 τ, so z ≈ 3–6 per seed.
- **A window doubling is therefore likely, and budgeted** (worst case 2 h).

**Stopping rule:**
- If S has z < 5 for pilot seed 1, the window doubles, for all runs, before the main set.
- If the measured bulk τ_eff < 20 τ, so that coupled loss dominates far more than predicted, the experiment still runs: that outcome is part of the question.

## Measurements
- **Observable** per bin and 25 τ block: H = Σ_pairs B_ab·(net bond change)_ab + Σ_types E*_t·(net excitation change)_t.
  - This is the **nominal** chemical energy (review R3), as in exp-010b: bond constants B plus excitation energies E*, at fixed constants.
  - It excludes the spring and non-bonded parts of each event's exact ΔU. Those are vibrational noise, and the exact ledger closes on U_total separately (§8.3, ADR-0022).
  - The exact excitation-ΔU histogram is reported as descriptive.
  - Bond changes include coupled Form and Break. Excitation changes include flips and coupled moves.
  - H is the change in nominal chemical energy, i.e. bond plus excitation energy at fixed constants.
  - It is the exp-010b observable extended by the excitation term. The sign argument still holds: a higher T raises mean chemical energy.
- **Baseline, source, release profile, K0 fit, ℓ grid and G1:** exactly as exp-010b (its README, Measurements), with r_e = 9.6σ and fit bins d ∈ [0, 29.6)σ.
- **Pooling over seeds:**
  - ℓ comes from the profile summed over the 4 D seeds.
  - The CI comes from a block bootstrap: 10,000 replicates, seed 12021, resampling (seed, block) pairs with replacement.
  - **Bootstrap blocks are 100 τ, longer than τ_eff ≈ 70 τ** (review, optional advice adopted). That gives 6 blocks per seed and 24 in all.
  - The lag-1 autocorrelation of the 25 τ block source is reported.
  - [ℓ_lo, ℓ_hi] is the 95% percentile interval.
  - G1 uses the 4 E seeds, combined the same way.
  - There is one chemistry, so there are no stratum weights.
- **Descriptive:**
  - τ_eff in the bulk (d > 15σ): excited atom-time per (flips down plus coupled Forms), split into flip and coupled;
  - D_X, from the MSD of X atoms in the motion-only rerun of the last 50 τ, or from metrics if available;
  - the excited-fraction profile against d;
  - X–A bonds per atom against d for D, E and D0, with the excess D − E and D0 − E at d ∈ [5, 15)σ, with [2, 8)σ also reported (descriptive) and a block-bootstrap CI;
  - the per-kind flux profiles.
- **Outputs:**
  - `result.json`;
  - `media/release_profile.png`;
  - `media/excited_fraction.png`;
  - `media/xa_excess.png`;
  - `pilot-diagnostics.json`.

## Pass / fail thresholds
- ℓ_S = 4.7σ, from exp-010b's `thresholds`, unchanged.
- G1 at 99%, two-sided.
- Source detected: z ≥ 3. An undetected source counts as row 3, with ℓ = 0.
- CI: 95% percentile.

## Looked at before preregistration (disclosure)
- The engine port's validation runs: dead universe; flip decay of about 0.0166–0.0176/τ at G_x = 8, against 0.01677 predicted; oracle agreement. These were at G_x = 8; nothing has been run at G_x = 10.
- **Smoke run** of this chemistry (D seed 1, 20 τ from the start at G_x = 10; `runs/exp-012b-smoke/smoke.json`). It was a pipeline check, seen before this README was committed. No profile, ℓ or source was computed.
  - Coupled Forms in the early transient: 52% X–A, 27% X–X, 21% X–C. Uncatalysed X–X and X–C coupled Forms are downhill (B = 4 < E* = 5) and count as use. H prices them exactly through `xpair`.
  - The X MSD over the 50 τ motion-only continuation gave D_X ≈ 0.65–0.68 σ²/τ, below the 0.8–1 assumed above. With τ_eff ≈ 70 τ, the predicted ℓ is ≈ 6.8σ, still row 2. The hypothesis text above is left as written.
- No vented run of this chemistry, or of any law-on chemistry at N = 10⁴, has been made.

## Implementation notes (fixed before running)
- **Start state.** "Random non-overlapping placement" is the oracle's own `world.initial_state` (INIT stream). At N = 10⁴ = 100² this is a fully occupied jittered square lattice with a random type assignment (minimum distance 1.27σ). It melts within a few τ, well inside the 400 τ burn-in.
- **D_X.** No state is saved 50 τ before the end of a run, so D_X comes from a 50 τ motion-only continuation of each D final state, after the window (`--no-reactions`, a snapshot every τ). It uses free X atoms only, with a linear fit of the MSD over lags 5–25 τ.
- **Regions.**
  - "In the vent": r ≤ 0.8·R_v = 6.4σ, where T = T_v exactly (§7.1).
  - Bulk (d > 15σ): the 0.4σ bins from r = 24.8σ outward.
  - Use bands: bins whose centre d lies in [5, 15)σ or [2, 8)σ.
- **Baseline.** h_E is pooled over the 4 E seeds (one chemistry).
- **Exact observable.** The engine records the coupled-move type pair per bin (`xpair`) and the excited-atom count in the radial profile (`exc`), both observation only. H and the excited atom-time are therefore exact, not inferred.

## Deviations (added after running; never edit the sections above)

- **D1 (2026-12-20 03:45). Row 3 → sub-case 3a. The single allowed re-analysis is defined here, before it is computed.**
  - **Preregistered result:**
    - ℓ = 0.65σ [0.59, 0.72], with G1 passing and source z = 38. That is row 3.
    - Diagnostics: τ_eff = 101 τ [93, 109], D_X = 0.65 σ²/τ, so √(D_X·τ_eff) = 8.1σ ≥ ℓ_S. **That is 3a:** the carriers live and move far enough, but the flux reach is short.
  - **Observed before defining the re-analysis:**
    - The excited fraction of X decays from about 0.085 at the vent edge to its T₀ value over about 25σ (`media/excited_fraction.png`). Carriers clearly travel.
    - But the bond-energy term dominates H: inside the vent, form/break densities are about 34 against about 2.7 for flips. Bond relaxation happens within about 2σ of the edge, so the single-ℓ K0 fit to the sum measures the bond component.
    - This is model misspecification for a two-channel chemistry, the "pipeline suspect" case of 3a.
  - **Re-analysis (once; no law change):** the identical pipeline (source, K0 fit on d ∈ [0, 29.6)σ, (seed, 100 τ) bootstrap with seed 12021, G1 on E), applied to two components that sum to H:
    - **H_x** = Σ_t E*_t·(net excitation change)_t. This is the carrier energy: flips plus the E* part of coupled moves.
    - **H_b** = H − H_x. This is the bond energy, including the B part of coupled moves.
  - **Also computed:**
    - P_far, the fraction of the total source S released at d ≥ ℓ_S, with a CI. This is the decision-relevant "how much power arrives where it matters".
    - The e-folding length of the excess excited fraction (D − E) over d ∈ [2, 25)σ.
  - **How it will be read** (fixed now):
    - If ℓ_x,lo ≥ ℓ_S, **the carrier meets its reach requirement**, and the row-3 primary failure is attributed to the bond channel.
    - ADR-0022 then goes to an Ember review of acceptance, with P_far and the use result as stated limits. The review decides accept, accept-with-limits, or a further Track A experiment. There is no automatic acceptance.
    - If ℓ_x,hi < ℓ_S, row 3 stands as 3b/3c.

- **D2 (2026-12-20 04:15). Use flux.** This answers acceptance-review condition R3 from existing data (ADR-0020: reanalyse before rerunning). It is defined here before it is computed.
  - **Why the product excess can't show use:** the preregistered use statistic (standing X–A excess) is bounded by rate × product lifetime. An endergonic X–A bond next to C breaks over a barrier of 1, so its lifetime is about 1 τ. The predicted excess, about 4e-5 per atom, is below the CI width of about 1.6e-4. A null result is therefore uninformative about use.
  - **What use means instead:** a carrier paying E* into a bond. That is the *net* coupled Form flux, coupled Form − coupled Break. At equilibrium (E) it is zero by detailed balance; in D it is positive wherever carriers are in excess.
  - **Statistic U_far:** the net coupled X–A flux per X atom per τ, summed over bins with centre d ≥ ℓ_S = 4.7σ, D minus E.
    - From `xpair` per (seed, 100 τ) unit, with the bootstrap of D1 (seed 12021).
    - Also reported: the same quantity for all pairs, and its profile against d.
  - **Reading:**
    - Use is **detected at distance** if the 95% CI of U_far excludes 0 on the positive side.
    - Otherwise use is not detected. The limit "reach without detectable use" then stands, and exp-012c must design for it.
  - Expected, from the measured k_coupled ≈ 0.0077/τ per excited X and an excess excited fraction of about 0.005–0.02 at d ≥ 4.7σ: U_far ≈ 4e-5–1.5e-4 per X atom per τ, over about 2×10⁶ X-atom·τ per seed.

## Result
(2026-12-20. Analysis commits: 38af0c7 (preregistered), caa6d96 (D1), this commit (D2).)

- **Preregistered decision: row 3, sub-case 3a.**
  - Total nominal-energy reach is ℓ = 0.65σ [0.59, 0.72].
  - Source S = 8.17 kT/τ, z = 38. G1 passes (E uptake z 0.82, near-release z 0.62).
  - Carriers live τ_eff = 101 τ [93, 109] in the bulk, against a prediction of 70 τ. Loss is 22% flip and 78% coupled. D_X = 0.65 σ²/τ, so √(D·τ) = 8.1σ.
- **D1 (component split, defined before it was computed):**

  | component | share of S | z | ℓ (σ) | 95% CI | G1 |
  |---|---|---|---|---|---|
  | H_x (excitation) | 0.22 | 14.8 | **7.10** | [6.42, 7.84] | pass |
  | H_b (bonds) | 0.78 | 36.0 | 0.61 | [0.55, 0.66] | pass |

  - The excess excited fraction e-folds over 7.42σ [6.58, 8.16]; per seed 8.1, 7.0, 6.8, 7.4.
  - P_far, the share of vent energy released beyond 4.7σ, is 0.15 [0.09, 0.22]. Of that, 0.143 is from the carrier channel.
  - **Reading (per D1):** the carrier meets its reach requirement. The row-3 failure of the total comes from the bond channel. This went to the Ember acceptance review, which gave **accept with limits** (docs/reviews/2026-12-20-adr-0022-acceptance.md).
- **D2 (use flux, defined before it was computed):**
  - Net coupled X–A Form − Break beyond 4.7σ, D − E: **U_far = 4.41e-5 per X atom per τ [3.56e-5, 5.34e-5]**.
  - The null twin gives 5.8e-7 [−3.6e-6, 4.9e-6], consistent with 0 as detailed balance requires.
  - Per seed: 5.0, 4.4, 3.7 and 4.5 e-5.
  - Over all pairs: 4.82e-5 [3.83e-5, 5.85e-5]; X–A is 92% of it.
  - Counts: D Form/Break 784/394, E 428/423.
  - The profile falls from about 6e-4 at the vent edge to about 1e-4 at 10σ, and is near 0 beyond about 20σ (`media/use_flux.png`).
  - It sits at the low end of the pre-stated expectation (4e-5 to 1.5e-4).
  - **Reading (per D2): use is detected at distance.** Carriers pay for endergonic bonds beyond ℓ_S at a rate about 2× the reverse.
- **What this does and does not show:**
  - The law delivers vent energy beyond 4.7σ, and that energy drives a specific catalysed reaction there.
  - The product is not *stored*: it breaks back within about 1 τ, so no standing excess is detectable (xa_excess, null).
  - Whether drawn (Track B) chemistries turn this drive into persistent structure is exp-012c's question.
- **Prediction scorecard:**
  - Preregistered: ℓ ≈ 7.5–8.4σ, row 2. Wrong for the total (two-channel misspecification); about right for the carrier channel (7.1σ).
  - τ_eff predicted 70 τ, measured 101 τ.

