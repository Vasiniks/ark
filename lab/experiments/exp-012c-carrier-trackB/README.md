# exp-012c: Track B on spec v0.3 — does the carrier reach, and does distant drive organise the bulk?

- Date: 2026-12-20 · Status: **done — row 5, drive without organisation at 5000 τ** (preregistered in e0b63ea; result below)
- Spec: v0.3 (ADR-0022 + A1, G_x = 10). Track B: drawn chemistries, with E*_t drawn from U[3, 7] (§3.6). Nothing is tuned.
- Builds on:
  - exp-010b (v0.2.3 reach ℓ = 0.81σ; long runs c1109 and c1015 to 5000 τ; long-run modifier D2 → Track B checks run ≥ 5000 τ);
  - exp-012b (Track A: carrier channel ℓ_x = 7.1σ, use at distance detected, no storage; acceptance review R4 → the H_x/H_b split and P_far are decision-relevant, with 200 τ blocks).

## Question
In drawn chemistries, with the excitation law on:
1. Does vent energy reach the bulk through carriers (ℓ_x ≥ ℓ_S = 4.7σ)? Is it used there?
2. Over ≥ 5000 τ, does the bulk far from the vents organise differently with the law on than with it off, both under the same drive?

## Decision informed
- Whether v0.3's distant drive turns into organisation in drawn chemistry. If it does: the condensate detector (STRATEGY item 5), vent geometry (exp-011a), and an organisation study (exp-013).
- Or whether "use without storage" is the binding limit. Then the next step is a design question about storage of used energy (new ADR thinking), not more runs of this law.
- Also: whether exp-012b's Track A reach carries over to Track B. If not, why not: E* range, coupled loss through drawn catalysts, or carriers bound in slow clusters.

## Outcome → action
Rows are applied in order; the first that matches decides.

| Row | Condition | Action |
|---|---|---|
| 1 | **G1 fails.** In the pilot chemistries the E arm (uniform T) shows a net excitation flux or use flux inconsistent with 0, using exp-012b's G1 rule. Or the v0.3 run at p_x = 0 is not bit-identical to v0.2.3. | Stop and debug. Nothing below is interpreted. |
| 2 | **No carrier source.** S_x z < 2 in both pilot chemistries. | Record the finding: drawn E* in [3, 7] does not load carriers at T_v = 3. Skip the main set. Diagnose from the pilot (excited fractions, τ_eff, loss split). Next step: an ADR question on the E* range. That range is a law constant, and changing it needs a new ADR; it is not tuned here. |
| 3 | **Reach fails.** The weighted median of ℓ_x over chemistries with a detected source has CI_hi < ℓ_S. | Track A's reach does not transfer. Diagnose (D of bound carriers, coupled loss). STRATEGY rethink; condensate detector not built. |
| 4 | **Reach ambiguous.** The CI straddles ℓ_S. | Run the extension chemistries (the exp-010b extension list, first 4), D only, same length. Re-decide once. If still ambiguous, treat as row 3 for queue purposes. |
| 5 | **Reach holds, no organisation effect.** CI_lo ≥ ℓ_S, but no chemistry passes the organisation test (below). | **"Drive without organisation at 5000 τ."** The condensate detector is not built. exp-011a stays queued. STRATEGY gets a storage design question (how used energy could persist under symmetric catalysis), with an Ember review before any ADR. |
| 6 | **Reach holds and ≥ 1 chemistry shows an organisation effect.** | Preregister exp-013: what organises, where, and is it a condensate? Build the condensate detector. Unpark exp-011a. |

**Organisation statistics (O1–O3) are always computed and reported, whatever the row** (review R2). The decision is still the first matching row. If organisation effects appear but reach fails (rows 3 or 4 with an effect), the effect is reported descriptively. It is not attributed to distant drive, because it may come from the vent zone.

## Hypothesis
These are my predictions, recorded to be checked.
- **Carrier source.** The vent equilibrium excited fraction at T_v = 3 is e^{−E*/3}/(1 + e^{−E*/3}): 0.27 at E* = 3 and 0.09 at E* = 7. In the bulk at T = 1 it is 0.05 to 0.001. So S_x is detected in both pilot chemistries.
- **Lifetime.** Flips are uncatalysed: τ_flip ≈ 440 τ at T = 1 (exp-012b measured 441). Drawn λ values are mostly far below κ₀ (cos⁸ alignment), so coupled loss is weaker than in Track A, and τ_eff ≈ 150–400 τ.
- **Diffusion.** Carriers are atoms. In cluster chemistries most atoms are bound in slow clusters, so D_eff ≈ 0.1–0.4 σ²/τ; in gas chemistries D ≈ 0.6–0.9.
- **Reach.** ℓ_x ≈ √(D·τ) ≈ 5–15σ. Predicted median ≈ 8σ, so reach holds.
- **Use.** Net coupled flux beyond ℓ_S is positive in most chemistries, but small: 1e-5 to 1e-4 per atom per τ.
- **Organisation.** The used product breaks back quickly unless its bond is exergonic, and exergonic bonds would form without the carrier anyway. So my prediction is **row 5**: drive without organisation at 5000 τ. I'd put about 30% on row 6, from the slow chemistries where the bond state relaxes over hundreds of τ.

## Setup
**Reuse first.**
- Starting states are exp-003's 700 τ final states, the same ones exp-010b used. The exp-003 run directories are only read.
- The law-off driven arm is v0.2.3, which is bit-identical to v0.3 at p_x = 0 (§6.8). For the two pilot chemistries it **already exists**: `runs/exp-010b-long-c{1109,1015}-D`, 4300 τ past the start, run seed 1, Philox counters continued from step 700,000.

**Physics.** As exp-003 and exp-010b:
- N = 10,000, L = 158.11σ, density 0.4, Δt = 0.001, k_att = 100/τ;
- 4 vents with R_v = 8 at the quarter points;
- T_v = 3 (driven) or T_v = 1 (twin).

**v0.3 additions.** Law on: p_x = k_att·Δt, G_x = 10, E*_t from the chemistry seed's CHEM group 4. Initial state: all atoms ground (e = 0).
- The excitation channel has its own Philox purposes (11–15).
- **Common random numbers:** the run seed is 1 and counters continue from step 700,000, exactly as in exp-010b. So the v0.3 run and its law-off twin share every motion and reaction random number. They differ only through the law's effect on the state. This sharpens the law-on/law-off contrast.

**Arms** per chemistry s:

| Arm | Law | T_v | Start state | Run id | Role |
|---|---|---|---|---|---|
| **D** | on | 3 | exp-003-c<s>-D final | exp-012c-c<s>-D | the test |
| **D0** | off (v0.2.3) | 3 | the same | exp-012c-c<s>-D0, or **reuse exp-010b-long-c<s>-D** for 1109 and 1015 | organisation contrast |
| **E** | on | 1 | exp-003-c<s>-E final | exp-012c-c<s>-E | G1 null twin, **pilot chemistries only** |

- E runs only for the pilot chemistries. At uniform T the expected net excitation flux and use flux are exactly 0 by detailed balance and translation invariance; exp-012b measured h_E(H_x) = 0 exactly and U_E ≈ 0. For main chemistries, D-arm statistics take h_E = 0 for the H_x fit and U_E = 0 for the use flux. These are exact zeros, not a borrowed mean. **This holds only if pilot G1 passes**; if G1 fails, that is row 1, and E arms would be needed for every chemistry (review R5).

**Length.** Every run is 4300 τ past the 700 τ start (total age 5000 τ), meeting the exp-010b D2 long-run modifier.
- Reach and use use the window **[1000, 4300] τ**, discarding 1000 τ for carrier loading. That is ≥ 2.5 τ_eff even at the predicted upper bound of 400 τ (review R3).
- Organisation uses the late window [2300, 4300] τ.

**Chemistries.**
- **Pilot:** 1109 (gas) and 1015 (clusters). These are exp-010b's long chemistries, chosen by exp-003's own ranking of driven organisation; their D0 already exists.
- **Main:** six more from the exp-010b main set, fixed now. The aim is **two per stratum**, counting the pilots (review R1).
  - Strata: 1109 is gas and 1015 is clusters-T2, checked with `exp010b.strata_of` (1015's Break ratio is 1.075; the T3 cut is 1.098).
  - The six, in this order: gas 1111; T1 1024 and 1042; T2 1044; T3 1088 and 1062. That is **1111, 1024, 1044, 1088, 1062, 1042**.
  - Final set: gas {1109, 1111}, T1 {1024, 1042}, T2 {1015, 1044}, T3 {1088, 1062}.
- **Weights:** as in exp-010b, (stratum size / 120) / (number drawn from the stratum). Stratum sizes are gas 12 and T1/T2/T3 36 each. So each gas chemistry weighs 0.05 and each cluster chemistry 0.15, summing to 1.
- **Extension** (row 4 only): exp-010b extension 1091, 1077, 1107, 1030. D only.

**Observation** (observation only, law 6). The same engine flags as exp-012b:
- event histogram with xpair, 0.4σ bins, 141 bins, every 25 τ;
- profile with `exc` and per-type atoms and bonds, every τ;
- metrics every τ;
- **snapshots every 20 τ** in the late window [2300, 4300] τ (100 per run), for molecule sizes by distance.

## Compute budget
- **Throughput:** exp-012b, law on, ran at about 5500 steps/s in aggregate with 4 jobs. Track B cluster chemistries may be slower, so I assume 4000 steps/s law on and 5000 law off.

| Part | Runs × steps | GPU wall (4 jobs) |
|---|---|---|
| Pilot: 1109, 1015 × (D, E, D0 rerun) | 6 × 4.3 M | ≈ 1.8 h |
| Main: 6 × D | 6 × 4.3 M | ≈ 1.8 h |
| Main: 6 × D0 (all new; only the two pilot chemistries reuse exp-010b-long D as D0) | 6 × 4.3 M | ≈ 1.4 h |
| **Total planned** | 77.4 M | **≈ 4.7 h** (measured throughput) |
| Extension (row 4 only) | 4 × 4.3 M | +72 min |

- **Over 4 h, reason:**
  - The 5000 τ length is preregistered (exp-010b D2).
  - Eight chemistries is the smallest set that gives a weighted median with a usable CI across the outcome classes.
  - D0 is needed because the decision question is about the law's effect, not the drive's.
  - Savings already taken: E only on the pilots, and existing D0 runs reused.
- **The pilot gates the main set:** row 2 skips 3.2 h.
- Disk: about 30 MB per run (histogram) plus about 40 MB of snapshots per run, about 1.2 GB in total, in `runs/` (git-ignored).

## Pilot and stopping rule
**Preconditions** (before the README is committed):
- `cargo test --release`: all GPU tests pass.
- Runner selftest passes.
- Smoke: a 20 τ v0.3 run at p_x = 0 from exp-003-c1015-D hashes identically to a v0.2.3 run of the same length.

**Pilot.** `run --set pilot`: 1109 and 1015, D and E, full length. Then `analyze --pilot` writes `pilot-diagnostics.json` with only:
- S_x and its z per chemistry (D, with h_E from E);
- τ_eff and the loss split;
- the excited fraction in the core and in the bulk;
- steps/s;
- G1 for H_x and for the use flux.

No ℓ_x, λ_x, P_far, D-arm U_far or organisation statistic is computed until `pilot-diagnostics.json` is committed (review R3).

**Stopping rule** (applied before the main set):
- G1 fails → row 1.
- S_x z < 2 in both → row 2; the main set does not run.
- Otherwise run the main set unchanged. There is no window change: the length is already fixed by the modifier.
- If measured throughput puts the main set above 5 h, the main set drops 1042 and then 1062, from the end of the list. This is written in Deviations first. T1 and then T3 fall to one chemistry each, and the weights are recomputed by the same formula (review R7).

## Measurements
All constants are fixed in the runner ("preregistered constants"). The pipeline is exp-012b's, extended to all types.
- **Components.**
  - H_x = Σ_t E*_t·Δe: flips plus the E* part of coupled moves, over all types.
  - H_b = H − H_x.
  - Released energy is binned by distance d = r − r_e to the nearest vent edge, with r_e = 9.6σ.
- **Reach ℓ_x** per chemistry: K0 fit to the H_x release profile over d ∈ [0, 29.6)σ, with D's window [1000, 4300] τ and h_E subtracted (pilot: measured from E; main: exactly 0, conditional on pilot G1).
  - **Source detected:** S_x z ≥ 3. Chemistries without a detected source are listed and excluded from the median (as in exp-010b).
  - **CI per chemistry:** bootstrap over 200 τ blocks, 10,000 replicates, numpy PCG64(12023). The seed is new on purpose; exp-012b used 12021.
- **Pooled reach:** the weighted median of ℓ_x over chemistries with a detected source.
  - Its CI comes from a two-level bootstrap with **unstratified** chemistry resampling (resample chemistries with replacement, keeping their weights; then blocks within each chemistry), as in exp-010b. With 2 chemistries per stratum, stratified resampling gives intervals that are too narrow (review R6).
- **Excess-excited e-folding λ_x** (descriptive cross-check): the D-arm excited fraction minus its T = 1 equilibrium value e^{−E*}/(1 + e^{−E*}), per type, over d ∈ [2, 25)σ.
- **P_far:** the share of total S released at d ≥ ℓ_S, overall and for the H_x part. Decision-relevant (acceptance review R4): it is reported with every row and quoted in the result headline.
- **Use U_far:** net coupled Form − Break per atom per τ, all pairs, summed over bins with d ≥ ℓ_S, minus U_E (pilot) or 0 (main). Per chemistry and pooled, with the same bootstrap.
- **Organisation** (D vs D0; late window [2300, 4300] τ; far zone d ≥ ℓ_S):
  - **Composition control** (review R4). Excitation can shift which types sit far from the vents, for example through changed cluster mobility. That shift would change far-zone bond counts without any change in organisation. So O1 and O3 are **composition-standardised**: each is computed per type in D, then reweighted by D0's far-zone type fractions. Formally, X_std(D) = Σ_t f_t(D0)·X_t(D), compared with X(D0) = Σ_t f_t(D0)·X_t(D0). The raw (unstandardised) values and the far-zone type fractions in D and D0 are reported alongside.
  - **O1, bonds per atom far** (composition-standardised): from the per-type profile, every τ.
  - **O2, bond-weighted mean molecule size far:** from snapshots **every 20 τ** in the late window (100 snapshots). Molecules are bond-graph components; a molecule is counted when its centroid (torus-unwrapped) is at d ≥ ℓ_S.
  - **O3, far-zone stored bond energy** Σ B per atom (composition-standardised, per type): from the profile.
  - **Effect:** Δ = (X_D − X_D0)/|X_D0|. The SE comes from paired 200 τ blocks: block i of D is paired with block i of D0, giving 10 blocks in the late window. For O2, each block averages its 10 snapshots (review R4).
  - **Few blocks.** With 10 paired blocks, the statistic is the mean paired difference over its standard error, referred to t(9) and converted to an equivalent two-sided z. A normal bootstrap is not used. The late window is [2300, 4300] τ, total age 3000–5000 τ; it was lengthened from 1000 τ in the draft so that 10 blocks are available.
  - **A chemistry shows an organisation effect** if any of O1, O2 or O3 has |Δ| ≥ 0.05 (the practical floor, per TEMPLATE) **and** |z| ≥ 3.5. The z threshold is Bonferroni over 8 chemistries × 3 metrics at a family-wise α of about 0.01.
  - Also reported, descriptively: the same contrast in the near zone d ∈ [0, ℓ_S) and inside the vents; the time course of Δ (O1 in 500 τ blocks); and the v0.2.3 D−E contrast for 1109 and 1015 from exp-010b.

## Pass / fail thresholds
- The rows above, with ℓ_S = 4.7σ (exp-010a: 25% coverage).
- G1 uses exp-012b's rule: the E-arm uptake and near-release z, each 99% CI including 0, and |relative| < 0.1.
- An organisation effect needs |Δ| ≥ 0.05 and |z| ≥ 3.5 in at least one of O1–O3.

## Implementation notes (pre-run; written before any pilot data)
**Runner:** `engine/tools/exp012c.py`. selftest 25/25. Smoke: the p_x = 0 run is bit-identical to v0.2.3, and the law-on run closes H_x + H_b = H with ledger error 0.

**Measured throughput.** 4 concurrent law-on D runs: 1001–1736 steps/s each, 4590 in aggregate. Pilot ≈ 1.8 h, main ≈ 3.1 h, total ≈ 4.7 h. The > 4 h reasons stand as stated in Compute budget. No drop is needed.

**D0 for the pilot chemistries is rerun.** The exp-010b long runs have no snapshots, so O2 can't be computed from them. `exp-012c-c{1109,1015}-D0` are rerun with this experiment's flags. Their final states must hash identically to exp-010b-long, which checks determinism for free.

**Resolved ambiguities:**
1. The reach window is 3300 τ. That makes 17 bootstrap units of 200 τ, the last one 100 τ.
2. Chemistries without a detected source are excluded from the median, as written here. exp-010b set ℓ = 0 instead; this README's rule governs.
3. If no chemistry has a detected source, the result is row 3.
4. The extension list is 1091, 1077, 1107, 1030.
5. G1 needs both conditions: |z| ≤ 2.576 and |relative| < 0.1.
   - For the H_x uptake, "relative" is relative to S_x.
   - For the use flux, it is relative to the D arm's gross far-zone coupled-Form rate per atom. That is a scale, not the D-arm U_far, which stays barred in the pilot.
6. For the main chemistries, h_E for total H (which enters S and P_far) is 0, like H_x. S and P_far are descriptive only.
7. O2, the bond-weighted mean molecule size, is Σ b·n / Σ b over far molecules (b bonds, n atoms). The atom-weighted size is also reported.
8. Composition weights are D0's far-zone type fractions over the whole late window. Per-type bonds per atom are deg/(2·atoms), so each bond is counted once.
9. The engine writes snapshots for the whole run. Everything outside the 100 late-window snapshots is pruned after the run. Peak disk is about 50 MB per run.
10. Pooled U_far and P_far are weighted means.

## Deviations (added after running; never edit the sections above)

- **D1 (2026-12-20 05:55). Pilot row 1: G1 fails on one of six sub-tests. Debug plan defined here, before anything is computed.**
  - **What failed:** 1109's E-arm vent H_x uptake: −0.0184 kT/τ, z = −2.59 (threshold 2.576), relative to S_x −0.0085 (floor 0.1).
  - **What passed:** the other five (1109 near release z −1.46, use flux z −2.12; 1015 z 1.15, 0.59, −0.81).
  - The smoke bit-identity holds. S_x z is 24 (1109) and 23 (1015).
  - Six tests at α = 0.01 have about a 6% chance of one false fail, but the rule says stop and debug, so the main set does not start.
  - **Debug steps:**
    - **(a) Code.** At T_v = 1, T(x) must be exactly 1 everywhere, so the E dynamics cannot depend on where the vents are. Test: a 20 τ run of 1109-E with the vent lattice translated hashes identically to the untranslated run.
    - **(b) Placebo.** Rerun 1109-E in full, with common random numbers, and with the vent lattice translated by (L/4, 0), (0, L/4) and (L/4, L/4).
      - The lattice has period L/2, so these three region sets are disjoint from the original and from each other (spacing L/4 = 39.5σ > 2 × 9.6σ).
      - If (a) holds, these are the same trajectory, only binned around other regions.
      - Compute the identical three G1 statistics per offset. That gives 9 placebo z-values.
    - **(c) Block sensitivity.** The original 1109 G1 z-values with 100 τ and 400 τ blocks.
  - **Reading** (fixed now):
    - **Bug:** (a) fails, or the original vent-uptake |z| exceeds 3× the placebo RMS z. → Engine debugging; no main set.
    - **Miscalibrated SE:** placebo RMS z > 1.6. → All exp-012c inference uses 400 τ blocks (CIs and z). G1 is re-evaluated once with them and decides.
    - **Chance:** otherwise, i.e. (a) holds, placebo RMS z ≤ 1.6, and the original is not an outlier. → G1 is treated as passed, and the main set runs after an Ember review of this deviation.

- **D1 outcome (2026-12-20 06:42): "chance".**
  - (a) holds: all four 4300 τ E runs (original plus three translated vent lattices) end in bit-identical states.
  - Placebo RMS z = 1.54 ≤ 1.6. The original |z| of 2.59 is below the outlier bound 3 × RMS = 4.63.
  - Block sensitivity rotates which sub-test fails (100 τ: none; 200 τ: vent uptake; 400 τ: use flux z −3.21).
  - Results: `debug-d1.json` (commit c7bc805).
- **D2 (2026-12-20 06:43). Ember review of D1: proceed with changes** (docs/reviews/2026-12-20-exp-012c-d1.md). Applied before any main-set data exists:
  - **R1. Block length.** All reach, P_far and use-flux inference uses **400 τ blocks**: 9 units over [1000, 4300] τ, the last one 100 τ. This applies to per-chemistry CIs, the pooled two-level bootstrap and the H_x G1.
    - The organisation statistics keep the preregistered 10 paired 200 τ blocks with t(9). Pairing D with D0, which share random numbers and the e = 0 start, cancels common drift.
    - **The use-flux G1 becomes descriptive.** Its placebo null is invalid: the far zone covers about 84% of the box under every vent offset, so the placebos are not independent. And all four 1109-E realisations show a common small negative U_E of −0.7 to −1.0e-6 per atom per τ. That fits residual loading from the all-ground start (τ_eff ≈ 226 τ in E).
    - **H_x G1 passes with 400 τ blocks** in both pilots: 1109 z −2.27 and −2.57; 1015 z 1.31 and 0.73.
  - **R2. No E arms for the main chemistries.** Taking U_E = 0 biases U_far *low*, by about 1e-6 per atom per τ (about 5% of the far-zone gross coupled-Form rate). So use detection is conservative. U_far is reported both as is and with the +1e-6 sensitivity shift; neither changes any row. The H_x bias is under 1% of S_x.
  - **R3.** Report the time course of the excited fraction, D and E, in 200 τ steps over the whole run, as evidence of how loading decays.

## Result
**Row 5: drive without organisation at 5000 τ.** Analysis: `exp012c.py analyze` at commit 440b922 → `result.json`, `media/`. 12/12 main runs finished with no failures, and every run closed its ledger with error 0.0. Ember review: accept row 5 as stated, with caveats (docs/reviews/2026-12-20-exp-012c-result.md). Its R1–R5 are applied below. Two of its numbers were corrected against result.json: the O1 Δ range, and the O2 power for 1015, 1024 and 1042.

**Gates.**
- G1 passes under D2: H_x with 400 τ blocks gives 1109 z −2.27 and −2.57, and 1015 z 1.31 and 0.73.
- p_x = 0 is bit-identical to v0.2.3.
- Both D0 reruns of the pilot chemistries hash identically to the exp-010b long runs.

**Carrier source.** Detected in 8/8 chemistries, with S_x z from 17 to 51.

**Reach** (400 τ units, D2 R1). The weighted median ℓ_x is **9.77σ, 95% CI [8.49, 11.01]**. CI_lo is above ℓ_S = 4.7σ, so reach holds.

| chem | stratum | S_x z | ℓ_x (σ) [95% CI] | P_far(H_x) [95% CI] | U_far (per atom per τ) [95% CI] |
|---|---|---|---|---|---|
| 1109 | gas | 33.7 | 9.77 [8.49, 10.79] | 0.277 [0.248, 0.309] | 1.38e-5 [1.27, 1.54]e-5 |
| 1111 | gas | 51.1 | 12.16 [10.79, 13.71] | 0.355 [0.305, 0.411] | 3.39e-5 [2.80, 3.93]e-5 |
| 1024 | T1 | 19.2 | 10.58 [9.39, 11.69] | 0.227 [0.210, 0.246] | 1.40e-5 [1.21, 1.60]e-5 |
| 1042 | T1 | 17.1 | 9.02 [8.16, 9.77] | 0.075 [0.059, 0.089] | 5.8e-6 [3.8, 7.5]e-6 |
| 1015 | T2 | 20.2 | 9.20 [8.16, 10.37] | 0.095 [0.078, 0.113] | 5.1e-6 [3.2, 7.0]e-6 |
| 1044 | T2 | 28.3 | 11.92 [10.37, 13.71] | 0.159 [0.145, 0.173] | 1.03e-5 [0.92, 1.13]e-5 |
| 1088 | T3 | 37.9 | 9.96 [9.20, 10.79] | 0.094 [0.085, 0.102] | 8.1e-6 [7.0, 9.1]e-6 |
| 1062 | T3 | 23.2 | 8.16 [7.24, 9.20] | 0.069 [0.062, 0.076] | 7.6e-6 [6.5, 8.7]e-6 |

- **Pooled P_far:** H_x 0.139 [0.095, 0.199]; total H 0.182 [0.127, 0.250].
- **Pooled U_far:** 1.00e-5 [0.71, 1.44]e-5 per atom per τ. It is positive in every chemistry. With the +1e-6 sensitivity shift (D2 R2) it is 1.08e-5 [0.79, 1.52]e-5, and the row does not change.
- **Comparison with Track A** (descriptive only; not pooled, per R4): ℓ_x is longer than exp-012b's Track A 7.1σ [6.4, 7.8], which fits weaker coupled loss when drawn λ ≪ κ₀. P_far(H_x) is similar (0.14 here vs 0.15).
- **Excited fraction** (`media/excited_timecourse.png`, D2 R3):
  - D arms load within about 400 τ and then stay flat. Bulk excited fractions run from about 0.005 (1109) to 0.04 (1111).
  - The pilot E arms settle around 0.002–0.003. That is the residual from the all-ground start, and it accounts for the small negative U_E.

**Organisation: 0/8 chemistries show an effect** (`media/organisation.png`). Far zone, late window [2300, 4300] τ, 10 paired 200 τ blocks, t(9):

| metric | Δ range over chemistries | z range | Δ detectable at \|z\| = 3.5 |
|---|---|---|---|
| O1 bonds/atom (std.) | −0.0054 … +0.0015 | −2.46 … +0.55 | 0.001–0.014 |
| O2 bond-weighted size | −0.034 … +0.017 | −1.74 … +0.68 | 0.005–0.13 |
| O3 ΣB/atom (std.) | −0.0013 … +0.0018 | −0.69 … +1.98 | 0.002–0.017 |

- **O1 and O3 are well powered.** The design could have detected effects 3–30× smaller than the 0.05 floor, and the observed effects are at most about 0.5%. Signs are mixed (O1: 4 positive, 4 negative), with no trend by stratum. The O1 time course in 500 τ blocks shows no growth. Every block in every chemistry is within ±1.3%. 1111 sits slightly negative throughout, at about −0.5%.
- **O2 is underpowered for some chemistries:** 1042 (0.13; a giant cluster dominates, with mean size about 130), 1024 (0.06) and 1015 (0.07). For those three, the null on O2 is weak.
- **Vent and near zones** (descriptive, not counted, per the preregistration):
  - 1015, vent zone: O3 +7.2% (z 4.0) and O1 −5.4% (z −3.1), i.e. fewer, more energetic bonds at the vents. In the near zone O1 is −2.4% (z −3.3).
  - This is vent-zone chemistry under the law. It is not distant drive.
- **v0.2.3 D−E controls** for 1109 and 1015 (exp-010b data) are also null (1109 O1 z 2.4).

**Scorecard against the hypothesis.**

| Prediction | Result |
|---|---|
| Carrier source detected | ✓ |
| Reach ≈ 8σ median, holds | ✓ 9.8σ, a little longer than predicted |
| U_far positive, 1e-5 to 1e-4 | ✓ at the low end, 5e-6 to 3.4e-5 |
| Row 5 (70%) | ✓ |

**Caveats** (R3).
- D and D0 share all random numbers (run seed 1, counters from step 700,000). That sharpens the contrast, and the paired SEs are the right ones.
- U_E = 0 is assumed for the main chemistries, which biases U_far low by about 1e-6 (conservative).
- Reach, P_far and U_far use 400 τ blocks (D2 R1).
- There are only 8 chemistries, so the coverage of the two-level bootstrap is approximate.
- **Scope of the claim:** far zone d ≥ 4.7σ, total age 3000–5000 τ, 4 vents with R_v = 8 and T_v = 3, G_x = 10, E* in [3, 7]. It is not "no organisation ever".

**Interpretation.** Under v0.3, vent energy reaches the bulk about 10σ out and is used there. That use leaves no persistent structure at the 1% level. This matches ADR-0022's limit "use without storage": with symmetric catalysis, a carrier-driven Form is undone at the same catalysed rate as it was made. So the binding constraint is persistence, not delivery.

**Action (row 5).**
- The condensate detector is not built.
- exp-011a stays queued.
- STRATEGY gets a storage design question: how could used energy persist without breaking detailed balance? It gets an Ember review before any ADR.
