# exp-018: Does density raise the stored stock, or bring organisation?

- **Preregistered:** 2026-12-21 (commit before running).
- **Spec:** v0.6. Density is changed as a world condition; no law and no other constant changes.
- **Track:** B.
- **Ember review:** docs/reviews/2026-12-21-exp-018.md, **agree with fixes** (F1–F7; applied or answered in amendment A1).

## Question
The three feedback chemistries that store hold only 18–56 far stored bonds per 10⁴ atoms, and nothing else organises (exp-017). Does making the world denser or thinner raise the stock, or make the far zone organise?

## Decision informed
The standard density for the organisation work, and whether the next lever is density or composition (STRATEGY).

## Why density
- The stored bond is made when an excited atom meets a free partner. In 1016 and 1043 the reverse of that same reaction causes about 80% of the losses. So changing its speed should not change the stock, but changing how often free partners meet should.
- Density is the plainest knob: it needs no new law and does not touch the drawn chemistry.
- **It may fail.** A denser world also forms more ordinary bonds, which uses up the partner's free valence (the partner is already 48–79% saturated).

## Outcome → action
Rows are applied in order; the first that matches decides.

| Row | Outcome | Action |
|---|---|---|
| 1 | A check fails (ledger, config, start-state protocol) | Stop and debug. |
| 2 | An organisation effect at density 0.2 or 0.8 in ≥ 1 chemistry, and it repeats on seed 2 | Study what forms there first. That density becomes the working condition. |
| 3 | No organisation, but the stock at 0.2 or 0.8 is ≥ 2× the 0.4 stock in ≥ 2 of 3 chemistries | Adopt that density for the organisation work (ADR), then test a larger world there. |
| 4 | Neither | Density is not the lever. Next: composition, by picking drawn chemistries whose storing partners are abundant and unsaturated. No law change. |

## Hypothesis
Row 4. The stock per far atom rises with density, but by less than 2×, because the partner saturates. It falls at 0.2.

## Setup
- **Chemistries:** 1007, 1016, 1043.
- **Densities:** 0.2 and 0.8 are new (L = 223.6 and 111.8 at N = 10⁴). 0.4 is reused from exp-015: F9 and F0, seeds 1 and 2.
- **Start states:** the exp-003 protocol at each new density: random start, v0.2.3, 4 vents (R = 8, T_v = 3) centred at L/4 and 3L/4, 700 τ, run seed 1. One start state per chemistry and density.
- **Arms:** F9 (G₁ = 9) and F0 (G₁ = 0), both with cap and light. 3000 τ, all else as exp-015.
- **Seed 2:** only if row 2 or row 3 would fire on seed 1, and only for the chemistries and density that fire it.

## Pilot and stopping rule
- **Pilot:** the 6 start-state runs, then a 25 τ smoke of F9 at each density for 1007.
- **Reported from the pilot:** speed, ledger closure, largest molecule, and the partner's saturation at each density.
- **Stop for a chemistry and density** if the largest molecule holds > 50% of the atoms (a gel). "Far stored bonds" and O2 then mean something else, so it is reported and not scored.

## Measurements
- **Stock S(ρ):** [F9 − F0] far stored-pair bonds per 10⁴ far atoms, 15 late blocks of 100 τ (1500–3000 τ), AR(1)-corrected SE. The far zone is d ≥ 4.7σ from the vent edge, as before.
- **Organisation:** O1, O2, O3 (exp-013 decision versions) as [F9 − F0] relative to F0 at the same density, and the patch ratio C of exp-017.
- **Budget:** births and losses of the stored pair by channel, S(100), partner saturation, density of free excited partners.

## Thresholds
- **Stock (row 3):** S(ρ)/S(0.4) ≥ 2, and the difference S(ρ) − S(0.4) has z ≥ 3.5 (independent runs, SEs added in quadrature), and at least 10 more bonds. On seed 2 the ratio must again be ≥ 2 against the seed-2 0.4 stock.
- **Organisation (row 2):** |Δ| ≥ 0.02 relative and |z| ≥ 3.8 for O1–O3; C ≥ 1.5 with CI lower bound > 1. The seed-2 repeat needs the same metric, the same sign and the same size floor; no z is required.
- The same organisation contrast is computed at 0.4 for reference. If it fires there too, it is not a density effect and does not count for row 2.

## Compute budget
- Start states: 6 × 700 τ, about 0.4 h.
- Main: 12 runs × 3000 τ. At 4 jobs that is 3 batches, about 2.5–3.5 h (0.8 will be slower, 0.2 faster; the pilot measures it).
- Seed 2 only if a row fires.

## Pre-run amendment A1 (prereg review; added before any run)
- **A1.1 Organisation contrast (F1).** Row 2 needs all of the following, for the same metric (O1, O2 or O3):
  - [F9 − F0] at the new density passes the size and z thresholds;
  - it differs from [F9 − F0] at 0.4 by ≥ 0.02 (both relative to their own F0). This replaces "if it fires at 0.4 it does not count".
  - Both arms carry the cap, so the cap's own effect on kinetics cancels within a density. What stays in the contrast is the lock.
- **A1.2 Used-up valence is not organisation (added by the lead).** A larger stock takes bonding slots from other pairs, so O1 and O3 without the storage pairs would fall even if nothing organises. For O1 and O3 the effect must therefore pass, with the same sign, **both without and with** the storage-capable pairs counted.
- **A1.3 Pilot reports (F3):** ledger closure at both densities, the largest number of atoms within 1σ of any atom, and the far-zone share of area and atoms. By geometry the area share is 96% at 0.2, 92% at 0.4 and 84% at 0.8.
  - Time step: the spec §4.4 bound at 9 neighbours is Δt < 0.0022, so Δt = 0.001 keeps a margin of 2 at density 0.8.
- **A1.4 Comparability (F4).** New runs have excitation, lock arm F and light on, as exp-015's F arms. Vents stay at L/4 and 3L/4 of the new L, with R = 8. Labels: exp-015's runs say v0.5-draft in the engine and v0.6-draft-FL in the export; new runs say v0.6. The laws are the same.
- **A1.5 Partner valence (F7).** The partner's free fraction (1 − saturation) is reported next to the stock at each density.
- **A1.6 Power (F6).** From exp-015, the block SE of the stock contrast is about 11 bonds in 1007 and 2–4 in 1016 and 1043. A doubling gives z of about 3 in 1007 and 5 or more in the others. So row 3 rests mainly on 1016 and 1043. The window is not extended.

## Pre-run amendment A2 (tool build; added before any start state or run at a new density)
- **A2.1 Which z decides the stock rule.** The difference of two stocks is read as a t with Welch's degrees of freedom and converted to z, as in every earlier experiment. The plain ratio is reported too.
- **A2.2 Far boundary.** All far measures, C included, use the project's far zone: 14.3σ from a vent centre (r_e = 9.6 plus 4.7). Its area share is 95% at 0.2, 90% at 0.4 and 79% at 0.8. A1.3's 96 / 92 / 84% were for 12.7σ and are wrong for this zone.
- **A2.3 Correction to A1.6 (power).** The SE of S(0.4) is 3.7, 0.7 and 1.2 bonds per 10⁴ far atoms in 1007, 1016 and 1043, with S(0.4) = 47.2, 19.1 and 33.7 (seed 1). A1.6 divided the effect by z and so quoted about 11 for 1007; z there is small because only about 5 of the 15 blocks are independent. The conclusion stands: 1007 is the weak one, and row 3 rests mainly on 1016 and 1043.
- **A2.4 Tool readings** (D1–D11 in engine/tools/exp018.py). The ones that matter:
  - row 3's two chemistries must pass at the same density;
  - a gel is not run and counts as "no effect";
  - the ledger check stays at 2e-11 kT.
- **A2.5 Checks before running.** Selftest 43/43 (exp013–016 also pass). At density 0.4 the start-state path reproduces exp-003's 1007 state byte for byte, both at t = 0 and after 700 τ. The engine's v0.6 label change leaves the dynamics byte-identical (f2b0a60).

## Deviations (added after running; never edit the sections above)

### Rule change while main was running, before any analysis (2026-12-21)
- **Patches must come from the lock.** For row 2, C counts only if F9's CI lower bound also lies above F0's CI upper bound at the same density. If F0 has too few bonds for a C, it does not decide.
  - "Too few" includes C = 0 in F0, meaning that none of its stored bonds were neighbours. A high C in F9 is then reported as "gathers, cause unresolved" and does not decide.
  - Reason: building exp-019 showed that 1034's stored pairs gather just as much without the lock (C 1.65) as with it (1.60). The rule as preregistered could fire without any storage.
  - No exp-018 main result had been computed or looked at when this was written. The change can only make row 2 harder to reach.

### Pilot record (start states 16:50–17:06 at b964247; smoke 17:19 at fe1e2e2)
- **Start states:** 6/6, no protocol errors, all ledgers close. No gel: the largest molecule is 135 atoms of 10⁴.
- **Smoke (1007 F9, 25 τ, at 0.2 and 0.8):** pass. Closure ≤ 3.6e-12 kT, deterministic, configs as planned. At most 6 atoms lie within 1σ of any atom at either density.
- **Main** was launched at 17:19 (12 runs, git fe1e2e2).
  - The owner paused it at 17:59 with 0 of 12 runs finished. The four partial runs were lost and discarded unread. All 12 were restarted at 20:36 (git b921101, engine source unchanged).
- **Free partners.** The partner type's free fraction falls almost as fast as density rises:

  | Chem (partner) | Free fraction at 0.2 / 0.4 / 0.8 | Free fraction × density | Change 0.4 → 0.8 |
  |---|---|---|---|
  | 1007 (type 1) | 0.36 / 0.21 / 0.11 | 0.071 / 0.082 / 0.086 | ×1.04 |
  | 1016 (type 0) | 0.66 / 0.52 / 0.34 | 0.131 / 0.206 / 0.270 | ×1.31 |
  | 1043 (type 0) | 0.30 / 0.20 / 0.09 | 0.060 / 0.080 / 0.068 | ×0.85 |

- **Prediction added 17:20, after the pilot and before any main result:** if meeting a free partner is what limits the stock, S(0.8)/S(0.4) should be about 1.0, 1.3 and 0.9 in 1007, 1016 and 1043. That gives row 4 for the stock. A clearly larger ratio would mean something else limits it.

## Result

### Seed 1 (2026-12-21 23:31; result.json; row still open)
All 12 runs finished and all checks pass. Stock S in far stored bonds per 10⁴ far atoms:

| Chem | S at 0.2 | S at 0.4 | S at 0.8 | 0.8 / 0.4 | Predicted 0.8 / 0.4 |
|---|---|---|---|---|---|
| 1007 | 53.7 ± 2.8 | 47.2 ± 3.7 | 26.6 ± 5.8 | 0.56 | 1.0 |
| 1016 | 15.8 ± 0.9 | 19.1 ± 0.7 | 14.6 ± 1.1 | 0.77 | 1.3 |
| 1043 | 27.0 ± 1.7 | 33.7 ± 1.2 | 39.9 ± 2.9 | 1.18 | 0.9 |

- **Row 3 is out:** no density comes near 2× (largest ratio 1.18).
- **The free-partner prediction failed.** It was right that density would not double the stock, but wrong on each ratio, and in 1043 on the direction. Free partners in the start state do not explain how the stock changes with density. This weakens the reason for exp-019's choice of chemistries, not its test.
- **Row 2 is open.** One contrast fires: O2 in 1007 at density 0.2, −12.0% (z −4.3), so the lock makes molecules *smaller*. The same sign is present at 0.4 (−8.4%, z −2.2). Seed 2 of 1007 at 0.2 runs after exp-019 main, as the rule requires.
  - Before the repeat: smaller molecules can follow from stored bonds using up valence. exp-019 A1.3 guards against that; this preregistration does not. If it repeats, that has to be checked before it is called organisation.
- 1016 at 0.2 has C = 1.94 [1.00, 3.01]. It passed the original patch rule but not the rule set before analysis (F9 must exceed F0), so it does not decide.

### A3 Swap null (2026-12-22 02:12; after seed 1 was seen, before any seed-2 result was read)
The rows, thresholds and seed-2 rules above stand and are reported as written. Added reading: in 1007 at density 0.2 the smaller molecules come with fewer ordinary bonds, and random swapping alone gives −8.4% of the −12.0%. So a row-2 effect is called organisation only if it is more than a change in the number of bonds of each type. O1 and O3 are such counts and never suffice alone. O2 must differ from F0 snapshots that were given F9's bond counts at random (`swap_null.py` in exp-019), by ≥ 2% with |z| ≥ 3.8 on seed 1 and ≥ 2% with the same sign on seed 2, in both versions. C is unchanged. Rule, review and seed-1 numbers: docs/reviews/2026-12-22-swap-null.md. **On seed 1 no effect passes it.**

### Result (2026-12-22 02:40; seed 2 of 1007 at density 0.2, all checks pass)
**Row 2 as preregistered; not organisation beyond composition (A3).**
- **Preregistered rule:** O2 in 1007 at density 0.2 is −12.0% (z −4.3) on seed 1 and −15.0% on seed 2 (z −1.8; no z is required there). Same sign and ≥ 2%, so row 2 fires. (exp-018's own tool also asks for a repeat of 1016 at 0.2 on C; the corrected patch rule, set before the analysis, excludes it.)
- **Swap null (A3, added after seed 1):** random swapping of bonds gives −8.4% and −10.2%. Left over: −3.6% ± 1.6% (z −2.0) and −4.9% ± 4.7% (z −0.8). It fails the seed-1 bar (|z| ≥ 3.8), so it is not claimed.
- **Reading:** with the lock, molecules in this thin world are smaller, mostly because stored bonds take the place of ordinary cross-links. The left-over part has the same sign on both seeds and is not resolved: a small real effect of about 4% is possible.
- **Action:** row 2 says "study what forms there first". The breakdown by bond type and the swap null are that study. Whether anything more follows is decided with exp-019 in the result review.
