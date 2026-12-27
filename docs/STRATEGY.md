# ARK strategy

Living document, started 2026-12-19 after the owner asked for more strategic, efficient choices and an independent check on every major decision ([ADR-0020](adr/0020-decision-review-and-experiment-value.md)). Rewrite it whenever the diagnosis changes; the old version stays in git.

## What we actually want
The goal is not compartments as such. It is to find out how far up the ladder fixed, simple laws can go:
chemistry → driven organisation → compartments → metabolism → heredity → evolution.

What counts as progress is a result that moves one rung, or a clean negative result that closes a route. The publishable minimum is the Track B map: what fraction of random chemistries reaches each rung, under strict thermodynamics.

## Honest diagnosis (2026-12-19, evening)
1. **The engine and the bookkeeping are solid.** There were 168,240 invariant checks with 0 violations (exp-003). Detailed balance is verified. The Δt flaw was found and fixed. This is a real asset; we should not keep re-proving it.
2. **The drive is the likely bottleneck, not the compartments.** In exp-003 the hot-vent drive is thermodynamically real (entropy production went up in 120/120 chemistries). But it is organisationally weak:
   - the median Break-rate ratio, driven over equilibrium, is 1.07;
   - no chemistry changes outcome class;
   - no persistent structure appears.

   **Measured 2026-12-19 (exp-010b): ℓ = 0.81σ [0.72, 0.95].** The hypothesis below is confirmed. Vents drive chemistry 6–8× harder inside, and essentially not at all beyond about 1σ outside the vent edge. The reach appears to be set by the bare barrier G₀ = 4: an energy-holding bond relaxes in about 1 τ.

   Metabolism needs free energy that reaches the places where chemistry happens, in a form specific reactions can use. In v0.2.3 the only carrier is chemical disequilibrium: bonds broken or made in a hot vent that relax again after leaving it. If its reach ℓ ≈ √(D·τ_relax) is much smaller than the spacing between vents, the bulk stays at equilibrium. In that case no driven organisation can arise there, whatever the compartments do. **This is a hypothesis.** It can be measured cheaply from data we already have.
3. **Compartments without driven chemistry inside are only containers.** Since 12-19 morning we have spent eight experiments (exp-004, 005, 006, 007, 007b, 007c, 008, 009) on 2D compartments. We learned real things:
   - the 2D closure scaling;
   - the ring-lifetime law;
   - amphiphiles in 2D make micelles.

   But compartments only pay off once there is driven chemistry to hold. After exp-009 is decided, compartment work pauses until the drive question is answered. The exception is the condensate detector, which measures "driven chemistry differs inside" and so serves both questions.
4. **The random prior is skewed.** 90% of chemistries are "clusters". The coarse classes may hide the differences we care about. A §3.5 prior review is still open; it is low cost and has moderate value.

## Diagnosis: storage and organisation (2026-12-22, after exp-018 to exp-020)
- Laws are frozen at v0.6 (owner). Large stocks of stored energy exist in drawn chemistry: about 1570, 1076 and 400 stored bonds per 10⁴ far atoms in 1115, 1095 and 1103.
- A large stock does not organise by our rule, nor does the one tested do so in a world four times larger. Density is not a lever on the stock.
- One lead: molecules in 1095 are smaller than random placement of the same bonds would make them, in four of four pairs of runs. Not claimed.
- Molecule size is our weakest measure: runs differ by more than their block errors, and slow drift leaves few independent samples. Any later test on it needs more seeds, not longer averaging.
- **Longer (exp-021, 2026-12-23):** 11 times more time, lit against dark. No measure passes the growth rule on both seeds. Large molecules do not start to repeat. Size in 1007 came close and stays an open lead; its lit and dark molecules look alike.
- **Wider (exp-022, 2026-12-24):** 120 random chemistries, 104 judged. In none does energy make large molecules repeat; where they repeat, the dark twin does so too.
- **Moving to the PC (2026-12-25).** The engine on Vulkan agrees with the CPU oracle, also on 1095, where one comparison with the Mac had raised an alarm (exp-023, exp-023b). Entropy production stays open there.
- **The open lead is closed (exp-024, 2026-12-26):** in worlds nine times larger, 1007's molecules grow as much in the dark as in the light. It is slow settling, not building by energy.
- **Much larger (exp-025, 2026-12-26):** four chemistries at a million atoms, 3000 τ. No patterns wider than the old worlds and no local copies that energy makes. Atoms slowly condense into clumps, lit and dark alike.
- **Similar molecules (exp-026, 2026-12-27):** not favoured by energy in the saved worlds of three chemistries.
- **A stock with self-catalysis (exp-027, 2026-12-27):** 30 chemistries selected from 10,000 draws. Nothing built. Self-help fills the stock about four times faster; whether it also makes it larger is open, and a short test would settle it (waits for the owner). A stored bond brings no new catalyst, so a loop would have to run through several reactions.
- **So:** more time, more chemistries, density and world size have each been tried under these laws, and none gave organisation that energy builds. It is written down in a reviewed paper draft (docs/paper/, ADR-0031 and ADR-0032, 2026-12-27). What comes next needs the owner; the options are in handoffs/CURRENT.md. The queue below is history.
- **For any later plan:** plant the signal in the shape the question describes. exp-025's copy rule could not see copies in one place, and its self-test did not show it.

## Ranked queue (by value of information per compute hour)
1. ~~exp-009 decision~~ **Done, 2026-12-19.** ADR-0019 rejected (Ember: agree). The covalent-ring route is parked: uniform scaling cannot give the bond-strength contrast that persistent rings need. We declined the Swap-suppression follow-up because it fails the value-of-information gate.
2. ~~exp-010 "drive reach"~~ **Done, 2026-12-19.**
   - 010a was not interpretable (sham confound).
   - 010b gives the direct measurement: median ℓ = **0.81σ** [0.72, 0.95]σ over 12 chemistries, every chemistry < 1.6σ, null gate passed. This is row 5, short reach (Ember: agree with changes).
   - The long-run modifier triggered on a negligible effect (README D2). It is applied as written: exp-012's Track B checks use runs of ≥ 5000 τ.
3. ~~exp-011a~~ **Parked by exp-010b.** With ℓ ≈ 0.8σ, no equal-area vent layout reaches 25% coverage (that needs ℓ ≥ 4.7σ). Geometry cannot fix a carrier that dies in 1 τ. **Unpark criterion:** a carrier with measured ℓ_lo ≥ ℓ_S (exp-012a or the ADR-0021(b) Track A proof). Original item: **exp-011a: vent geometry on the engine (GPU), no spec change.** Many small vents, or a smooth gradient, at the same total heat input.
   **exp-011b: time-cycled temperature T(x, t)**, only if 011a falls short. This is a spec change, with its own ADR and an Ember review.
4. **exp-012: energy carrier.**
   - ~~exp-012a (option a, constants)~~ **Done 2026-12-20: rejected, row 4** (Ember: agree).
     - B8 (barriers only) ℓ = 2.23σ; A8 (barriers and catalysis) ℓ = 0.72σ. Neither reaches 4.7σ.
     - **Catalysis limits carrier lifetime:** A8 is 0.97× base, B8 3.2×.
   - ~~ADR-0022, the excited-state law~~ **Accepted with limits 2026-12-20 → spec v0.3.** exp-012b (Track A):
     - The carrier channel reaches ℓ_x = 7.10σ [6.42, 7.84] (v0.2.3: 0.81σ).
     - Use at distance is detected (D2: net coupled flux beyond 4.7σ, 4.4e-5 per X per τ, null twin 0).
     - Limits: only 15% of vent energy goes beyond 4.7σ, and the used product is not stored (lifetime about 1 τ).
     - Total-H reach was 0.65σ (row 3a): the bond channel dominates.
   - ~~exp-012c, Track B on v0.3~~ **Done 2026-12-20: row 5, "drive without organisation at 5000 τ"** (Ember: accept row 5 with caveats).
     - The carrier reaches the bulk in drawn chemistry: ℓ_x 9.77σ [8.49, 11.01], and 8/8 chemistries are 8–12σ. P_far(H_x) is 0.14.
     - Use at distance: U_far 1.0e-5 per atom per τ, positive in all 8.
     - Organisation: 0/8. Far-zone bonds per atom and ΣB change by < 0.6%, and the design could have detected 0.1–1.4%.
     - exp-011a stays queued, and the condensate detector is not built.
   - ~~Storage design question~~ **Reviewed 2026-12-20** (Ember: agree with changes). Options A (drawn per-pair G₀), F (A + Λ capped at κ₀), B, C, D.
   - ~~exp-012d, Λ census~~ **Done: row 3.** Far-zone Λ is heavy-tailed (median ≈ 0; 3–29% ≥ κ₀), so the A-vs-F choice goes to a Track A proof.
   - ~~ADR-0023, kinetic locks~~ **Accepted (arm A) 2026-12-20 → spec v0.4.** exp-012e (Track A) gave row 2 (Ember: accept with changes):
     - Far carrier-made X–A bonds persist: S(100) is 0.81 in A and 0.86 in F.
     - The drive holds a standing far excess over the G₁ = 0 twin: A 0.031 per X (z 11), F 0.050 (z 12). The excess reaches more than 40σ into the bulk; unlocked, it reaches about 2σ.
     - Limits: arm A leaks in catalyst crowds (20% C: S = 0.06). An E* < B carrier stores weakly (S 0.63, excess 6× lower).
     - Storage now exists as an existence proof. Whether drawn chemistry uses it is the next question.
   - ~~exp-013, Track B on v0.4~~ **Done 2026-12-21: row 5, storage does not carry over** (Ember: accept row 5 with changes; docs/reviews/2026-12-21-exp-013-result.md).
     - Locks work bond by bond: far primary-pair S(100) is 0.33–0.78 against 0 at G₁ = 0.
     - But 0/6 chemistries store: the largest excess is about 4 bonds, against a 10-bond floor. No organisation effect.
     - **The bottleneck is supply, not lifetime.** Only 1–4% of far atoms are energised, so coupled Forms are rare (4–63 per 1500 τ). Detailed balance cuts plain Forms 10²–10⁴×, so the far stock freezes near its G₁ = 0 level instead of growing.
     - Storage-capable pairs in drawn chemistry are usually scarce or valence-saturated. Track A worked because the pair was designed to be abundant.
   - ~~ADR-0024, light~~ **Not accepted as is, 2026-12-21. exp-014 row 5** (Ember: accept row 5 with changes; docs/reviews/2026-12-21-exp-014-result.md).
     - Light reaches the whole world: the far excited fraction is 6–27× higher and matches p*.
     - 1/6 chemistries store: 1034, +47 bonds, replicate +41. 1003 and 1011 miss narrowly. The effect is positive in 6/6 and sits only in the lock arm (post hoc).
     - **Two limits.**
       1. Conversion: about 1 in 1000 excitations ends in a bond; the rest relax back.
       2. **Storage and self-catalysis exclude each other under arm A.** Where the stored pair's own types catalyse it (λ_self 2.3–3.0), the summed catalysis of the surrounding crowd (Λ 3.4–5.7) erodes the lock, so S(100) ≤ 0.06. Where locks hold, there is no feedback.
     - Light stays as an opt-in flag (v0.5-draft).
   - ~~ADR-0025, arm F catalysis cap~~ **Accepted for the light background, 2026-12-21. exp-015 row 3** (Ember: agree with changes; docs/reviews/2026-12-21-exp-015-result.md).
     - 3 of 6 drawn self-catalysed chemistries store under F + light (1007, 1016, 1043), and all replicate on seed 2. The control keeps its storage.
     - Within a chemistry, survival no longer falls with local catalysis. **The first drawn feedback loop (self-catalysis plus storage) now exists.**
     - Limits:
       - S(100) is 0.11–0.47, against 0.70 in the control;
       - saturation is not decoupled;
       - this is under light only.
     - The working background is **v0.6-draft-FL (F + light)**.
   - ~~No-light gate (exp-016)~~ **Done 2026-12-21: row 4.** 0 of 3 storers store without light. **Spec v0.6 = v0.4 + cap + light** is adopted (docs/spec/spec-v0.6.md; review docs/reviews/2026-12-21-exp-016-result.md).
   - ~~Organisation study (exp-017)~~ **Done 2026-12-21: row 3, no effect** on the blind seed-2 runs. Far bonds and bond energy per atom change by < 1%, and stored bonds do not gather in patches.
   - **NEXT (ranked by value of information per compute hour):**
     - **Deadline: a written answer by 2026-12-24 18:00, at most 20 GPU hours ([ADR-0026](adr/0026-time-boxed-answer.md)).** It fixes the order below, one follow-up, and what counts as yes, no and undecided. "The stock is too small" is an untested guess; the rival is that nothing ties stored bonds to place.
     1. **exp-018, density** (0.2 and 0.8 against 0.4) on 1007, 1016 and 1043: does the stock rise ≥ 2×, or does anything organise? About 3–4 h. Preregistered; review pending.
     2. **Composition:** if density is not the lever, pick drawn chemistries whose storing partners are abundant and unsaturated.
        - exp-019 (free partners). Exploratory screen, zero runs: across the 7 chemistries run with cap + light, how often the storing atoms meet with free valence ranks the stock (rank correlation 0.86). The top six of 26 drawn chemistries have 1.6–15 times more such meetings than the best of those seven (corrected: the first version said 3–30, because same-type pairs were counted twice). exp-019 is preregistered on those six.
        - exp-018's start states show why density may do little: the partner's free fraction falls almost as fast as density rises.
     3. **Larger world** at whichever condition has the larger stock.
     4. **Day/night:** only for the organisation question, after a larger stock exists.
   - **Exploratory note (2026-12-21 14:20; seed 1 only, already seen; lab/experiments/exp-015-catalysis-cap/explore_clumping.py).**
     - Stored far pair bonds do **not** form patches. The clumping ratio C is the mean number of neighbouring pair bonds within 5σ, divided by the same count for random far scarce atoms:
       - 1007: F9 0.40, A9 0.46;
       - 1043: F9 1.0, A9 0.32.
     - The stock is small, about 50 bonds per 10⁴ atoms (about 0.5% of far atoms).
     - The O1 dip in 1007 is only **partly** explained by the valence the stored bonds take up. **Corrected 2026-12-21 15:40:** the first version said "matches (about 0.0045 expected against 0.0039 seen)", a hand estimate.
       - Computed: 39.1 extra bonds over 9466 far atoms gives an expected dip of 0.0041. The plain F9−A9 difference is 0.0039, which fits.
       - But F0−A0 is +0.0031, so the double difference is 0.0070, and valence use covers only about 60% of it. The rest is unexplained (descriptive, seed 1 only).
     - **Implication:** organisation is unlikely to be detectable at this stock size. The confirmatory organisation test (1) is very likely null. The more valuable question after exp-016 is **how to get a much larger stock**: conversion is about 1e-3 per excitation (exp-014), and the self-catalysed pairs are scarce or saturated. That is the next design question, with an Ember strategy review before the queue changes.
   - **Stock budget (2026-12-21 15:50; zero compute; exp-015 result.json, F9 arm, seed 1, late 1500 τ).** Input to the "larger stock" design question; descriptive.

     | Chem | Stock | Births per τ | Mean life (τ) | Losses: plain / light-coupled / swap | Light-coupled births of the stored pair per far up-flip |
     |---|---|---|---|---|---|
     | 1007 | 52.6 | 0.41 | 130 | 306 / 189 / 111 | 1.0e-4 |
     | 1016 | 18.3 | 0.39 | 48 | 79 / **453** / 41 | 1.1e-4 |
     | 1043 | 33.1 | 0.37 | 90 | 56 / **470** / 26 | 1.2e-4 |
     | 1034 (control) | 171.2 | 0.62 | 279 | 240 / 77 / 603 | 0.8e-4 |

     - Births are similar everywhere (0.4–0.6 per τ). The stock differs mostly through lifetime.
     - In 1016 and 1043 the main loss is now the light-coupled Break, the exact reverse of the reaction that makes the bond (79% and 85% of losses).
     - **Inference, not tested:** where that loss dominates, speeding up the light-coupled reaction (more catalysis, lower G_x) speeds making and unmaking equally, by detailed balance, so it should not raise the stock. What could raise it is more free, excited partners: abundance, valence or density.
     - The conversion for the stored pair itself is about 1e-4 per excitation. The "about 1e-3" quoted above counts all pairs.
5. **Condensate detector** (ADR-0018 strict rule). Build it when exp-011 or exp-012 produces driven chemistry worth looking for inside droplets.
6. ~~Engine port of the ring tracker~~ Dropped: ADR-0019 was rejected, so no v0.3 ring sweep.

## Diagnosis: storage (2026-12-20, after exp-012c)
- v0.3 delivers energy into the bulk (about 10σ) and spends it there, but nothing it makes persists.
- **Structural cause.** Under §6.3, the downhill Break barrier of any uphill product is max(0, G₀ − Λ) ≤ G₀ = 4. So its lifetime is at most about e⁴/k_att ≈ 0.5 τ, and shorter next to catalysts. exp-012b measured about 1 τ.
- The only long-lived store in v0.3 is the excited state itself, whose uncatalysed G_x = 10 gives 100–400 τ.
- **What persistence needs.** Some bonds need a break barrier of about 11–12 kT, enough for ~1000 τ, and that barrier must survive dense, catalyst-rich regions.
  - exp-012a showed that the §6.3 catalytic sum clamps raised barriers in clusters.
  - exp-009 / ADR-0019 showed that uniform scaling gives no contrast.

## How we work efficiently
- **Keep it simple, not engineered** (owner, 2026-12-20). Prefer one plain, physically natural rule over tuned or layered mechanisms. Add no special cases, caps or bespoke machinery to the laws unless an experiment forces it. When choosing the next lever, the most natural option wins: for example a changing environment (day/night) over new special-purpose chemistry. Experiment design is as light as rigour allows.
- **Value-of-information gate.** Every preregistration states the decision the experiment informs and an outcome → action table. If every outcome leads to the same action, we don't run it.
- **Reanalyse before rerunning.** Check `runs/` (5.3 GB of saved states) before spending compute.
- **Pilot, then scale.** Run a 10–20% pilot with a written stopping rule. Scale up only if the pilot can still change the decision.
- **Use both machines' halves.** The CPU (oracle) and GPU (engine) are separate resources. Screening goes on the engine, verification on the oracle. An idle GPU during a CPU sweep is waste.
- **Declare compute budgets.** Each experiment states its expected compute hours. Anything over 4 h says why it can't be smaller.
- **Kill rule for routes.** A route (for example amphiphile vesicles) is parked after 3 negative experiments, unless a new mechanism, not a new parameter, comes up.
- **Independent review.** Each major decision gets an Ember check against the evidence files before adoption ([ADR-0020](adr/0020-decision-review-and-experiment-value.md)).

## Open strategic questions
- Is "random chemistry + one fixed law set" too strict for the upper rungs? If so, the honest result is a map of where it stops. That is still publishable.
- Should Track B results be cross-checked at larger N (10⁵ on the engine) before we draw conclusions about rare outcomes?
