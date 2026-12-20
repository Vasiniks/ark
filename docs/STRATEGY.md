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

## Ranked queue (by value of information per compute hour)
1. ~~exp-009 decision~~ **Done, 2026-12-19.** ADR-0019 rejected (Ember: agree). The covalent-ring route is parked: uniform scaling cannot give the bond-strength contrast that persistent rings need. We declined the Swap-suppression follow-up because it fails the value-of-information gate.
2. ~~exp-010 "drive reach"~~ **Done, 2026-12-19.**
   - 010a was not interpretable (sham confound).
   - 010b gives the direct measurement: median ℓ = **0.81σ** [0.72, 0.95]σ over 12 chemistries, every chemistry < 1.6σ, null gate passed. This is row 5, short reach (Ember: agree with changes).
   - The long-run modifier triggered on a negligible effect (README D2). It is applied as written: exp-012's Track B checks use runs of ≥ 5000 τ.
3. ~~exp-011a~~ **Parked by exp-010b.** With ℓ ≈ 0.8σ, no equal-area vent layout reaches 25% coverage (that needs ℓ ≥ 4.7σ). Geometry cannot fix a carrier that dies in 1 τ. **Unpark criterion:** a carrier with measured ℓ_lo ≥ ℓ_S (exp-012a or the ADR-0021(b) Track A proof). Original item: **exp-011a: vent geometry on the engine (GPU), no spec change.** Many small vents, or a smooth gradient, at the same total heat input.
   **exp-011b: time-cycled temperature T(x, t)**, only if 011a falls short. This is a spec change, with its own ADR and an Ember review.
4. **exp-012: NEXT (exp-010b row 5). An energy carrier that lives long enough to leave the vent.** Two candidates, compared in ADR-0021 before any spec change:
   - (a) **No new law.** Constants or prior change: a higher bare barrier, with catalysis strong enough to keep catalysed paths fast. Bonds then become long-lived carriers, and catalysts decide where they are spent. This is "kinetic control", the way real metabolism uses ATP.
   - (b) **New law.** An internal excited state, the original sketch below.

   (a) is tried first if it can reach ℓ ≥ ℓ_S, because ADR-0005 prefers no new law. Its measurement reuses the exp-010b pipeline, at about 0.5 GPU-h per arm.

   Original item: **exp-012: an energy-carrier law, only if exp-010 says coupling.** The candidate is the internal excited state from the approved plan's v0.1 sketch, which ADR-0005 left out until shown needed. An excited atom carries energy away from vents and can pay for a specific bond. It goes through ADR-0005: the evidence comes from exp-010, and a Track A existence proof comes first.
5. **Condensate detector** (ADR-0018 strict rule). Build it when exp-011 or exp-012 produces driven chemistry worth looking for inside droplets.
6. ~~Engine port of the ring tracker~~ Dropped: ADR-0019 was rejected, so no v0.3 ring sweep.

## How we work efficiently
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
