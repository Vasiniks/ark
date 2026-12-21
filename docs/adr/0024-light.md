# ADR-0024: Light — excitation exchanges energy with a hot radiation bath everywhere (spec v0.5) — PROPOSED

- **Date:** 2026-12-21.
- **Status:** proposed. It is pending an Ember design review, the oracle and engine tests, and a Track B test (exp-014).
- **Evidence that a law is needed (ADR-0005):**
  - **exp-013 (row 5):** kinetic locks work bond by bond in drawn chemistry. Far S(100) is 0.33–0.78, against 0 unlocked. But 0/6 chemistries store.
    - Only 1–4% of far atoms are energised, so coupled Forms are rare: 4–63 per 1500 τ.
    - The far stock freezes near its unlocked level instead of growing.
    - The bottleneck is **supply**: energy enters only at the vents, which cover about 3% of the world.
  - **exp-012c (row 5):** the carrier reaches about 10σ and is used there, but organisation is 0/8. Only 14% of vent energy is released beyond 4.7σ.
  - **exp-010b and exp-003:** the vents drive chemistry hard inside and almost not at all outside. Over 120/120 chemistries, no outcome class changes.
- **Owner principle (2026-12-20):** keep it simple, not engineered. Prefer one plain, physically natural rule.

## The law, in one paragraph
Today every degree of freedom (motion, bonds, the excited state) feels the same local temperature T(x). So the only places out of equilibrium are the vents and their edges.

Under this law, **the excited state alone also exchanges energy with a uniform radiation bath at temperature T_L**, as atoms absorb and emit light. Motion and bond chemistry still feel only the cold local T(x).

That is the whole change. The excitation channel's **Flip** move (§6.7) is accepted at T_L instead of T(x_b), and its heat is booked to a "light" ledger line.
- Coupled moves, plain reactions and motion are unchanged.
- Each move still obeys detailed balance with the bath it exchanges with (local detailed balance). So there is no free energy: the light bath is a real, booked reservoir, as the vents are.
- Everywhere in the world, the internal state is now hotter than the motion. That temperature difference drives chemistry in the bulk, not only at the vents. It is how sunlight drives photochemistry.

## Why this is the simplest option
A drive needs a temperature *difference*. There are only two simple ways to have one:
- between **places**: vents, which we have, and whose reach is the problem;
- between **degrees of freedom** at the same place: this law.

Making vents bigger or more numerous pushes the world toward uniform T = 3. That is an equilibrium, so it has no drive. Only the two-temperature form gives a drive everywhere.

It adds **one constant, T_L**. We set it equal to the existing vent temperature, **T_L = T_v = 3**, and do not tune it.

## Draft spec text (v0.5, additions to v0.4)
- **§6.7 change (Flip only).** The Flip acceptance uses temperature T_L instead of T(x_b): P = exp(−[max(E_i, E_f) + G_x − E_i]/T_L). Everything else in §6.7 is unchanged:
  - order, coin, rate p_x;
  - the coupled move at T(midpoint);
  - barriers.
- **§7.4 Light.** T_L is uniform and constant. With light **off**, T_L ≡ T(x_b), which is v0.4 bit for bit (§6.10 nesting test).
- **§8.2 addition.** Flip heat is booked to the **light** line at T_L. Σ_env (§8.4) gains −Q_L/T_L. The §8.3 identity on U_total is unchanged, because the light line is just one more heat term.
- **§9 new constant:** T_L = 3 (= T_v), with light on.

## Expected physics (arithmetic, before any run)
- At T_L = 3, the stationary excited fraction of a free atom is 1/(1 + e^{E*/3}): 27% at E* = 3, 16% at E* = 5, 9% at E* = 7. That is everywhere, similar to the vent cores (9–25% in exp-013), against 1–4% far today.
- Flip rates at T_L = 3 (p_x = 0.1 per step, coin ½, G_x = 10):
  - up about 0.3 per τ (E* = 5);
  - down about 1.8 per τ.

  So an isolated excited atom now relaxes radiatively in about 0.5 τ, against 100–400 τ at T = 1. **Storage therefore has to be in locked bonds**, which is exactly what ADR-0023 provides. A coupled Form at the cold T(midpoint) turns a short-lived excitation into a locked bond lasting about 100 τ or more.
- This prediction can fail. The locks may load everywhere and simply freeze the world into a new steady state with no organisation. That would still be a clean map entry.

## Options considered and not chosen
- **(a) Measure organisation at the vent rim, with no law change.** This is cheap, but:
  - exp-003 found no outcome-class change in 120/120 chemistries;
  - exp-010b found the drive confined to about 1σ of the vent edge;
  - the rim is < 5% of the atoms, and organisation there is confounded with plain heating.

  Low value of information. Instead, the near-vent zone becomes a descriptive add-on in exp-014.
- **(b) More or larger vents.** In the limit this is uniform T = 3, which is equilibrium. It does not attack the problem.
- **(c) Time-varying drive (day/night, exp-011b).** It does not change how far energy reaches. Parked; it combines naturally with light later (light on and off).
- **(d) Prior changes so that storage pairs are abundant, or E\* is correlated with B.** These tune the chemistry toward the outcome, against ADR-0004 and the owner's principle.
- **(e) Stop at v0.4.** This stays the fallback if exp-014 is null.

## Test plan
1. **Oracle:**
   - light off nests v0.4 bit for bit;
   - with T_L = T everywhere, detailed balance and equilibrium hold;
   - the U_total ledger closes with the light line;
   - in a dilute gas the stationary excited fraction matches 1/(1 + e^{E*/T_L}) per type;
   - Σ_env ≥ 0 in light-on runs.
2. **Engine:** port the change and pass the GPU nesting hashes and the ledger tests.
3. **exp-014 (Track B, preregistered separately):**
   - Use the exp-013 chemistries, plus fresh drawn seeds.
   - Arms: light on versus off, crossed with G₁ = 9 versus 0.
   - Question: with the drive everywhere, does drawn chemistry hold a locked-bond excess, and does the bulk organise?
   - Accept the law if light gives a real bulk drive (a lock excess above floor in ≥ 3 of 6 chemistries) with the ledger closed. Organisation is the headline question, not the acceptance bar.

## Consequences if accepted
- Spec v0.5.
- Vents remain, as local heat sources.
- The Track B map gains a "light on" column.
- Day/night (exp-011b) becomes a natural, one-switch follow-up: light on or off in time.
