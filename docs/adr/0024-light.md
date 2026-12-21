# ADR-0024: Light — excitation exchanges energy with a hot radiation bath everywhere — ACCEPTED TOGETHER WITH ADR-0025 (spec v0.6)

- **Date:** 2026-12-21.
- **Status:** **accepted 2026-12-21 as a pair with ADR-0025's catalysis cap** (spec v0.6), after exp-016 row 4. Light alone did **not** pass its own bar: exp-014 row 5, 1 of 6 store. History: **not accepted as is**, 2026-12-21: exp-014 row 5 (1 of 6 store). The code stays as an opt-in flag (`--law-light`, label v0.5-draft); light-off runs are v0.4 bit for bit. Before that the status was proposed. The Ember design review is done (docs/reviews/2026-12-21-adr-0024.md): **agree with changes**, R1–R8, applied below. The law is pending the oracle and engine tests and a Track B test (exp-014).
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

## Review changes (Ember, R1–R8, applied)
- **R1. Flip at T_L only.** Proposal symmetry is unchanged: same purposes XORDER, XKIND, XPICK and XACCEPT (§10.1), same coin, same rate.
  - Light heat Q_L is booked with the same sign convention as §8.2. Q_L > 0 means energy absorbed by the system: positive on a Flip up, negative on a Flip down.
  - Its entropy term is −Q_L/T_L.
- **R2. Nesting.** Light off means that acceptance and booking use T(x_b) per atom, exactly as in v0.4.
  - The light line is then empty, and flip heat goes to the v0.4 class lines. So the state hashes **and** the accumulators match v0.4 bit for bit.
  - The GPU nesting hash is tested for light off against v0.4. A separate test checks light on with T_L = 1 and no vents, which is equilibrium at a single temperature.
- **R3. Ledger loop test.** A closed cycle (Flip up at T_L → coupled Form at T(midpoint) → plain Break → motion) must satisfy U_total(t) − U_total(0) − Q_L − Q_chem − Q_move − R = 0 to 10⁻⁹.
- **R4. Power for exp-014 (radiative race).**
  - An excited atom now relaxes radiatively at about 1.8 per τ. A coupled Form proceeds at about 0.05·f_valid per τ (G‡ ≥ 7 at T = 1). So a single excitation is used chemically only about 1% of the time.
  - But the **rate** of coupled Forms is (excited atoms) × (coupled rate per excited atom). The second factor is unchanged, so the rate rises with the excited fraction: 9–27% with light, against 1–4% far today, which is about 5–15×.
  - exp-013's largest excess was about 4 bonds, so we expect roughly 20–60, above the 10-bond floor.
  - exp-014 keeps exp-013's floors unchanged (10 bonds and 5% relative, plus the AR(1)-corrected z as a screen).
- **R5. Required measurements:**
  - Flip up and down counts at T_L;
  - far excited fraction per type against 1/(1 + e^{E*/T_L});
  - far coupled-Form count and branching;
  - primary-pair S(100) at G₁ = 9 and 0;
  - Λ̂ at coupled events;
  - Σ_env split into light and chemistry.

  Without the branching data a null result cannot be interpreted.
- **R6.** The organisation decision metrics O1/O3 exclude storage-capable bonds, as in exp-013 R1.
- **R7. Ledger scale.** Gross flip traffic is about 1.8 events per atom per τ at E* ≈ 5. The accumulators hold *net* sums, and net light uptake is bounded by what chemistry stores and dissipates.
  - The int64 fixed point (§10.4, quantum 2⁻³², range ±2³¹ kT) has room for net |Q_L| up to about 2·10⁹ kT. A 10⁴-atom, 3000 τ run cannot reach that unless it dissipates more than 70 kT per atom per τ.
  - The engine asserts no overflow anyway.
- **R8. The cold arm is driven too.** With light on, a T_v = 1 world (no vents) is still driven, by T_L ≠ T. So exp-014's comparison is **light on against light off**, with G₁ = 9 against 0 (difference of differences). The equilibrium check is the light-off arm, or light on at T_L = 1.
- **Acknowledged:** at T_L = 3 the drawn E\* range (3–7) gives a stationary excited fraction of 27% down to 9%. That spread comes from the drawn chemistry, not from tuning.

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
3. **Tests from the review:** the R2 nesting and R3 ledger-loop tests, the R7 overflow assertion, and the R5 measurement outputs.
4. **exp-014 (Track B, preregistered separately):**
   - Use the exp-013 chemistries, plus fresh drawn seeds.
   - Arms: light on versus off, crossed with G₁ = 9 versus 0.
   - Question: with the drive everywhere, does drawn chemistry hold a locked-bond excess, and does the bulk organise?
   - Accept the law if light gives a real bulk drive (a lock excess above floor in ≥ 3 of 6 chemistries) with the ledger closed. Organisation is the headline question, not the acceptance bar.

## Consequences if accepted
- Spec v0.5.
- Vents remain, as local heat sources.
- The Track B map gains a "light on" column.
- Day/night (exp-011b) becomes a natural, one-switch follow-up: light on or off in time.

## Outcome (exp-014, Track B, 2026-12-21)
**Row 5: not accepted as is** (Ember result review: accept row 5 with changes R1–R5, docs/reviews/2026-12-21-exp-014-result.md).

- **The law works as physics.** The far excited fraction matches p* in every chemistry (6–27× the light-off value), and the ledgers close exactly.
- **Storage.** 1 of 6 chemistries stores (1034: +47 bonds, seed-2 replicate +41). Two more miss narrowly (1003 on the last-500 floor, 1011 on z).
  - The effect is positive in 6 of 6 and sits only in the lock arm (post hoc).
  - Light multiplies the far lock stock 2–3.5× where a lock holds.
- **Two limits.**
  1. Conversion: only 3e-4 to 2.4e-3 of far up-flips end in a coupled Form, so almost all light energy relaxes back.
  2. Locks hold (S(100) ≥ 0.4) only in the three chemistries whose stored pair is *not* catalysed by its own atom types. In the three where it is (λ_self 2.3–3.0), the §6.3 catalytic sum around the pair (mean Λ 3.4–5.7, against 0.2–1.7) erodes the lock: S(100) ≤ 0.06. This is ADR-0023 known limit R1, seen in drawn chemistry.
- **Next.** ADR-0025 (design question).

## Outcome 2 (exp-015 + exp-016, 2026-12-21): accepted together with the cap
- **With the cap (ADR-0025, arm F) and light,** 3 of 6 self-catalysed chemistries store, all replicated (exp-015).
- **With the cap and no light,** none of those three stores (exp-016 row 4). Bonds still last, but births of the stored pair are 4–15 times fewer.
- So light is the law that supplies the energy, and an experiment shows it is needed (ADR-0005). The result review agrees with changes (docs/reviews/2026-12-21-exp-016-result.md).
- **What this is not.** It is not light passing exp-014's bar. The three chemistries were selected because they store with both laws, and about 5% of drawn chemistries have such a pair.
- **T_L = 3** is set equal to the vent temperature. It is neither drawn nor tuned.
- The draft spec text above was written for "v0.5". It is adopted unchanged in spec v0.6; v0.5 was never accepted.
