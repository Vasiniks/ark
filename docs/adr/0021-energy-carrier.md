# ADR-0021: An energy carrier that outlives the vent (option a REJECTED → option b needed)

- Date: 2026-12-19 · Status: **decided 2026-12-20 by exp-012a (row 4)**. Option (a) is **rejected**; option (b) is shown to be needed and goes to its own ADR (ADR-0022). The spec stays v0.2.3.
- Builds on: ADR-0005 (minimal laws), ADR-0009 (energy source), ADR-0019 (rejected; exp-009 data), exp-010b (row 5).

## Problem
exp-010b measured how far the vents' chemical disequilibrium reaches beyond the vent edge: **ℓ = 0.81σ [0.72, 0.95]**, with all 12 chemistries below 1.6σ. The vents drive chemistry 6–8× harder inside, and essentially not at all more than about 1σ outside. Driven organisation therefore cannot arise in the bulk, whatever the vent layout. No equal-area layout reaches 25% coverage below ℓ_S = 4.7σ, so exp-011a is parked.

ℓ² / D gives a carrier lifetime of about 0.6 τ. In v0.2.3 the only carriers are bonds:
- endergonic bonds made in a vent;
- free valences left by bonds broken in a vent.

Both relax over the bare barrier G₀ = 4, which is lowered further by catalysis. Reaching ℓ_S needs a carrier that lives about 35× longer.

## Options
**(a) No new law: kinetic stability.** Change §9 constants only.
- Raise G₀ and G₀ₛ, so that uncatalysed relaxation is slow. Barriers do not change any equilibrium (spec §6.4), so the dead-universe guarantees are untouched.
- Variant A raises κ₀ alongside, keeping the catalysed floor G₀ − κ₀ = 1. Catalysed chemistry then stays as fast as now, and catalysts decide where stored energy is spent. This is kinetic control, as in real metabolism: ATP is kinetically stable, and enzymes spend it.
- Variant B raises the barriers only.
- Physical note: G₀ = 4 kT is very low next to real covalent barriers (tens of kT at room temperature). v0.2.3 chemistry relaxes almost freely.
- **Risk, from exp-009's measured data** (exp-009 README, Result table):
  - Raising G₀/G₀ₛ from 4/3 to 7/6 at κ₀ = 3 cut median Break turnover from 0.86 to 0.19 per bond per τ, i.e. **4.5×**.
  - Break + Swap fell from 1.78 to 0.44, i.e. **4×**.
  - A purely barrier-limited system would give e³ ≈ 20×.
  - The likely cause is catalysis that sums over many neighbours in dense clusters: Λ is a sum (§6.3), so the barrier clamps at 0.
  - Extrapolated to ΔG₀ = 4, turnover would drop about 6–10×, so ℓ would rise by only about √(6–10). That predicts B8 ℓ ≈ 2–2.5σ, and A8 shorter. **Rejecting (a) (exp-012a row 4) is the most likely outcome.** The experiment is still worth running: it is the cheapest way to show that a new law is needed (ADR-0005), and the ℓ ratios shape option (b).
- Cost: a constants change (spec v0.2.4), no new code path.

**(b) New law: an internal excited state** (approved plan §2; left out by ADR-0005 until shown needed).
- Each atom has e ∈ {0, 1} and type excitation energy E*_t, drawn from the prior.
- Excitation and decay are moves with their own barrier G_x. Decay is not catalysed by neighbours, so the lifetime can be long anywhere.
- A coupled move, Form with de-excitation (i* + j → i–j), lets a carrier pay for a specific bond.
- Energy E = U + Σ e_i E*_t, so detailed balance carries over unchanged.
- Cost: a new state variable, three new moves, at least two new constants, oracle and engine work, and a new test series (exp-001-style dead-universe tests).

## Decision path (ADR-0005: the smallest change that works)
1. **exp-012a** measures ℓ under option (a), with the exp-010b pipeline, on the same 12 chemistries:
   - arm A8: G₀ 8, G₀ₛ 7, κ₀ 7;
   - arm B8: G₀ 8, G₀ₛ 7, κ₀ 3;
   - arm A6: G₀ 6, G₀ₛ 5, κ₀ 5, run only if A8 qualifies.

   If an arm qualifies under its preregistered table, adopt option (a) with those constants as spec v0.2.4 (Ember review first), and take no new law.
2. If no arm qualifies, option (b) is shown to be needed. Write its spec section as a separate ADR, and run a Track A existence proof before any Track B use.
3. Either way, the first organisation check uses runs of ≥ 5000 τ (exp-010b long-run modifier). "Runs too short" stays open until then.

## Consequences
- If (a) is adopted, all Track B chemistry becomes kinetically slower, and catalysts become decisive.
- Earlier Track B results (exp-003, 009, 010b) stay valid as v0.2.3 results. They are **not comparable to, or pooled with**, v0.2.4 results.
- Every run records its spec_version (v0.2.4) and the overridden constants in config.json. Figures and tables label the spec version whenever both appear.
- exp-012a's own runs are labelled "v0.2.3 + §9 overrides (arm X)", not v0.2.4.
- If (a) fails, the measured ℓ ratios (A8 or B8 against base) tell us whether catalysis or the barrier limits reach. That shapes (b): for example, whether excited-state decay must be immune to catalysis.

## Outcome (2026-12-20)
- exp-012a, with Ember review agreeing: base ℓ is 0.81σ; A8 (8/7/7) gives 0.72σ [0.50, 1.79]; B8 (8/7/3) gives 2.23σ [1.59, 3.60]. Neither reaches ℓ_S = 4.7σ, so this is **row 4**.
- **Option (a) is rejected.** The §9 constants stay at v0.2.3.
- **Requirements carried into ADR-0022** (the excited-state law), each from measured evidence:
  - **R-x1. De-excitation must not be lowered by catalysis (Λ).** Evidence: A8's ℓ ratio is 0.97 (catalysis restored kept reach unchanged) against B8's 3.2. Λ sums over neighbours and clamps barriers in dense regions (exp-009, exp-012a).
  - **R-x2.** The carrier lifetime must reach ≳ 25 τ in the bulk at T₀ (ℓ = √(Dτ) ≥ 4.7σ with D ≈ 1), and no catalytic path may shorten it.
  - **R-x3.** The vent source must stay detectable. B8 shows that slowing vent chemistry costs source strength (0.44×). Excitation in the vent should be fast at T_v (a low barrier against a high E*), while decay at T₀ is slow: the ratio is set by e^{−E*/T}, not by a barrier.
  - **R-x4.** Its use must be specific. The coupled move (Form with de-excitation) may be catalysed, so that catalysts decide where energy is spent.
