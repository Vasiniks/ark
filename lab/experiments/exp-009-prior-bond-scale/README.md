# exp-009: Which prior constants let random chemistries hold covalent rings? (decides ADR-0019)

- Preregistered: 2026-12-19 16:16 EST, before any run · Spec v0.2.3 with candidate constants · Oracle · Track B (random chemistries)

## Setup
- 48 random chemistries, seeds 1001–1048 (§3.5 draws; the energy tables are rescaled, not redrawn).
- Four arms:
  - **base:** B₁ 4, G₀ 4, G₀ₛ 3 (plain v0.2.3);
  - **G:** B₁ 4, G₀ 7, G₀ₛ 6;
  - **B:** B₁ 8 (s_B = 2), G₀ 4, G₀ₛ 3;
  - **BG:** B₁ 8, G₀ 7, G₀ₛ 6.
- 192 runs. N = 2,000, density 0.4, E (uniform T = 1), 600 τ, snapshots every 1 τ over 300–600 τ. Run seed 1, 8 CPU workers.

## Measurements
- **Ring persistence:** exp-006 tracker (chordless rings ≥ 18 atoms, exact bond set). A chemistry is ring-persistent if some track lasts ≥ 100 τ.
- **Turnover:** Break events per bond per τ over 300–600 τ, as a per-chemistry median.
- **Also:** bonded fraction, gel fraction (largest molecule > 50% of atoms), ADR-0016 compartments, and interior occupancy of persistent rings.

## Predictions (from the exp-008 rule; mine)
Ring-persistent fractions: base 0%; G ≤ 10%; B ≤ 15%; BG ≥ 25%. Turnover at G₀ = 7 is about 20× lower than base.

## Decision (fixed now)
- Select the arm with the smallest change (order: G, B, BG) that has a ring-persistent fraction ≥ 20% (Wilson lower bound not required) **and** median turnover ≥ 0.01 Breaks per bond per τ.
- Selected arm → ADR-0019 accepted with those constants → spec v0.3.
- No arm qualifies → ADR-0019 rejected.
- Gel fraction is reported. If the selected arm has > 50% gels, the decision is flagged for review instead of adopted.

## Deviations
### D1 (2026-12-19, before the full runs): choices the plan left open
- **Code.**
  - G₀/G₀ₛ use the existing `RunConfig.physics_overrides`. config.json already records them cleanly, both as `physics_overrides` and in the full `physics` block; s_B uses `RunConfig.scale_B` and `energy_scaling` (exp-006).
  - No library change was needed. New test `test_rings.py::test_barrier_overrides_base_bit_identical_and_recorded`:
    - explicit G0 = 4, G0s = 3 reproduces the v0.2.3 hash `9d2875a8…`;
    - G0 = 7, G0s = 6 changes the trajectory;
    - config.json records G0, G0s and s_B.
  - The base arm runs with no overrides at all, i.e. plain v0.2.3.
  - Script: `oracle/scripts/exp009.py`. Run ids `exp-009-c<seed>-<arm>`.
- **Run settings.** Δt = 0.001, LM, no vents. Metrics and ledger checks every 1 τ, checkpoints every 50 τ. Snapshots every 1 τ at 300…600 τ (301 frames). Default lattice start.
- **Ring tracker.** This is exp-006's per-run analysis, reused unchanged (`exp006.analyze_run`):
  - chordless minimum-cycle-basis cycles ≥ 18 atoms, with wrapping cycles excluded;
  - identity = exact bond set; lifetime = consecutive snapshots × 1 τ;
  - censored at the window ends (maximum 301 τ);
  - sha256 read-only checks.
  - Ring-persistent = some track ≥ 100 τ.
- **Turnover (decides).** Per chemistry: (break_events at 600 τ − break_events at 300 τ) / (mean n_bonds over the 301 metrics rows of 300–600 τ) / 300 τ.
  - This takes "Break events" literally: the Break move counter. A Swap, which breaks one bond and forms another, is **not** counted.
  - Break + Swap is reported as a secondary number only.
  - A chemistry with no bonds in the window gets turnover 0.
  - The decision uses the median over the 48 chemistries of each arm.
- **Gel.** A chemistry is a gel if the median over the window (metrics every 1 τ) of the largest molecule is > N/2 = 1000 atoms. The arm's gel fraction = gels / 48.
- **Other measures.**
  - Bonded fraction: mean over the window snapshots.
  - ADR-0016 compartments: exp-006 settings (bond walls, 0.25σ, ≥ 20σ², Jaccard 0.3); a compartment track is counted as persistent at ≥ 100 τ.
  - Interior occupancy of persistent rings: the mean number of atoms strictly inside the ring polygon over the track, and that number divided by the ring's area, as in exp-006's tracker.
  - Zoom: the longest ring track per arm, rendered at mid-track (exp-006's `render_ring`).
- **Decision.** Exactly as written above, in the order G, B, BG.
- **Wall-time estimate.**
  - Measured in a 20 τ smoke run of 8 runs (seeds 1001–1002 × 4 arms, 8 workers in parallel): 920–936 steps/s per worker.
  - exp-006 (same N and density, 8 workers) averaged 907 steps/s at s_B = 1 and 715–960 at s_B = 2 later in the runs.
  - 192 runs × 600,000 steps / 8 workers gives **≈ 4.4 h at 920 steps/s, ≈ 5.7 h at 700 steps/s**. Analysis adds about 10–20 min.
  - This is under the 8 h limit, so I launch without stopping.
- **Disclosure.** The 20 τ smoke run (prefix exp-009-quick; deleted afterwards) showed early-time turnover medians over 10–20 τ of base 0.34, G 0.11, B 0.017 and BG 0.0037 Breaks per bond per τ, with no rings ≥ 18 except one in base. These are early, pre-steady-state numbers. All choices above were fixed after seeing them; the decision rule is the preregistered one.

## Result (2026-12-19)
Runs `exp-009-c<seed>-<arm>`, 192 × 600 τ. Wall time was 4 h 25 min at 909–915 steps/s per worker, inside the D1 estimate. Invariants: 115,392 ledger/atom/bond checks, 0 violations. Read-only: sha256 checks around 57,792 tracker and detector calls, all clean, 301 snapshots per run. Oracle suite: 184 passed. Data are in `result.json`; media are `media/summary.png` and `media/ring_<arm>.png`.

| arm | B₁ | G₀/G₀ₛ | ring-persistent (≥ 100 τ) | Wilson 95% | median turnover, Break /bond/τ [IQR] | Break + Swap | gels | bonded fraction (median) | chemistries with a ring ≥ 18 / ≥ 20 τ | longest ring track |
|---|---|---|---|---|---|---|---|---|---|---|
| base | 4 | 4/3 | 0/48 | [0, 7.4%] | 0.86 [0.28, 1.23] | 1.78 | 0 | 0.82 | 31 / 0 | 9 τ |
| G | 4 | 7/6 | 0/48 | [0, 7.4%] | 0.19 [0.05, 0.57] | 0.44 | 0 | 0.82 | 27 / 3 | 29 τ |
| B | 8 | 4/3 | 1/48 (c1002) | [0.4, 10.9%] | 0.084 [0.025, 0.20] | 0.31 | 2 | 0.90 | 37 / 9 | 189 τ (censored) |
| BG | 8 | 7/6 | 3/48 (c1014, c1016, c1039) | [2.1, 16.8%] | 0.024 [0.005, 0.063] | 0.067 | 1 | 0.90 | 36 / 14 | 180 τ |

- **Decision (as fixed): no arm qualifies, so ADR-0019 is rejected.** Every arm passes the turnover floor: all medians are ≥ 0.01. Every arm fails persistence: at most 6.3% of chemistries are ring-persistent, against the required 20%. The gel flag does not arise: no arm has more than 2 gels out of 48.
- **Predictions.**
  - Held: base 0%, G ≤ 10% and B ≤ 15%.
  - Failed: BG ≥ 25% (it gave 6.3%).
  - Turnover at G₀ = 7 was 4.5× lower than base (B arm over BG arm: 3.6×), not the ~20× predicted. The median chemistry's bond-breaking does not scale with e^{ΔG₀}. Catalysis (κ₀ ≤ 3 lowers G‡) and chemistries whose bonds are thermodynamically weak (ΔE < 0, so the barrier is not the bottleneck) dilute the effect. This is my reading; it was not tested separately.
- **Ring lifetimes.** Raising either constant lengthens the ring-lifetime tail by about an order of magnitude: the 99th percentile is 1 τ for base, 11 τ for G, 6 τ for B and 21 τ for BG. Only 7 tracks across all 192 runs reach 100 τ (B 1, BG 6).
- **Persistent rings and their interiors.**
  - The B ring (c1002, 20 atoms, 189 τ, still present at 600 τ) is a real loop of one atom type wrapped around a small bonded cluster of another type, with 11 atoms inside (interior density 0.6). It is a ring around a "core", not an open lumen.
  - The six BG rings are 18–38 atoms long, with mean areas of 7–19 σ² and 0–6 atoms inside (median 1.6). They are tight or crumpled. The longest, c1039 (38 atoms, 180 τ), is a cycle threaded through a dense cross-linked network (`media/ring_BG.png`), not a compartment.
  - ADR-0016 compartments: none persisted ≥ 100 τ in any arm. The longest tracks were base 3 τ, G 10 τ, B 45 τ and BG 76 τ.
- **Why the exp-008 rule did not transfer.** These diagnostics are post hoc.
  1. **Swap is a ring-breaking route.** exp-008 suppressed it (G₀ₛ = G₀ + 4), but here G₀ₛ = G₀ − 1. Swaps account for a median 45–64% of bond-breaking events per chemistry, and 60% in BG. Counting Swaps, BG turnover is 0.067 per bond per τ.
  2. **Persistence and turnover pull against each other.** With homogeneous bonds, a ring of n = 20 lasting ≥ 100 τ needs a bond-loss rate ≲ 1/(20 · 100) = 5·10⁻⁴ per bond per τ. That is 20× below the turnover floor, and 130× below BG's median including Swaps. No chemistry in any arm has a whole-chemistry Break + Swap turnover that low; the minimum is 0.0025, in BG. So persistent rings need their own bonds to be ≥ ~3–5 kT stronger or more hindered than the median bond. A uniform rescale of B₁ or G₀ does not create that contrast.
  - Across chemistries, the longest ring correlates with lower turnover (Spearman ρ = −0.16 to −0.52 per arm), but weakly.
- **Consequence:** ADR-0019 is rejected as written; the rule stays Track A knowledge. A follow-up would need to change the barrier for Swap as well as Form/Break, or produce bond-strength contrast (ring bonds much stronger than the median bond), rather than rescale B₁ or G₀ uniformly. That is for the coordinator to decide; nothing here was run beyond the preregistered plan.
