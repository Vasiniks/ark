# ARK lab log

Append-only. Newest at the bottom. Each entry: what was done, what was decided, what failed.

## 2026-12-18 22:30 — Project start
- Owner shared the ARK concept: abstract graph chemistry in continuous 2D, aiming at emergent life and eventually multicellularity, with no predefined biology.
- Prior-art search (Ember): no system combines graph chemistry, continuous space, an energy ledger and no hardcoded biology. Closest is Cabaret 2023–24 (vesicles; hardcoded curvature; no energy). See docs/research/related-work.md.
- Created the public repo github.com/Vasiniks/ark.

## 2026-12-18 23:45 — Plan approved, M0 setup
- Research: compute stack (Taichi/jax-metal unhealthy on Metal; chose Rust+wgpu with a Python oracle); Cabaret/Hutton mechanisms; skills and conventions.
- Owner decisions: Apache-2.0; fully autonomous; headline = random-chemistry map; everything on the M2 Pro now, RTX 5070 later; chemistry as simple and experimental as possible; master dashboard on a local port; simulation samples by morning.
- Wrote CLAUDE.md, MASTER_PLAN, ADR-0001…0009, DECISIONS index, related work, research notes.
- Wrote spec v0.1 (docs/spec/spec-v0.1.md): minimal laws. Key choices: hot vents as the only energy source (ADR-0009); Swap move for energy transfer; transition-state kinetics with exact detailed balance.
- Preregistered exp-001 (dead universe) before any code exists.
- Dashboard build delegated to Fable.

## 2026-12-19 00:30 — Spec review → v0.2
- Adversarial review (Opus) found 2 blockers in v0.1: (1) the soft core plus attraction collapses (not H-stable); (2) the random prior freezes universes into gels. Also: Gram-form traits made complementary pairing impossible (a hidden anti-biology prior), and two exp-001 checks were tautological.
- Wrote spec v0.2 (ADR-0010): unbounded core; each type = 3 angles with cos(sum) forms; B ∈ [−4, 4]; specific catalysis (cos⁸); explicit proposal and null rules; Sekimoto heat; Philox key scheme; int64 ledger plan for Metal.
- Amended exp-001 before any run (amendment A1); the original text is kept.
- Told the oracle agent to implement v0.2.

## 2026-12-19 00:40 — Dashboard live
- Master dashboard (Fable) in tools/dashboard: standard-library Python server plus a plain page; read-only; 72 server checks and 28 client checks passed in the agent's tests. Running on http://127.0.0.1:8420. It needs the sandbox disabled to bind a port.

## 2026-12-19 01:00 — Core instability → v0.2.1
- Oracle agent: the v0.2 core explodes Euler–Maruyama at Δt = 0.001 (U'' ≈ 1000 at thermal contact distances). Only Δt ≤ 0.00025 was stable.
- Checked lattice energies: a bounded harmonic core with A = 100 gives no collapse at the strongest attraction, with constant stiffness. Adopted as v0.2.1 (ADR-0011).

## 2026-12-19 01:30 — v0.2.1 stable
- Probes at Δt = 0.001 and 0.002: no blow-ups; max|F| ≈ 45; max local density 5; ledger error ≈ 1e-12.
- The integrator residual R is systematically positive (≈ 2×10⁻⁴ kT per atom per step), scaling as about Δt^2.6. Amended the exp-002 entropy check (A1, before any run) to compare each driven run against its equilibrium twin.
- Found and fixed (oracle agent): a stale numba cache produced false "explosions"; the cache is now keyed by a source hash.

## 2026-12-19 02:00 — Oracle committed; exp-001 launched
- Oracle (Opus agent) done: 28/28 tests. Benchmark (12 threads): 1,600–2,000 steps/s at N = 2,000; 610 at N = 10,000. The serial reaction sweep is 43% of the step at N = 10k.
- Smoke run with a hot vent: ledger closes to 1e-12; vent visibly depleted (thermophoresis, as predicted in §5.2). Sample in lab/samples/.
- The agent's trial runs predict exp-001 fails check 3 (logit error about 50·Δt against a 30·Δt threshold; the extrapolation to Δt → 0 passes with χ²/dof 0.77) and check 4 (aggregate χ² statistic mis-specified). Running it exactly as preregistered anyway.
- Owner set the project to run autonomously for several days; self-paced loop active.

## 2026-12-19 02:30 — exp-001 attempt A1 FAILED (4/7) → integrator change
- 17 runs in 830 s. Passed: conservation, ledger (2.5e-13), no collapse, determinism.
- Failed:
  - Check 3: Euler bias, about 55·Δt; the Δt → 0 limit is exact.
  - Check 4: motion–reaction cycle currents that vanish about as Δt²; the statistic was also mis-specified.
  - Check 7: slow relaxation (coarsening) in 200-τ windows.
- No evidence of a law or bookkeeping bug. Details are in exp-001 deviation D1.
- Decision ADR-0012: Leimkuhler–Matthews integrator (spec v0.2.2): same cost, second-order invariant measure. Amendment A2 written before any v0.2.2 run. An Opus agent is implementing it and will launch the full A2 run.

## 2026-12-19 03:30 — LM integrator in; A2 running; engine started
- LM integrator implemented (37/37 tests). Set-A trial against Euler at Δt 0.001: logit error 0.010 vs 0.051; flux χ²/channel 1.13 (p 0.57) vs 2.1. Residual per step about 0.001 kT vs about 0.5 for Euler.
- Full exp-001 A2 run launched (detached, about 30 min).
- Amendment A2.1 (Holm correction for check 7) written before any A2 result. The preregistered 3-SE test would fail true equilibrium about 83% of the time across about 140 tests.
- Open watch item: the set-A flux excess at Δt 0.0005 (χ²/channel 1.97) is unexplained; check it in the full run.
- Started M4 phase 1 (Opus): Rust/wgpu engine, motion and forces on Metal, Philox bit-exact with the oracle, statistical validation against the oracle.

## 2026-12-19 04:15 — exp-001 A2: 6/7, stands as a fail; M2 closed with a caveat
- LM fixed the integrator problem: logit error 0.0097 (Euler 0.055); flux balance p 0.99 (set A), 0.04 (set B); ledger 9e-15.
- Check 7 failed on 1 of 153 tests: slow relaxation in one random chemistry (U falling 169 kT, one bond count drifting +11).
- ADR-0013: no more amendments; oracle accepted for equilibrium physics; twins mandatory; trend tests switch to OLS t(n−2) + Holm (the A2.1 bootstrap test proved miscalibrated, FWER 3.5%).
- exp-002 proceeds (its deviation D1).

## 2026-12-19 05:00 — Engine phase 1 validated
- Rust/wgpu engine (motion + forces) on Metal. Philox bit-exact; forces match the oracle to 1e-6; statistics match (U z = −0.04, g(r) χ²/dof 0.92); bit-identical replay on this device.
- Speed: 11,900 steps/s at 10⁴ atoms, 2,950 at 10⁵, 330 at 10⁶.
- ADR-0014: Metal fast-math makes cross-device bit-exactness impossible. Replay is exact per device; the oracle is the cross-platform reference; agreement is statistical.
- Next: engine phase 2, GPU reactions via spatial colouring (§10.3).

## 2026-12-19 06:30 — exp-002 results; spec v0.2.3
- 40 runs, clean. H1(a)/(b) pass 12/12: driving produces entropy beyond twins at 6–42 SE; the twins' Σ̇ is fully explained by the integrator residual.
- H1(c) FAILED (chemistry 102, 33% change at Δt/2). Cause: reaction attempts were per step, so kinetics ∝ 1/Δt. A spec flaw.
- Findings:
  - Driving raises bond turnover in 12/12 chemistries.
  - Clustering chemistries build dense rims outside the vents, beyond thermophoresis.
  - Organisation differences are small (1–10%) in 5/12.
  - Labels: 3 gas, 9 clusters, 0 gel, 0 compartments.
- ADR-0015 → v0.2.3: k_att = 100/τ, p_att = k_att·Δt (identical at Δt = 0.001). Preregistered exp-002b to re-test Δt invariance.
- Samples: 3 driven-universe videos on the dashboard (lab/samples/exp002-*.mp4) and a contact sheet of all 12.

## 2026-12-19 07:20 — Engine phase 2 validated (GPU reactions)
- Detailed balance on the GPU (TVD 0.004 against exact enumeration, across colour boundaries); statistical agreement with the oracle on set A and random chemistry 1; bit-identical replay.
- Speed: 3,600 full steps/s at 10⁴ atoms (about 6× the 12-thread oracle); 1,550 at 10⁵; 217 at 10⁶.
- Spec §10.5 clarified: order-independent integer atomics (sums) allowed.
- M4 (engine) phases 1–2 done. The GPU engine becomes the workhorse for Track B.

## 2026-12-19 08:00 — exp-002b passed; oracle at v0.2.3
- Δt invariance after ADR-0015: chemistry 101 is essentially exact (4%, 0.1%). Chemistry 102 passes with a real residual (17%, 9%) in this network-forming chemistry. Caveat: claims about network chemistries need a Δt/2 spot check.
- Oracle → v0.2.3 (k_att, p_att derived, ≤ 0.2 enforced); 40/40 tests; a new test confirms Break events per τ are Δt-invariant.

## 2026-12-19 08:40 — exp-003 running on the GPU
- 240 runs (120 chemistries × D/E), N = 10⁴, 7×10⁵ steps each, 4 concurrent engines (5.8k aggregate steps/s), ETA about 8 h. Runner status: engine/runs/exp003-runner.json. Analysis: `oracle/.venv/bin/python engine/tools/exp003.py analyze`.
- First 4 runs clean (ledger error 0). Trial: Σ̇ D−E z 12–14; twin Σ̇ explained by the integrator residual.
- Fixed before launch: engine ledger atoms_ok/bonds_ok were hard-coded to 1 in the phase-2 code; now real checks. Amendment A1 fixes the analysis interpretation choices before results.
- Do NOT rebuild the engine (cargo build/test) until exp-003 finishes: the runner launches target/release/ark-engine for every run.
- Owed after exp-003: run cargo test; regenerate the detailed-balance fixtures at p_att ≤ 0.2 and remove the engine's override exemption.

## 2026-12-19 09:30 — M3 detector; first compartment sighting; exp-004 preregistered
- Compartment detector (Opus agent): numba, read-only, torus-aware, 8-connected space with supercover walls, tracking. 109 tests. The 0.5σ spec grid seals some 1σ gaps, so 0.25σ is the default (ADR-0016).
- Scan of 36 final states (exp-002 plus the first exp-003 runs): **one real compartment**, exp-003-c1004-D. A closed 64-atom ring inside a 225-atom branched molecule encloses about 31σ² (0.25σ grid; about 39σ² to the wall centre line), with 14 atoms inside (types 0, 3, 5; G-test p = 0.002, unreliable at this size). No crossing bonds on its boundary. All other runs: none.
- Single snapshot: no lifetime yet. Preregistered exp-004 (chemistry 1004, D/E × 4 seeds, oracle CPU, bond snapshots) to test repeatability and persistence. My prediction (H2) is that it is transient.

## 2026-12-19 10:10 — exp-004 ready, launch waiting for the owner
- Oracle bond/position snapshots (`--snapshot-every`, engine layout); 150 tests pass. The exp-004 runner and analysis are built and pipeline-tested on synthetic planted rings.
- Analysis choices recorded as Amendment A1 before any run.
- The automated permission check blocked the agent's detached launch. Not worked around; waiting for the owner to run it (command in handoffs/CURRENT.md).

## 2026-12-19 03:59 — Timestamp correction; heartbeat
- **Correction:** the headings dated 2026-12-19 04:15, 05:00, 06:30, 07:20, 08:00, 08:40, 09:30 and 10:10 carry estimated times, not clock times. All of those events happened between about 01:00 and 03:50 EST on 2026-12-19, in the order listed. Authoritative times are in git commit timestamps. From now on, entries use the system clock.
- exp-003: 32/240 runs done, 0 failures, 31 runs/h, ETA about 10:35 EST. Dashboard up; 19 GB disk free.
- exp-004: still waiting for the owner to approve the launch.

## 2026-12-19 07:53 — exp-003 slowdown (about 06:45–07:52), recovered
- For about 70 min each engine run dropped from ~1,700 to ~65 steps/s (about 26× slower). The engines were waiting on the GPU (100% device utilization). Over the same period macOS background photo analysis (mediaanalysisd, a GPU client) ran at ~50% CPU; it is now idle and speed is back to 1,700 steps/s. The cause is likely, not proven.
- No effect on results: runs are deterministic, and nothing depends on wall-clock speed. It cost about 1 h of ETA (now ~11:40 EST).
- Mitigation: `caffeinate -dims -w <runner pid>` holds the Mac awake until the runner exits. Watch for a repeat; if it recurs, the owner can pause Photos library analysis.

## 2026-12-19 08:09 — exp-004 launched (owner approved); 24 h autonomy
- The owner said "continue, 24 hour autonomy". exp-004 is launched: 8 oracle runs, chemistry 1004, D/E × seeds 1–4, CPU, running alongside exp-003 on the GPU.

## 2026-12-19 09:28 — exp-004 result: compartments are common but momentary floc pockets
- Chemistry 1004, 8 runs: 209 compartment tracks across D and E, median lifetime 5 τ (one snapshot, the resolution limit), no longer track. Driving doesn't help (D > E in 1/4 pairs).
- They are voids inside dense bonded flocs, enclosed by one large branched molecule; not vesicles. The exp-003 sighting is this phenomenon.
- Next: compartment census over all exp-003 final states (once it finishes), then decide on a stricter compartment criterion and on v0.3 law candidates (ADR-0005: only with experimental evidence).

## 2026-12-19 11:38 — exp-003 (first random-chemistry map) result
- 240 GPU runs clean (168k invariant checks, 0 violations). Drive produces excess entropy in 120/120 chemistries.
- Classes: 10% gas, 90% clusters, 0% gel, identical with or without drive (P1 not held: the prior is cluster-heavy). Turnover up in 89% (P2 missed ≥ 90% narrowly). Some organisation measure shifts in 52–62% (P3 held under Holm). Largest-molecule size shifts in 12% (P4 not held).
- Compartment census: momentary pockets in 8 D / 4 E final states (max 146σ² in c1086-D); per exp-004 these are floc pockets.
- **Takeaway:** v0.2.3's drive is real but weak organisationally; nothing persistent emerges. This is the evidence base for deciding v0.3 law candidates (ADR-0005).

## 2026-12-19 11:57 — Engine housekeeping done; ADR-0017 proposed
- Engine: 16/16 tests pass, before and after. The p_att ≤ 0.2 bound now applies to overrides too (ADR-0015 complete). Detailed-balance fixtures run at p_att = 0.2 with 5× the sweeps and a stride of 5. TVDs stay within tolerance (pooled 0.004–0.005).
- Known margin: the single-cluster detailed-balance check gives TVD 0.019 against a tolerance of 0.02 at seed 1, and the oracle gives the identical value. Successive samples are correlated (expected TVD 0.008 for independent samples; seeds 1–7 average 0.015). Both are bit-exact replays, so the test isn't flaky; consider a larger stride if the tolerance is ever tightened.
- Research note on compartment ingredients → ADR-0017 (proposed): drawn bond bending stiffness + soft non-crossing bond segments. exp-005 is preregistered to decide it.

## 2026-12-19 12:43 — ADR-0017 implemented (flag, default off); exp-005 Part A failed → Amendment A1
- Oracle: `law_bend_noncross` flag. Flag off is bit-identical to v0.2.3; 168 tests pass (18 new: forces by finite differences, detailed balance by enumeration with the new terms, ledger, determinism).
- Part A (Track A probe): longest ring 36 τ < 50 τ → FAIL.
  - The 150° probe favoured rings too small for the detector (my design flaw), and large rings were opened by chain-end swaps.
  - The law-off twin made more and longer compartments (49 τ). At T = 1 bonds barely cross anyway (0.25 crossing pairs per snapshot without the law).
- Bending cusp at 180° inflates the integrator residual R 10–100×; booked; open point in ADR-0017.
- Amendment A1: one corrected Part A rerun (ψ₀ = 165°, G0s = 8). If it fails, ADR-0017 is not demonstrated and Part B is skipped.
- Throughput for a possible Part B: about 3.5–5 h on 8 CPU workers.

## 2026-12-19 12:50 — exp-005 Part A1 FAIL → ADR-0017 rejected; exp-006 preregistered
- A1 (ψ₀ = 165°, swaps slowed): no closed ring ever formed with the law on; stiff chains aligned into nematic bundles. R rose to 1.7 kT/τ per atom (cusp).
- Law-off twin: rings of ≥ 18 atoms stayed closed for about 100 τ (strong bonds B = −8, ε = 0), though the area-based tracker lost them.
- ADR-0017 → rejected (not demonstrated). Code kept behind a flag, default off. Spec stays v0.2.3.
- New lead, no new law: ring persistence may be a regime effect. exp-006 preregistered (24 chemistries × {s_B 1, 2} × {s_ε 1, 0}, area-free ring tracking).

## 2026-12-19 14:09 — exp-006: strong bonds alone don't make persistent rings (H1 0/24)
- 96 runs clean (28,896 checks, 0 violations; 176 tests pass). No condition had a ring of ≥ 18 atoms lasting ≥ 50 τ. Longest: 35 τ at s_B = 2, s_ε = 0.
- Doubling bond energy multiplies ring tracks 6–7× and gives every ring of ≥ 10 τ. Removing contact affinity *reduces* rings. Ring ends are real bond breaks (88–98%), not tracker artefacts.
- Random chemistries build branched polycyclic molecules mixing strong and weak bonds, so rings form often but break. The exp-005 long rings came from a single uniform valence-2 type at B = −8, which the prior can't reproduce.
- Preregistered consequence: no prior-revision ADR. The amphiphile/orientation route (research rank #2) is the next law candidate.

## 2026-12-19 14:48 — exp-007: Cooke-like trimers make micelles, not vesicles
- 12 runs clean (6,012 checks; reactions truly off; 181 tests pass). Every arm is a fluid of small 2D micelles (3–15 trimers). There are no bilayer sheets and no head-lined lumens; enclosed regions are momentary voids between touching micelles.
- Bending (κ = 10, ψ₀ = π) raises order 0.09 → 0.15 but does not change the morphology.
- Predictions: bending-off held (0 vesicles); bending-on failed (predicted ≥ 1).
- Diagnosis (agent, plausible physics): θ_H = π/2 gives head–head repulsion out to 2σ, so the trimers are cone-shaped and favour micelles. One design point is falsified, not the route.
- Before writing an orientation-law ADR: exp-007b preregistered (neutral heads θ_H = 3π/4, plus a pre-assembled vesicle stability test).

## 2026-12-19 15:25 — exp-007b: v0.2.3 cannot even hold a pre-built vesicle
- 8 pre-built bilayer vesicles (θ_H = π/2 or 3π/4, bending off/on) lost their head-lined lumen at once (survival 0 τ). The ring dissolved into micelles within about 10 τ.
- Neutral-head random starts: micelles only, no bilayer fragments. 182 tests pass; 6,012 checks, 0 violations.
- The exp-007 "cone shape" diagnosis is overturned. The new hypothesis is that the attraction is too weak: ε ≤ 1.5 kT can't keep two ordered leaflets at T = 1. That is a §9 constant (ε₀), not a missing law.
- **Decision (recorded as a deviation from exp-007b's "next ADR" consequence):** run a cheaper discriminating test first. exp-007c: the same pre-built vesicle at s_ε = 2 and 3. Reason: ADR-0005 favours a constant over a new law, and an orientation law with ε ≤ 1.5 kT could fail for the same reason.

## 2026-12-19 15:52 — exp-007c: stronger attraction makes real bilayers, but 2D rings still open into micelles
- s_ε = 2: the pre-built vesicle keeps a true bilayer (thickness about 4.2σ, radial order 0.8–0.9), but a pore opens in 2–15 τ, then strip → micelles over 100–250 τ. s_ε = 3: core collapse (up to 17 neighbours within 1σ), so those arms are void.
- 4,008 checks, 0 violations.
- **Hypothesis (to verify): a 2D geometric limit.** A 2D bilayer has only point edges (two end caps), so closing a ring saves almost nothing while costing bending energy. Micelles win for short amphiphiles at any usable ε. If true, an orientation (Janus) law would not change this, so the preregistered "orientation ADR next" is put on hold pending a literature check.
- **Strongest lead so far for 2D compartments:** covalent rings (exp-005 law-off twins; single-type valence-2, strong bonds, rings closed about 100 τ). That is a chemistry and prior question, not a new law.

## 2026-12-19 15:54 — ADR-0018: 2D compartment strategy; exp-008 preregistered
- Literature: 2D strip edge = two caps (O(1)) vs bending O(1/R), so 2D amphiphile vesicles are not downhill. This matches exp-007/b/c. The orientation law is deferred.
- Routes without new laws:
  - (1) covalent rings, governed by τ_ring ≈ e^{|B_min|+G₀}/(k n); the current prior gives about 6 τ for n = 20, which explains exp-006;
  - (2) condensates, under a strict anti-goalpost rule (interior chemistry must differ and persist).
- exp-008 tests the ring-lifetime scaling law before any prior change.

## 2026-12-19 16:16 — exp-008 PASS: ring lifetime τ ≈ e^{|B|+G₀}/(2 k n)
- 12 conditions × 40 pre-built rings: slope 1.003 ± 0.041 (prediction 1). Doubling n halves τ (geometric-mean ratio 2.20). k ≈ 38 per bond per τ.
- The factor-2 prefactor is explained post hoc by released spring strain (parameter-free prediction inside the 95% CI in 10/12 conditions).
- Design rule: n = 20 needs |B_min| + G₀ ≳ 12 kT for 100 τ, ≳ 14 kT for 1000 τ. The §3.5 prior caps |B| at 4 (so ≤ 8 kT with G₀ = 4), which explains exp-006.
- 183 tests pass; 4,812 checks, 0 violations.

## 2026-12-19 20:38 EST — Owner asks for more strategy; ADR-0020; docs/STRATEGY.md
- Owner: be more strategic and efficient, target what we actually want, put more thought into processes, and have an Ember agent check every major decision.
- Wrote docs/STRATEGY.md:
  - Diagnosis: the hot-vent drive (exp-003 median Break ratio 1.07, no class changes) is the likely bottleneck, ahead of compartments.
  - New ranked queue: exp-009 decision → exp-010 "drive reach" reanalysis of saved exp-003 states (≈0 compute) → drive geometry or energy-carrier law depending on the result.
  - Compartment work pauses after exp-009.
- ADR-0020: every major decision gets an Ember review before adoption. The experiment template gains "decision informed", an outcome→action table, a compute budget, and a pilot/stopping rule.
- Ember review of the strategy itself was launched (→ docs/reviews/2026-12-19-strategy.md).
- Efficiency note: the GPU sat idle during exp-009's CPU sweep. From now on, screening runs on the engine and verification on the oracle.
- 20:50 Ember strategy review: **agree with changes** (docs/reviews/2026-12-19-strategy.md). Applied all of it:
  - exp-010 split into 010a (reanalysis, density-normalised, with prior-subgroup analysis) and 010b (GPU time series plus reactions-off control, only if 010a is ambiguous);
  - exp-011 split into 011a (geometry, no law) and 011b (T(x,t), with an ADR);
  - ADR-0020 gains a 30-minute time limit (reversible decisions only) and a fixed reviewer checklist;
  - the experiment count was fixed (eight, not seven).
- Checked: the 5.3 GB of saved runs is real (`du -sh runs`). exp-003 has a single final snapshot per run.

## 2026-12-19 20:50 EST — exp-009 result
- 192 runs, 4 h 25 min, 115,392 invariant checks with 0 violations.
- Ring-persistent fraction by arm:
  - base 0/48;
  - G 0/48;
  - B 1/48;
  - BG 3/48 (Wilson 95% upper bound 16.8%).
- Every arm clears the turnover floor, and no arm reaches 20%. Under the preregistered rule, ADR-0019 is rejected.
- Post-hoc finding: Swaps make up 45–64% of bond-breaking events. A ring lasting 100 τ needs bonds about 3–5 kT stronger or slower than the median bond, and scaling every bond together does not create that contrast.
- Following ADR-0020, the decision waits for an Ember review (→ docs/reviews/2026-12-19-exp-009.md) before it is adopted.
- 20:52 Ember review of exp-009 agrees: the rule was applied correctly; the reviewer recomputed the numbers from result.json. **ADR-0019 rejected; spec stays v0.2.3.**
  - The reviewer proposed one more run that suppresses Swap. I declined it under the value-of-information gate: we would not slow Swap, because it is the energy-coupling move that metabolism needs, so every outcome leads to the same action.
  - Covalent-ring route parked (kill rule: exp-004, 006, 009). The engine port of the ring tracker is dropped.

## 2026-12-19 20:57 EST — exp-010a preregistered and reviewed
- An Opus agent drafted the preregistration plus `oracle/ark_oracle/reach.py` (observation-only), `oracle/scripts/exp010a.py`, and 5 tests. No results were seen.
- Ember review: **agree with changes**. Applied R1, so gate G2 now takes the minimum over O1 and O2.
  - R2: clarified the pilot wording.
  - R3: the scratch path. The selftest already used tempfile, so only the doc example changed.
  - Reach tests pass 5/5; the selftest passes.
- Next: pilot (12 chemistries, diagnostics only), then the full analysis, which takes about 10 min on the CPU.
- 20:58 exp-010a ran (pilot passed; full run 10 s). **Row 1: gate G1 failed narrowly.** The sham contrast for O1 has 99% CI [−0.0116, −0.0007].
  - Not interpreted; profiles not viewed.
  - The sham null cannot separate an artefact from a real long-range drive effect, so the preregistered fallback applies: → exp-010b (GPU time series of event positions plus a reactions-off control).
  - The GPU has been idle, so 010b uses otherwise wasted compute.

## 2026-12-19 21:09 EST — Dashboard redesign (owner request)
- A Fable agent rebuilt tools/dashboard:
  - left navigation with views for Overview, Strategy, Experiments, Runs, Samples, Decisions, Lab log, Tests, Commits and Documents;
  - calm typography, one accent colour, dark mode;
  - new read-only API fields for strategy, reviews, docs and run groups.
- /api/state shrank from 2.3 MB to about 115 KB and now answers 304 when nothing changed.
- Fixed how experiment status and ids are read: exp-007b and 007c are now separate.
- Verified in a browser at 1440 px with 0 console errors. Server restarted on 8420.
- Full oracle suite: 189 passed.

## 2026-12-19 21:32 EST — exp-010b preregistered (GPU, direct reach)
- An Opus agent added an observation-only histogram of reaction events by distance from the nearest vent to the engine.
  - It uses integer atomics, written into a buffer tail that no kernel reads.
  - Test `rxn_hist_observation_only` shows bit-identical state with it on and off. GPU suite 14/14.
- Preregistration:
  - primary observable: net nominal bond-energy flux against distance;
  - the E twin is an exact null;
  - a K0 diffusion–relaxation fit gives ℓ;
  - thresholds ℓ_S 4.7σ, ℓ_L 9.4σ, ℓ_P 18.7σ;
  - a 6-row table with one extension and then a default action.
- The observable was switched after a noise calibration on c1001. c1001 is outside the selected set, and the switch is disclosed.
- Ember review: agree with changes. R1 (E-twin wording), R2 (ℓ = 0 bias for undetected sources) and R3 (M not required) were applied, and the quick selftest passes.
- Budget about 1.5 GPU-hours.

## 2026-12-19 21:36 EST — Owner grants multi-day autonomy
- Owner: "you have the next few days". Handoff rewritten (archived as handoffs/archive/2026-12-19-1555.md). The exp-010b pilot is running on the GPU.
- 21:37 exp-010b pilot passed: source z 9.47 (c1111) and 9.31 (c1075), both above 5, so the window stays at 300 τ. E baseline ≈ 0. Main set and long runs launched together on the GPU.
- 21:40 Citation check by Ember (docs/research/2026-12-19-citation-check.md): every flagged item was opened at its primary page. 0 fabricated, 3 corrected (PNAS 2017 authors, the Sciortino venue, the Zhang–Glotzer DOI), 3 with overstated framing. Notes were added at the top of both research files. The ACS and APS pages sat behind auth walls and were confirmed through publisher redirect metadata.

## 2026-12-19 23:10 EST — exp-010b result: short reach (row 5)
- Main 36/36 and long 4/4 runs done, with no failures. `analyze` took 6 s.
- G1 passes: E twin z = 0.38 and 1.11. Source detected in 12/12 chemistries.
- **Median ℓ = 0.81σ [0.72, 0.95]**, with every chemistry < 1.6σ (gas chemistries on the 0.5σ grid floor). Release is a spike within 2σ of the vent edge.
- Row 5 → exp-012 (energy carrier). The prediction was ℓ 1.5–4σ; the reach is shorter than that.
- The long-run modifier triggered (c1015 mean_size z = −3.94) on a negligible change (0.023 → −0.005). It is applied as written; the TEMPLATE now asks for effect-size floors.
- Ember review: agree with changes. R1 (grid floor) and R2 (modifier magnitude) were applied as Deviations D1 and D2. The optional advice to relax the modifier was declined (post hoc).
- Post-hoc reading: the reach is set by G₀ = 4, since an energy-holding bond relaxes in about 1 τ.
- STRATEGY updated:
  - exp-011a parked: geometry can't help when ℓ ≈ 0.8σ.
  - exp-012 next, comparing (a) higher barriers plus stronger catalysis (no new law) with (b) an excited-state law, in ADR-0021.

## 2026-12-19 23:28 EST — ADR-0021 proposed; exp-012a preregistered, pilot launched
- ADR-0021 (energy carrier) proposes:
  - option (a), kinetic stability with no new law: raise G₀/G₀ₛ to 8/7, with κ₀ 7 (A8) or 3 (B8);
  - option (b), an excited-state law, if (a) fails.
- exp-012a measures ℓ per arm with the exp-010b pipeline. My prediction is row 4 (reject (a)): exp-009 showed that catalysis saturation dilutes barrier increases.
- Ember review: agree with changes. R1–R4 applied (Stage 2 timing, v0.2.3/v0.2.4 labelling, tie-break, exp-009 numbers). exp-011a now has an explicit unpark criterion.
- An Opus agent built `engine/tools/exp012a.py`.
  - Precheck: overrides recorded; λ exact; base override hash-identical.
  - Selftest: 64/64.
  - The exp010b refactor reproduces exp-010b exactly; I re-verified this myself.
- Committed 1c692ae. Pilot (1111 and 1075 × A8 and B8) launched on the GPU at 23:28.

## 2026-12-20 01:20 EST — exp-012a result: constants route rejected (row 4)
- Pilot: the B8 stopping rule doubled its window to 600 τ (D1, committed before main). Main: A8 24/24, B8 24/24.
- A8 (G₀ 8, κ₀ 7): ℓ = 0.72σ [0.50, 1.79]. B8 (G₀ 8, κ₀ 3): ℓ = 2.23σ [1.59, 3.60]. Both arms passed G1 with sources detected in 12/12.
- Row 4: ADR-0021 option (a) is rejected, and the excited-state law is shown to be needed. All my predictions held.
- Key fact: per-chemistry ℓ ratio vs base is 0.97 for A8 and 3.2 for B8. Catalysis, not the bare barrier, limits carrier lifetime. So ADR-0022 must make decay immune to catalysis (R-x1).
- Ember review: agree, with no changes.

## 2026-12-20 01:50 EST — ADR-0022 proposed (excited-state carrier, spec v0.3 draft)
- Law design:
  - Per-atom state e ∈ {0,1} with a drawn E*_t (CHEM group 4).
  - A separate excitation channel. Uncatalysed flips (G_x = 8) give τ_x ≈ 60 τ and ℓ_free ≈ 7.7σ.
  - Coupled Form/Break spends or makes excitation, with its barrier lowered only by the single best catalyst (Λ̂ = max).
  - p_x = 0 nests v0.2.3 exactly.
- Ember review, 2 rounds: agree with changes.
  - Detailed balance was verified by exact enumeration of a 2-atom kernel.
  - R1 found a catalysed decay loop (coupled Form followed by plain Break, with Λ-sum saturation). Fixed with the max-catalyst rule; the residual loss counts as use and is measured.
  - R2–R5 applied. I also found and fixed a purpose-id collision (BEND = 10), so the new ids are 11–15.
- Committed 38c28db. An Opus agent is implementing it in the oracle with validation tests (nesting, enumeration DB, dead universe, flip and catalysed-loss rates, ledger cycles).

## 2026-12-20 02:19 EST — ADR-0022 implemented (oracle + engine), amendment A1, exp-012b drafted
- Oracle: commit 8a53b81, then review fixes in eb6e491.
  - Oracle-level Ember review: accept with changes.
  - R3: an independent plain-Python reference reproduces all 4064 enumerated transitions to 1e-15. A negative control catches 4 deliberate errors.
  - The 4c rate shortfall was an exposure artefact; the exact test agrees to 0.2%.
  - Suite: 215 passed.
- Engine port (eb6e491).
  - Law off is hash-identical to the pre-port build.
  - Dead-universe fractions are correct, flip decay is unaffected by catalysts, and oracle agreement has worst |z| 0.87.
  - Excitation histogram is observation-only. GPU suite: 20 passed.
  - About 30% slower with the law on.
- exp-012b (Track A carrier proof) drafted. Ember review: agree with changes.
  - Key finding: the R-x2 estimate ignored coupled loss, so at G_x = 8 a used carrier reaches only about 3σ.
  - → **ADR-0022 amendment A1: G_x = 10**, set before any data. Re-reviewed: accepted. Predicted τ_eff ≈ 71 τ and ℓ ≈ 8σ with 20% catalysts.
  - Committed 75f0748. Tests pass at the new default.
- An Opus agent is building `engine/tools/exp012b.py`. The preregistration is committed with it, then the pilot runs.

## 2026-12-20 03:48 — exp-012b done; ADR-0022 accepted with limits → spec v0.3
- **Pilot:** source z = 24.7, so the window stays at 600 τ. Main set: 12/12 runs, no failures.
- **Preregistered result: row 3a.**
  - Total-H reach is ℓ = 0.65σ, but √(D_X·τ_eff) = 8.1σ (τ_eff = 101 τ, D_X = 0.65).
  - Cause: two-channel misspecification. Bond relaxation is 78% of the source and stays at the vent edge.
- **D1 (defined in 38af0c7, before computing):**
  - Carrier channel ℓ_x = 7.10σ [6.42, 7.84].
  - Excess excited fraction λ = 7.42σ.
  - P_far = 0.15 [0.09, 0.22].
- **Ember acceptance review:** accept with limits.
  - My R3 change was accepted in round 2. The reviewer's stable-product design is impossible, because catalysis is symmetric, so use was measured from existing data instead.
- **D2 (defined in ac59eeb, before computing):** use flux beyond 4.7σ is 4.41e-5 per X per τ [3.56, 5.34]e-5; the null twin gives 0. Use is detected at distance; the product is not stored.
- Wrote docs/spec/spec-v0.3.md. ADR-0022 status updated.
- **Next:** exp-012c, Track B on v0.3 at ≥ 5000 τ, pilot first.

## 2026-12-20 04:13 — exp-012c preregistered; pilot running
- **exp-012c (Track B on v0.3), commit e0b63ea.**
  - 8 drawn chemistries, 2 per stratum.
  - Arms: D (law on); D0 (law off, with common random numbers); E (pilots only).
  - 4300 τ past exp-003's 700 τ states, for a total age of 5000 τ.
- Ember prereg review: agree with changes, R1–R7 applied.
  - R1 caught that 1015 is T2, not T3.
  - R4 added composition-standardised organisation metrics and 10 paired late blocks.
- Runner exp012c.py: selftest 25/25. Smoke: p_x = 0 is bit-identical to v0.2.3.
  - Throughput is 4590 steps/s aggregate, giving a 4.7 h total (> 4 h reason recorded).
- Pilot launched 04:07: 1109 and 1015 × D, E, D0 rerun; about 1.8 h.
- **lab/tests.json regenerated:**
  - 215 passed. The full oracle suite was run in 4 parallel chunks via the new ARK_TEST_REPORT override in conftest.
  - Wall time 5 min, against about 15 min serial.

## 2026-12-20 09:51 — exp-012c done: row 5, "drive without organisation at 5000 τ"
- **Pilot (05:55–06:43).** G1 failed on 1 of 6 sub-tests: 1109 E vent uptake, z −2.59.
  - D1 debug: the translated-vent runs are bit-identical, and the placebo RMS z of 1.54 reads as "chance".
  - The Ember D1 review led to D2: 400 τ blocks for reach and use, and the use-flux G1 made descriptive.
  - Under D2 the H_x G1 passes in both pilots.
- **Main set.** 12 runs from 06:43 to 09:39, no failures, ledger error 0.0 everywhere. Analysis took 53 s (commit 440b922).
- **Reach.** Weighted median ℓ_x is 9.77σ [8.49, 11.01]. All 8 chemistries are 8–12σ, so Track B reach exceeds Track A's 7.1σ.
- **Use.** P_far(H_x) is 0.14 [0.10, 0.20]. U_far is 1.0e-5 [0.71, 1.44]e-5 per atom per τ, > 0 in 8/8.
- **Organisation: 0/8.**
  - Far-zone O1 Δ is −0.5% to +0.15%; O3 is ±0.2%. The detectable size was 0.1–1.4%, so the null is well powered.
  - O2 is underpowered in 1015, 1024 and 1042.
  - Vent zone, descriptive only: 1015 O3 +7.2% (z 4.0).
- **Ember result review: accept row 5 with caveats** (docs/reviews/2026-12-20-exp-012c-result.md). R1–R5 are applied in the README Result.
  - Two reviewer numbers were corrected against result.json: the O1 Δ range, and the O2 power for 1015, 1024 and 1042.
- **Prediction scorecard.** Row 5 was predicted at 70%. Reach was predicted at 8σ and came out 9.8σ. U_far was predicted at 1e-5 to 1e-4 and came out at the low end.
- **Row 5 action.** STRATEGY gets the storage diagnosis. The condensate detector is not built, and exp-011a stays queued.
  - The storage design question is written: docs/research/2026-12-20-storage-design-question.md.
  - Options: A, drawn per-pair G₀; B, A plus max-catalyst; C, bond excitation; D, stop and map. Plus a cheap Λ reanalysis of the saved snapshots to choose between A and B.
  - Next: an Ember review of that question.

## 2026-12-20 10:05 — Storage question reviewed; exp-012d Λ census: row 3
- **Storage design question** (docs/research/2026-12-20-storage-design-question.md). Ember: agree with changes.
  - Structural claim confirmed: uphill products break over ≤ G₀ = 4, giving about 1–3 τ. Storage needs about 10 kT.
  - Option F added: Λ capped at κ₀.
- **exp-012d** (a reanalysis of the exp-012c snapshots) was preregistered in cd9106d. Prereg review: agree with fixes, R1–R4 applied (1ae16d2).
  - Tool exp012d.py: selftest 49/49 (d8f426a). Analyze took 11 s.
- **Result: row 3.** P (weighted median of the far bonded-pair p90 of Λ) is 3.58 [2.90, 5.57], which straddles κ₀. The candidate-pair row is the same.
  - Λ is heavy-tailed: the median is ≈ 0, 3–29% are ≥ κ₀, and 0.5–8% are ≥ 2κ₀.
  - Clamping is set by type alignment, not density. The law-off arm is the same.
- **Next:** draft ADR-0023 (drawn per-pair G₀), with A and F as the two arms of a Track A storage proof, then an Ember review.
  - The ADR review also covers exp-012d's interpretation, because the row itself is mechanical.

## 2026-12-20 11:39 — ADR-0023 kinetic locks: oracle and engine ported; exp-012e running
- **ADR-0023, proposed** (5a30ab9). Ember design review: agree with changes, R1–R7 applied (96aaa6b).
  - The arm A leak in the catalyst tail is documented.
  - E* < B does not store.
  - "Stores" is defined, the attempt rates are corrected, and tests M1–M10 are added.
- **Oracle** (62d9d04): 35 new tests, 250/250. G₁ = 0 is bit-identical to v0.3.
  - Notes: arm F slows unlocked pairs too, so exp-012e is 2×2. The coupled attempt rate is half the plain rate.
- **Engine** (ed27473): GPU suite 26/26. Nesting is hash-identical. The barriers are exact. M8 hazards are within 2.5σ. Oracle agreement: worst |z| 1.47. The lock has no throughput cost.
- **exp-012e** (Track A storage proof), preregistered 36fb2b6. Ember prereg review: agree with fixes (c885cd1).
  - R5 was modified: migration is not decay.
  - The R3 floor was fixed before running (a7ea570).
  - Decisive f_C 0.04 is matched to exp-012d's Track B tail, giving P(Λ ≥ 2κ₀) = 0.018.
- Tool exp012e.py: selftest 60/60. In the smoke, nesting is bit-identical and far plain X–A Forms drop from 7342 to 2 under the lock.
  - D1 applied the preregistered budget fallback (the crowd set goes from 8 to 4 runs; 22 runs, about 3.5 h).
- **Pilot passed** the stop rule: 43 (A) and 71 (F) far coupled X–A Forms in 500 τ. The ledger is ok.
- The main, crowd and control sets were launched at 11:38 as one detached chain, expected to finish around 14:50. The log is runs/exp-012e-chain.log.

## 2026-12-20 15:30 — exp-012e done: row 2, ADR-0023 accepted (arm A) → spec v0.4
- The chain finished with 22/22 runs and no failures (main 14:05, crowd 14:42, control 15:02).
- `exp012e.py analyze` gives **row 2**. All row 1 checks pass: exact ledger in every run, E-gradient |z| < 3, nesting smoke identical.
  - Persistence S(100): A 0.813 [0.806, 0.820], F 0.859 [0.851, 0.868].
  - Δ (difference of differences against the G₁ = 0 twin, per far X): A 0.031 (z 11.3), F 0.050 (z 12.2). The floor was 0.0018.
  - R2a: the E9 stock drifts +13% / +21%, but the last-500 τ Δ passes (z 6.1 / 6.4).
  - R2b: far coupled flux 5.6e-5 / 6.1e-5 per X per τ, CI excludes 0; coupled share of far births 0.49 / 0.69.
- **Descriptive sets.** Crowd (20% C): A 0.058 fails, F 0.671 stores, confirming ADR R1. E* < B control: S 0.632, D − E 0.0085 (z 6.9).
  - The control contradicts the ADR R2 heading ("does not store") but fits R2's own lifetime arithmetic, 44–2200 τ annealed over the census, ≈ 0.7.
  - The analyzer label "≈ 0.01" was corrected (D2; label only, re-analysed, no number changed).
- **Ember result review: accept row 2 with changes, R1–R4** (docs/reviews/2026-12-20-exp-012e-result.md). I checked the reviewer's fluxes and KM values against result.json.
- **ADR-0023 accepted with arm A.** Spec v0.4 written (docs/spec/spec-v0.4.md). DECISIONS and STRATEGY updated; status.json milestone B6 is done, B7 (exp-013) is next.
- **Next:** exp-013, Track B on v0.4. First screen drawn seeds from the tables for storage-capable pairs.

## 2026-12-20 16:20 — exp-013 (Track B on v0.4) preregistered, amended, pilot running
- **Table screen:** 26 of exp-003's 120 drawn chemistries (seeds 1001–1120) have a storage-capable pair: ΔG ≥ 6, B ≥ 1.5, max E* ≥ B, both types ≥ 8%. This is a Track B map entry from the tables alone.
- **Prereg** 570885e: 2×2 lock × drive per chemistry, 6 chemistries, 3000 τ, difference of differences per far scarce atom.
  - Ember review: agree with fixes, R1–R5 (054a497). The O1/O3 decision versions exclude the storage pairs' bonds, and the organisation floor is 0.02.
- **Tool** exp013.py: selftest 142/142; GPU smoke on c1003 14/14. G₁ = 0 is bit-identical to lock-off. The exported ΔG equals the oracle's. Primary-pair plain Forms: 7 in D9 against 346 in D0.
- **The tool build found my errors**, fixed before any run:
  - A2: exp-003 seeds are 1001–1120, not 1000–1119 (seed 1000 has no start state). Frozen bonds need an autocorrelation-corrected z. Floors are now in bonds (≥ 10). The gradient check needs ≥ 5 bonds.
  - Ember review of A2: F1–F4 adopted as A3, including three null modes.
  - A4: Monte Carlo shows the corrected z is still anti-conservative at 15 blocks (0.04 against 2.3e-4 at ρ = 0.9). So the bond floors are the primary guard, and every storing chemistry gets a seed-2 replicate confirmation.
- **Spec label:** arm A lock-on runs are now labelled "v0.4" (16caa7d). Oracle lock and excitation tests 61 pass; GPU kinetic_lock 6/6.
- **Pilot** (1003, 1007; 8 runs) launched at 16:19, about 1.5 h. Log: runs/exp-013-pilot.stdout. Then `analyze --pilot` and the stop rule.

## 2026-12-21 01:00 — exp-013 done: row 5, storage does not carry over to drawn chemistry
- **Pilot (8 runs).** The c1007 runs were rejected by an over-strict E\* check. The cause was a 1-ULP JSON parse difference; the f32 values were identical. The check was fixed and the runs were marked done in place (D1, 29769d3).
  - The stop rule did not fire: far coupled Forms were 15 and 63.
  - Power note D2: the minimum detectable Δ is 2–6 bonds, below the 10-bond floor.
- **Main set:** 16/16 runs, no failures, 20:44–00:27. `analyze`: row 1 checks pass. **Row 5: 0/6 store**, and no chemistry shows an organisation effect.
  - The largest excesses are about 4 bonds (1011, 1034), null mode iii. The other four chemistries are mode ii, sparse.
- **Diagnosis.**
  - Locks persist bond by bond: S(100) is 0.33–0.78, against 0 at G₁ = 0.
  - But only 1–4% of far atoms are energised, so coupled Forms are 4–63 per 1500 τ.
  - Detailed balance cuts plain Forms 10²–10⁴×, so the far stock freezes rather than grows.
  - In short, storage is supply-limited, not lifetime-limited.
- **Ember result review: accept row 5 with changes, R1–R5** (docs/reviews/2026-12-21-exp-013-result.md). All five were applied. I checked the reviewer's numbers against result.json.
- STRATEGY, ADR-0023 outcome and status.json updated (B7 done, B8 next).
- **Next:** ADR-0024, the energy supply design question.

## 2026-12-21 01:35 — ADR-0024 light proposed, reviewed, implemented; exp-014 pilot running
- **ADR-0024 (light), proposed.** The §6.7 Flip move is accepted and booked at a uniform T_L = T_v = 3, a two-temperature drive everywhere.
  - Ember: agree with changes, R1–R8 applied.
  - Lead correction to R4: branching per excitation is about 1%, but the coupled-Form *rate* scales with the excited fraction, an expected 5–15× far from the vents.
- **Implementation** (Opus agent; 54999bd):
  - oracle 263 tests pass (13 new); GPU 29 pass (3 new);
  - light off is v0.4 bit for bit, including accumulators;
  - light on costs −1.7% throughput.
  - I reran the light, excitation and lock tests, the GPU light tests and the exp013 selftest: all pass.
- **exp-014 preregistered** (04e981f): light × lock on exp-013's six chemistries; the light-off arms are exp-013's D9/D0 runs.
  - Ember prereg review: agree with fixes, F1–F7 → A1.
  - Tool exp014.py: selftest 108/108. Smoke: light off reproduces exp-013-c1003-D9 bit for bit; light-on ledgers close; the T_L = 1 equilibrium smoke passes. Findings recorded as A2 (dfaa63e).
- **Pilot** (1003, 1007; L9 and L0) launched at 01:32, about 1 h. Log: runs/exp-014-pilot.stdout. Next: `exp014.py analyze --pilot`, the stop rule, then `run --set main --jobs 4`.

## 2026-12-21 02:33 — exp-014 pilot passes; main set launched
- Pilot: 4/4 runs done (1003 and 1007, L9 and L0). Stop rule not fired.
- Far excited fraction is 6.6–14× the light-off value, matching p* exactly.
- Far coupled Forms are 8–11× higher with light on.
- Ledgers close; power is fine (min detectable Δ is 5 bonds, under the 10-bond floor).
- Main set (8 runs, the other 4 chemistries) launched at 02:33, about 2 h. Log: runs/exp-014-main.stdout.
- Next: `exp014.py analyze`, then seed-2 for storing chemistries.

## 2026-12-21 04:34 — exp-014 main done; seed-2 for 1034 launched
- Main set: 8/8 runs done. All row-1 checks pass.
- Seed-1 storage, Δ in far primary-pair bonds (bonds with light on, G₁ = 9 → light off):

  | Chem | Δ bonds | z | Last 500 τ | Outcome |
  |---|---|---|---|---|
  | 1034 | +47.5 | 3.72 | 46 | **stores** |
  | 1003 | +11.3 | 3.87 | 9.4 | fails last-500 floor |
  | 1011 | +14.1 | 3.20 | — | fails z |
  | 1007 | +4.7 | — | — | |
  | 1016 | +0.9 | — | — | sparse |
  | 1029 | +0.2 | — | — | sparse |

- Every effect is positive and sits in the lock arm (X0 ≈ 0). Light lifts far stocks 2–4× in the lock arm (1003: 4.6→16.4; 1011: 11→25; 1034: 40→87).
- No chemistry organises.
- Provisional row 5 (≤ 1 store), whatever the replicate shows. Seed-2 of 1034 (4 runs, about 1 h) runs anyway, because the prereg requires it for "stores". Whether one chemistry truly stores shapes the diagnosis.

## 2026-12-21 06:30 — exp-014 done (row 5); ADR-0024 not accepted as is; ADR-0025 proposed
- **Seed-2 replicate of 1034 confirms** (+41.0 bonds, same sign, floors pass). The final decision is row 5: 1/6 store.
- **Ember result review:** accept row 5 with changes R1–R5. All applied to the README (secondary pairs, near-miss distances, dissipation, wording, row-1 audit numbers).
- **Stock is at steady state.** The 1034 L9 stock is flat over 1500–3000 τ, so longer runs would not grow it.
- **Zero-compute finding.** The three storers' pairs are not self-catalysed: λ_self ≤ 0.5, §6.3 Λ at pair bonds 0.2–1.7. The three non-storers' pairs are (λ_self 2.3–3.0, Λ 3.4–5.7, S(100) ≤ 0.06). This is ADR-0023 limit R1 (crowd leak) in drawn chemistry.
  - Screen of seeds 1000–1399: 88/400 storage-capable, 20/400 with a self-catalysed storage pair.
- **ADR-0025 proposed:** arm F (min(Λ, κ₀)), already implemented. Ember design review running.

## 2026-12-21 06:16 — ADR-0025 reviewed; exp-015 preregistered, built, pilot launched
- **ADR-0025 review:** agree with changes R1–R7, applied.
  - The within-chemistry check supports the mechanism in 1007. Survival per 10 τ falls with local Λ (0.75 → 0.01), while 1034 is flat (0.94).
  - Confound: every self-catalysed chemistry has a saturated partner (0.48–0.97).
- **exp-015 prereg review:** agree with fixes F1–F8, applied as A1. Tool built (exp015.py, 0699151, selftest 98/98, smoke pass); smoke findings recorded as A2.
- **Pilot** (1007 and 1099, F9 and F0) launched at 06:16, about 1 h. Stop rule: F9 far S(100) ≤ 0.15 in both.

## 2026-12-21 07:20 — exp-015 pilot passes; main set running

The stop rule did not fire. 1007 far S(100) is 0.47 under F9 against 0.06 under A9; 1099 is 0.09. Ledgers are clean. The main set (16 runs, about 4 h) was launched at 07:16 at 3f460ad. The pilot record is in the README Deviations.

## 2026-12-21 13:50 — exp-015 done: row 3; ADR-0025 accepted under light

The seed-2 replicates (12/12) confirm all three seed-1 storers: 1007 +41.8, 1016 +16.3, 1043 +19.3 bonds. The Ember result review agreed with changes R1–R6: R1–R3, R5 and R6 were applied, and R4 was declined because "max" is untested and differs materially in weak-catalyst crowds. ADR-0025 is accepted for the light background (v0.6-draft-FL). The first drawn feedback loop with storage now exists. Next: the organisation study (zero runs, confirmatory on seed 2), and the no-light gate running in parallel on the GPU.

## 2026-12-21 14:20 — exp-016 prereg; exploratory clumping

exp-016 (the no-light F gate) is preregistered, and the Ember review gave F1–F6; they are applied as A2, with F1 and F4 in part. An Opus agent is building engine/tools/exp016.py. Exploratory, on seed 1: stored pair bonds are not clumped beyond their scarce atoms (C 0.3–1.0), and the stock is about 0.5% of far atoms. A confirmatory organisation test is likely null at this size; the next design question is the stock size (STRATEGY note).

## 2026-12-21 15:55 — session restarted; exp-016 interim; stock budget

The session restarted at about 15:30. The exp-016 main runs survived; the dashboard and the loop timer did not, and both were restarted. Interim (runs/exp-016-interim, not a decision): 1007 (+2.3 bonds, z 2.0) and 1016 (+0.7, z 1.7) do not store without light, so row 2 is already impossible; 1043 decides between rows 3 and 4. The stock budget from exp-015 shows that in 1016 and 1043 about 80% of losses are the light-coupled Break, the reverse of the making reaction (STRATEGY note). Corrected the O1 valence estimate in STRATEGY.

## 2026-12-21 16:23 — exp-016 row 4, spec v0.6 adopted, exp-017 null, exp-018 drafted

exp-016: 0 of 3 storers store without light. The Ember result review agreed with changes; spec v0.6 = v0.4 + cap + light is adopted. exp-017 (blind organisation test on exp-015 seed 2, zero new runs): no effect in O1–O3 or in the patch ratio. exp-018 (density) is preregistered; the review and the tool build start now.

## 2026-12-21 16:52 — exp-018 start states running

The exp-018 review agreed with fixes (A1), and the tool build led to A2: the stricter z decides, one far boundary (14.3σ) is used, and the power figure is corrected. exp-017 measured C beyond 12.7σ by mistake; at 14.3σ the result is the same. The engine and oracle now label the full law set v0.6, with byte-identical dynamics. The six start states were launched at 16:50.

## 2026-12-21 17:20 — exp-018 main running; free-partner screen; exp-019 drafted

The exp-018 pilot is clean and main (12 runs) was launched at 17:19. The pilot shows that the free partner density barely changes with density (×1.0, ×1.3, ×0.9 from 0.4 to 0.8), and a prediction was committed before any result. An exploratory screen of the 26 drawn chemistries with a storage pair finds six with 3–30× more free-partner meetings than any run so far; exp-019 is drafted on them and goes to review.

## 2026-12-21 17:22 — exp-019 preregistered; screen bug fixed

The exp-019 review found that the free-partner screen counted same-type pairs twice. Corrected: the six chemistries stay the same, but their advantage is 1.6–15×, not 3–30×. The preregistration now guards against counting storage as organisation (molecule size and patches), and has a steady-state rule. The tool build starts; the GPU stays with exp-018 main.

## 2026-12-21 17:59 — paused by the owner
exp-018 main is frozen (SIGSTOP) with its first four runs about 88% done and no result looked at. exp-019 is preregistered and its tool is ready, but nothing of it has run. The loop timer is off. Resume steps are in handoffs/CURRENT.md.

## 2026-12-21 20:36 — resumed by the owner; exp-018 main restarted from the beginning

The four frozen engines did not survive the session restart, so about 40 minutes of runs were lost. Their partial output was discarded unread. All 12 runs were restarted at 20:36 with the same exports and engine source.

Correction: the pause entry said the first four runs were "about 88% done". The step counter starts at 0.7 million, not 0, so they were about 65% done (1.9–2.0 of 3.0 million steps).

## 2026-12-21 20:45 — ADR-0026 accepted: a time-boxed answer

The owner asked for a result in a set amount of time. The plan: a written answer by 2026-12-24 18:00 within 20 GPU hours, on whether stored energy builds organisation. The Ember review (agree with changes) pointed out that "the stock is too small" is an untested guess, with a rival: nothing ties stored bonds to place. Both are now in the ADR, and exp-019 separates them if it reaches a large stock.

## 2026-12-21 23:31 — exp-018 seed 1: density is not the lever; exp-019 main running

No density comes near doubling the stock (largest ratio 1.18). The free-partner prediction of the ratios failed (seen 0.56, 0.77, 1.18; predicted 1.0, 1.3, 0.9). One contrast needs a seed-2 repeat: smaller molecules in 1007 at density 0.2, queued behind exp-019. The exp-019 smoke passed and main (12 runs) was launched at 23:30.

## 2026-12-22 02:07 — exp-019 seed 1: a large stock exists; one organisation effect to repeat

Three of the six free-partner chemistries hold 383–1572 stored bonds per 10⁴ far atoms (the bar was 300; earlier chemistries reached 142 at most), and all three are steady. In those three nothing organises on seed 1. One effect passes elsewhere: bond energy per atom in 1102, which stores only 173. Seed 2 of these four chemistries (8 runs) is queued behind exp-018's repeat.

## 2026-12-22 02:12 — a dull explanation for both open signals, checked before the repeats are read

Both open row-2 effects (bond energy in 1102, molecule size in 1007 at density 0.2) come with stored bonds taking the place of ordinary ones. A swap null (F0 given F9's bond counts at random) reproduces the molecule sizes in all five runs tried; nothing is left over at the preregistered bar. The Ember review (agree with changes) found that the first version placed bonds near vents too; fixed. The rows stand as written; a claim of organisation must also beat the null (exp-018 A3, exp-019 A2, ADR-0026 addendum).

## 2026-12-22 02:40 — exp-018 done: row 2 as written, but not organisation beyond composition

Density is not the lever on the stock. The one effect repeats: molecules in 1007 at density 0.2 are 12% and 15% smaller with the lock. Random swapping of bonds alone gives 8% and 10%; what is left (4% and 5%, same sign) is below the bar. Both facts go into the report. exp-019's eight repeat runs started by themselves at 02:27.

## 2026-12-22 04:20 — exp-019 done: large stocks repeat, nothing organises beyond bond counts

1115, 1103 and 1095 hold ≥ 300 stored bonds per 10⁴ far atoms on both seeds. Row 2 fires as written on one bond-count effect (bond energy in 1102), which does not count as organisation under A2. In 1095 molecules are about 6–7% smaller than random placement of the same bonds would make them, on both seeds; seed 1 misses the bar, so this is a lead, not a result. Next: Ember result review and the choice of the follow-up (ADR-0026).

## 2026-12-22 04:22 — exp-020 launched: the one follow-up, a world with four times the atoms

The result review agreed with the reading of exp-018 and exp-019. Its first idea, a chemistry with both a large stock and self-catalysis, does not exist among the 26 that can store. A free check showed that part of the 1095 left-over is a flaw of the swap null: it overshoots as much per bond without locks. exp-020 runs 1095 at 4 × 10⁴ atoms, both arms, two seeds; the prediction on record is no organisation. The prereg review agreed with changes.

## 2026-12-22 06:17 — exp-020 done: row 3, with a repeated lead; the written answer is drafted

Four times the atoms in 1095 gives the same stock (1053 and 1033 stored bonds per 10⁴ far atoms) and no patches. By the preregistered rule there is no organisation. It is a near miss: molecules are smaller than random placement of the same bonds would make them, on both seeds. Counting stored bonds this passes the bar twice (−10.9%, −6.4%); not counting them it passes on seed 2 only (−7.0% at z −3.2, −2.3% at z −3.9). The prediction that this left-over would fade was wrong. Also found: the seed-1 test without storage bonds could only have passed at about 18%, because the blocks drift, so the "no" on molecule size is weak. The report says so. Draft: docs/reports/2026-12-22-stored-energy.md. No further runs (ADR-0026).

## 2026-12-22 06:19 — the written answer is final

The review agreed with changes, all small and applied. The answer to ADR-0026: no, within limits, with one open lead (docs/reports/2026-12-22-stored-energy.md). Nothing is running or queued. The owner chooses what comes next.

## 2026-12-22 09:23 — exp-021 launched: 11 times longer, lit against dark

The owner chose "longer" and gave at least 24 hours of autonomy without questions. ADR-0027: four saved worlds (1007 and 1095, two seeds each) are continued to 33,000 τ, each with a dark twin whose heat and light sources are at background temperature. Reason: the largest molecules were still growing at 3000 τ, with and without locks. Prediction on record: levelling off, or settling that the dark twin shows too. The review found no source left on in the dark arm; it warned that size in 1007 can only show growth above about 17%. Result due 12-23 12:00.

## 2026-12-22 11:22 — exp-021 at 70% of segment 1; a zero-run look for the breadth screen
- exp-021: four worlds running, no errors, about 1,000–1,300 steps/s each.
- While the GPU works: measured size, kinds and repeats in 294 saved final states (lab/experiments/exp-022-breadth/saved_states.py). Some drawn chemistries do repeat large molecules (1069, 1014, 1012), but their twins without vents do so about as much, so it comes from the bond energies. None of those was ever run under v0.6.
- Drafted exp-022 (breadth). It is a draft: it runs only if exp-021 ends in row 3 or 4, after its own review.

## 2026-12-22 12:21 — exp-021: segment 1 of the four 1007 worlds done; analysis code tested on them
- All four pass the run checks (12:08–12:12). The four 1095 worlds started.
- Ran the exp-021 measuring code on them for the first time, as a code test: 200 snapshots each, no missing values, a few seconds per world.
- This means segment 1 has been seen before the end. Thresholds and rows were committed before launch and stay as they are. Seen: molecule size in 1007 rises by about half in segment 1, in lit and dark alike (lit 44→69 and 45→67; dark 39→63 and 45→69; first and last 1000 τ). Repeats stay near 0.0004. Stored bonds hold in lit (about 50–60) and fall in dark (to about 12), as they should.
- The decision still uses segments 2 and 3.

## 2026-12-22 15:18 — exp-021: segment 1 complete, segment 2 running
- All eight segment 1 runs pass the checks (last at 15:00). Segment 1 took 5 h 38 min, so all three need about 17 h: end about 02:15 on 12-23. That is 1 h over the 16 GPU hours in ADR-0027; the 12:00 deadline is not affected. To be listed as a deviation with the result.
- Seen while testing the analysis code on the 1095 worlds (first and last 1000 τ of segment 1): molecule size rises in lit (11.8→14.6 and 12.7→14.4) and stays level in dark (11.0→11.1 and 11.8→11.1). Stored bonds hold at 1120–1200 in lit and fall to 107–127 in dark. Kinds fall slowly in lit and faster in dark. Repeats stay below 0.001 everywhere.
- So the two chemistries differ so far: 1007 grows in lit and dark alike, 1095 only in lit. Not a result: the decision uses segments 2 and 3, and thresholds are unchanged. If 1095 keeps this up it is row 2, and a slower approach to a fixed level in the lit world is the first thing to rule out.

## 2026-12-22 16:17 — exp-021 at 45% of segment 2 (1007); what is growing in 1095?
- Runs healthy. Exploratory description of segment 1, seen data only: lab/experiments/exp-021-longer/what_grows.py.
- **It looks more like slow settling than building.** The mean over all molecules stays level in lit (about 4.15); only the large ones grow. They collect type 1, a rare atom (4% of all) with four bonds: its share in molecules of 20 or more atoms goes 0.15→0.20 and 0.16→0.22 in lit. In dark the same thing happens faster and further (0.23→0.43), and is over by about 7000 τ. Large molecules also become more ring-closed in both, and again further in dark.
- Reading, not a result: the lit world moves the same way as the dark one, only slower, because light and locks keep the storing atoms bound. Then the lit growth should slow down and stop. Segments 2 and 3 test that. If row 2 fires, this is the explanation to rule out first; the row's action (describe, then a new seed from the original start state) does not change.

## 2026-12-22 20:28 — paused by the owner
exp-021 is suspended in segment 2 (1095 worlds at about 84%; 1007 worlds finished segment 2 at 17:58, all checks passed). Nothing is lost while the processes stay alive. The 12-23 12:00 deadline moves by the length of the pause.

## 2026-12-22 23:53 — resumed by the owner
All nine suspended processes were still alive and carried on from where they stopped (1095, segment 2, at about 84%). Expected end about 06:00 on 12-23, so the 12:00 deadline can still hold and is kept. Steps/s in these runs' progress files are averages that include the pause.

## 2026-12-23 00:46 — exp-021: segment 2 complete, segment 3 running
- All eight segment 2 runs pass the checks (last at 00:22). Segment 3 (the last) started at 00:22; the 1007 worlds are at 11%.
- The Mac is under heavy load from other work of the owner's (load average about 77). Engines run at about 800 steps/s instead of 1,000. Expected end 06:00–08:30; the 12:00 deadline still holds.
- Seen on segment 2 (seed 2 of 1095, what_grows.py): in lit, the share of atoms in molecules of 40 or more goes from 0.041 at 13,000 τ to about 0.05 at 18,000 τ, then stays at 0.048–0.054; type 1 likewise levels off at 0.22–0.24. That fits slow settling. The full look finished just before I tried to stop it (next line).
- Mean size, segment 1 → 2: 1095 lit 12.9→14.8 and 13.3→15.4, dark 10.6→11.9 and 10.9→12.1; 1007 lit 54→77 and 57→72, dark 52→74 and 54→84. Within segment 2 lit seed 1 of 1095 is level (14.7→15.1), and dark now rises too. Repeats stay below 0.001 everywhere. The lit-only growth of segment 1 is no longer lit-only.

## 2026-12-23 01:42 — exp-021 in its last segment; exp-022 (breadth) drafted for review
- exp-021 segment 3: the 1007 worlds were at 38% at 01:39, no errors.
- exp-022: tool engine/tools/exp022.py, 240 start states built and checked (lit and dark differ only in the sources). Repeats turn out to be a steady measure (5% scatter, seeds agree), so 1000 τ per run is enough to see a doubling. Draft README sent to Ember. Nothing of it runs before exp-021's row is known.

## 2026-12-23 01:43 — exp-022 reviewed: agree with changes, all required ones made
docs/reviews/2026-12-23-exp-022.md. The main change: all 120 lit first (1500 τ), then dark twins only for those that repeat enough. Same candidates, less compute. Still a draft: exp-021's row comes first, then the smoke, then preregistration.

## 2026-12-23 07:15 — exp-021: row 4, with one close call; exp-022 (breadth) preregistered
- All 24 segments pass (last at 06:57). No measure grows by the rule on both seeds. Repeats stay between 0.0001 and 0.0006 everywhere.
- Close call: molecule size in 1007 grew in both lit worlds (+29%, z 4.5; +8%, z 2.3) and in neither dark one. Seed 2 needed 10.5%. The bar was not moved. Lit and dark molecules there look alike, and over the whole run lit is not consistently ahead, so it is recorded as an open lead.
- Ember agrees with the row and with following the table (docs/reviews/2026-12-23-exp-021-result.md).
- exp-022 smoke passed: checks clean, repeats bit for bit, 12.2 h for the 120 lit worlds. ADR-0028. Launch follows this commit.

## 2026-12-23 10:07 — exp-022 paused by the owner
24 of 120 lit worlds done, no errors; 1025–1028 suspended part-way. Resume (unsandboxed): `kill -CONT` on the processes matching `exp022.py run --jobs|ark-engine run .*exp-022`. If they are gone, run `$PY engine/tools/exp022.py run --jobs 4` again; finished runs are kept.

## 2026-12-23 23:20 — exp-022 resumed by the owner
Paused 10:07–23:20 (13 h 13 min). All nine processes carried on from where they stopped. The 30 h time box counts running time, so the result is now due by 2026-12-25 03:15 instead of 12-24 14:00. Nothing else changes.

## 2026-12-24 00:31 — exp-022 paused by the owner
36 of 120 lit worlds done, no errors; the running ones are suspended part-way. Resume as in the entry of 2026-12-23 10:07. The time box moves by the length of the pause.

## 2026-12-24 02:08 — exp-022 resumed by the owner
Paused 00:31–02:08 (1 h 37 min). All processes carried on from where they stopped. Result now due by 2026-12-25 04:50.

## 2026-12-24 11:04 — exp-022: lit screen complete, 28 dark twins running
All 120 lit worlds pass the run checks (last at 10:51). 28 repeat their large molecules enough (≥ 0.005, ≥ 30 molecules) to need a dark twin, inside the predicted 10–30: 1005, 1010, 1012, 1014, 1016, 1018, 1025, 1027, 1028, 1030, 1036, 1037, 1039, 1053, 1056, 1060, 1062, 1069, 1070, 1071, 1072, 1074, 1082, 1088, 1092, 1094, 1114, 1116. Dark twins end at about 14:00.

## 2026-12-24 13:40 — exp-022: row 4; the written answer is final
- All 28 dark twins pass (last at 13:35). No candidate: lit repeats are 0.97 times the dark ones (median), at most 1.14 times; the bar was 2. Energy clearly lowers repeats in 1082, 1037 and 1092. No confirmation runs were needed.
- 16 of 120 have too few large molecules to judge.
- Ember: agree with changes, all made (docs/reviews/2026-12-24-longer-and-wider.md). Repeats recounted with separate code on 512 snapshots: same.
- Answer: docs/reports/2026-12-24-longer-and-wider.md. Nothing is running or queued. Next is the owner's decision.

## 2026-12-25 12:06 — handoff to the PC; the Mac is cleaned up
- The owner asked for a handoff to the PC (RTX 5070) and a cleanup here. handoffs/CURRENT.md has the setup, the known Mac-only spots, the port check to pass first, and the owner's four options, still open.
- All raw runs (about 277,000 files, 22 GB) are packed into 22 archives in runs/_packed/ (8.6 GB with the starter pack). Every file matched its original by SHA-256 before the loose copy was removed; checksums are in lab/raw-packs.json. They are not in git and exist only on the Mac until copied.
- Removed as rebuildable: engine/target, oracle/.venv, caches. Dashboard stopped.
- Nothing has been run on the PC yet.

## 2026-12-25 12:41 — the PC runs ARK; exp-023 preregistered
- Engine built natively on Windows with Rust 1.98.1. It finds the RTX 5070 through Vulkan. No kernel or host code changed; three runner scripts lost their Mac-only parts.
- Engine tests 29/29 GPU and 3/3 unit, both `validate` states, bit-for-bit repeats with all v0.6 laws and zero ledger error at 10⁴, 10⁵ and 10⁶ atoms.
- Oracle: 14 of 263 tests failed, all of them hashes recorded on the Mac. Shown to be last-bit rounding (docs/research/2026-12-25-pc-port.md). PC hashes computed from the old commits and recorded beside the Mac's. Now 263/263.
- Speed: 1.9, 3.0 and 4.9 times the Mac at 10⁴, 10⁵ and 10⁶ atoms. Two 10⁴ worlds at a time is best here; four was best on the Mac.
- The starter pack is not on the PC, so exp-023 rebuilds the worlds from the start lattice and compares them with the Mac's saved numbers. Ember: agree with changes; its one required change was a misreading (docs/reviews/2026-12-25-exp-023.md).
- exp-023 starts after this commit: 39 runs, about 1 h 45 min.

## 2026-12-25 18:18 — exp-023: row 2, one alarm; exp-023b preregistered
- All 39 runs pass their checks (last at 17:50). Two stops on the way: 14:32 Windows ran low on memory; 15:10–16:47 the owner needed the GPU. Four cut-off worlds were rerun from their start.
- Eight of eleven quantities agree with the Mac and two are unclear. Molecule size is flagged by the scatter test: 1095 lit, 3.4% above the Mac's single value. By the rule no PC result counts, so exp-024 and exp-025 wait.
- The scatter test assumed that all chemistries vary equally; 1095 varies far more. Found after the result, so the row stands.
- exp-023b judges the PC by the oracle: eight worlds each from the same 1095 start, plus six fresh worlds. On a grown 1095 world, random numbers, forces and motion already agree. Ember: agree with changes (docs/reviews/2026-12-25-exp-023b.md).

## 2026-12-25 22:10 — the PC is accepted (exp-023b); exp-024 starts
- First look at 20:15, eight worlds per side: eight of nine quantities same, entropy production unclear (row 3). Eight more per side, once, with the pooling rule committed first (845d2b7).
- Final at 22:08: molecule size, exp-023's alarm, agrees with the oracle (−0.1%, 95% −1.2 to +0.9). Entropy production stays open (+3.8%, 95% +0.5 to +7.0, allowed 5%); no PC result may rest on it. The Mac's 1095 value is plausible beside six fresh worlds (p = 0.11).
- ADR-0029 accepted. Ember: agree with changes, both made (docs/reviews/2026-12-25-exp-023b-result.md).
- Engine: vents are found through a grid above 16 (ADR-0030). 3 unit and 31 GPU tests pass; same bits as before on small worlds. Self-test and both full-size smokes pass on the final build (sha e2e3131a…).
- Measured: 3390 steps/s at 9 × 10⁴ atoms, about 740 at 10⁶, one world at a time. exp-024 needs about 11 h, exp-025 about 10 h after it. ADR-0030's time box was set from this before any run: 2026-12-27 02:00, 24 GPU hours.

## 2026-12-26 10:20 — exp-024: row 3, the open lead is closed; exp-025 running
- 1007 at 9 × 10⁴ atoms, 33,000 τ, two seeds. Molecule size grows 14% and 23% over the last 10,000 τ in the light, 18% and 23% in the dark. Slow settling, no energy needed. Ember: agree (docs/reviews/2026-12-26-exp-024-result.md).
- One stop at 00:17 for low memory on the PC (another program's browsers); two minutes lost. The run ended at 10:18.
- Lesson for the growth rule: it counts a steady rise as noise, so more atoms do not lower its bar. Remove the trend first if it is used again.
- exp-025 started at 10:18: 1095, 1007, 1115, 1016 at 10⁶ atoms, about 10 h.

## 2026-12-26 10:31 — the owner is on leave: full autonomy, decisions logged
- The owner's words: "full auton, log descisions, etc, im going on leave". Claude decides the next steps and logs each one here, with an ADR and an Ember review for the major ones.
- **What still waits for the owner** (their standing rules, not lifted): new laws or changed constants, submitting or posting anything outside this repo, deleting data that cannot be rebuilt. Such points are collected in handoffs/CURRENT.md under "For the owner".
- Unchanged: time boxes, plans committed before runs, and a pause while the owner's game runs.
- exp-025: the first stage of 1095 took 12 min at 955 steps/s. Free disk 19 GB, about 8 GB needed.

## 2026-12-26 15:06 — exp-025 paused for the owner's game
- Stopped at 15:05, ten seconds after the game started. 1095 is finished; 1007 has one piece left (dark, piece 6 of 6); 1115 and 1016 have not started. About one minute of computing lost.
- It resumes once the game has been closed for a minute; about five hours of computing are left. The time box moves by the length of the pause (ADR-0030).
- 1095 was measured at 12:55 as a test of the measuring at full size: 12 pieces in under a minute. Only the count was read, no result.

## 2026-12-26 17:23 — exp-025 resumed
- The game was closed between 17:01 and 17:22. The run went on with the last piece of 1007 (dark). 1115 and 1016 follow, expected done about 22:35. The time box is now 2026-12-27 04:18 (2 h 18 min pause).
- The program that waits for the game to close was stopped at 15:36 because the PC ran low on memory. Decision: no new one while memory was short, a check every 20 minutes instead.

## 2026-12-26 20:08 — exp-025 paused again for the owner's game
- Stopped at 20:07, seconds after the game started. 1095, 1007 and 1115 are finished; 1016 has its first stage done and all 12 pieces left, a bit over two hours. The cut-off piece starts again, about eight minutes lost.
- A check every 20 minutes for the game's end, as this afternoon. The time box moves by the length of the pause.

## 2026-12-26 20:29 — exp-025 resumed
- The game was closed by 20:28. 1016 starts its 12 pieces now, expected done about 22:45. The time box is now 2026-12-27 04:40 (two pauses, 2 h 40 min).
- 1115 measured, only the count read.

## 2026-12-26 21:39 — exp-025: stopped for low memory, resumed
- The run was stopped at about 21:38 because the PC ran low on memory. The engine uses 0.4 GB; most of the rest is browsers and other programs, left alone because they are not mine. Resumed at 21:38 from the last finished piece, under two minutes lost. Seven pieces left, expected done about 22:56.
- Decision: if this keeps happening, start again each time and do not work around the protection.

## 2026-12-26 22:57 — exp-025: row 4, larger worlds show nothing new
- All eight worlds of a million atoms ended at 22:45 and pass their checks (48 pieces, 9.8 GPU hours; three stops, about 11 minutes of computing lost). No pattern passes and no local copies pass. The prediction was row 4.
- **Decision: a search was added after the result.** The reviewer said some copy tests could never pass. Checking that with planted copies showed something else: the planned rule cannot see copies gathered in one place, which is what the question asks about. A direct search for single spots on the saved snapshots finds none that energy causes. It is marked as added afterwards.
- **Decision: separate code written by us,** because neither reviewer's recomputation was independent. Same numbers.
- Seen in lit and dark alike: atoms slowly gather into denser clumps, and molecules still grow at 3000 τ.
- Row 4's action: write it up; no larger world and no more chemistries at this size without the owner. ADR-0030 is closed.
- Next step proposed in ADR-0031: a paper draft in the repo, no GPU, nothing sent out. In review together with the report.

## 2026-12-26 23:13 — Paper: first full draft (ADR-0031)
- **docs/paper/paper.md** written from the reports, the experiment READMEs and the result files. Five figures (`figures.py`), all from saved results; the picture of the world is cut from the last snapshot of exp-024. No runs.
- **Every number is checked by `docs/paper/claims.py`:** 54 claims recomputed from result files, 48 quoted from a text in the repo. Whatever number is left in the paper without a source is an error. Tested on five planted mistakes: all caught. The list is claims.md.
- **No older number turned out wrong.** What had to be corrected were sentences of the draft that said more than the source: a "median distance" that is a fall-off length, the averages of large worlds (the number of large molecules in 1115 does differ), the reason for the cap on catalysis, "all chemistries" where the PC check covered one.
- **Decisions.** (1) The four law additions, the picked chemistries and six mistakes in our plans get their own sections. (2) The text says that an AI agent did the work. (3) Authors are left open for the owner. (4) The blind spot named first: our measures see only exact copies.
- **References** checked in the registries, abstracts read: docs/research/2026-12-26-paper-references.md. Six works should be read in full before submitting. The research agent could not start (model not available), so the main session did it.
- **Order of commits checked:** in all 33 experiments the plan was committed before the first result file.
- Next: two independent reviews, one against the evidence and one as a sceptical referee.

## 2026-12-26 23:19 — Paper: reviewed, draft complete (ADR-0031 closed, row 4)
- **Two independent reviews, two rounds.** First round: one "can stand after changes", one "major revision". After the changes: "can stand" and "accept". Each point and what we did: docs/reviews/2026-12-26-paper-draft.md.
- **The most important corrections.** (1) By our rule as first written, two cases counted as organised; the paper now says so, and that the comparison which overturned them came later. (2) The barrier that protects an excited atom was raised by hand so that energy would travel far enough. (3) In one large world the clumping was about a third stronger with energy, below the bar. (4) The blind spot, only exact copies are seen, is now in the abstract. (2) and (3) were found by us and not by the reviewers.
- **Numbers:** 115 claims, 55 recomputed from result files, no mismatch.
- **Closest earlier work read:** the thesis behind DigiHive. Same kind of space and conserved energy, no detailed balance in it, functions written in a language. Section 2 now names it first.
- **Decision: stop here.** ADR-0031's table says so, and everything that could follow needs the owner. No runs are active.

## 2026-12-27 00:51 — The owner is back for a word: continue, ten more GPU hours (ADR-0032)
- **Their words:** "continue, draft the paper when it's done, maybe new laws but then we lose out on emergence", then "try another 10 hour compute session". Read as: no new laws, one more session, then the paper.
- **Decision: exp-026,** similar molecules in the saved large worlds (processor). **Decision: exp-027,** the case that the paper names as open: a large stock together with a storage bond that its own atoms catalyse. 34 of 10,000 new draws have both.
- **The plan changed before launch.** The reviewer called "does it build something" a weak bet, since a stored bond makes no new catalyst. Working that out gave a sharper question with a control inside each chemistry: self-help should fill a stock faster and not make it larger.
- **Pass marks of exp-026 lowered before any lit world was measured:** the self-test showed that no planted family could reach them in 1016.
- Two reviews before launch: docs/reviews/2026-12-27-exp-026-027-plan.md.

## 2026-12-27 01:00 — exp-026: no sign of similar molecules either (row 4), reviewed
- Families, neighbourhoods and spots of similar molecules: nothing passes in the five saved pairs of worlds (1095, 1007, 1016). With energy, large molecules are less alike; random placement of the same bonds does the same.
- **Left over, small:** in 1095 molecules are a little more alike than random placement makes them, far below the mark. The idea that stored bonds close rings more often than chance was tested and is wrong. Cause unknown; not followed up.
- Review: agree (docs/reviews/2026-12-27-exp-026-result.md). Its own code gives the same shares.
- **Decision:** it goes into the paper together with exp-027, not before, so that the text and its numbers are traced once.
- exp-027, stage a, runs since 00:51. **Decision:** its results are not looked at until all 34 chemistries are done.

## 2026-12-27 01:36 — exp-027 stage a interrupted for lack of memory, resumed
- Around 01:33 the harness stopped the run and the CS2 watcher because the PC was short of memory. The memory was used by tests of another project on this PC (left alone). Our run needs less than 1 GB.
- Lost: two start states that were being computed. They start over from the same seeds. The 23 finished ones are kept.
- **Decision:** the check for CS2 is now part of the run (`engine/tools/unless_gaming.sh`, tested with a stand-in program), so there is no run without a watcher. If memory stops it again, it is resumed when there is room.

## 2026-12-27 12:35 — exp-027 stage a: over the cap, then stopped by the game
- **Mistake: the ten GPU hours were exceeded by 1.7 hours.** Reached at 10:53, stopped at 12:34 when CS2 started. The estimate of 08:15 to 08:30 was wrong too: the worlds ran at a little over half of the planned speed. Nothing in the tool stopped the run at the cap, and nobody checked in between.
- 30 of 34 chemistries are complete. **Decision, before looking at any result:** use all 30, and report the 24 that were inside the cap next to them.
- **Decision:** no more GPU time for exp-027 (four chemistries, stage b) without the owner's word. The analysis runs on the processor once the game is closed.
- For next time: a run gets its time limit in the command that starts it.

## 2026-12-27 14:31 — exp-027 stage a: nothing built (row 4); self-help fills faster, "larger" is unclear
- 21 of 30 chemistries have a large stock and a self-catalysed storage bond. None builds anything by our measures.
- Self-help fills the stock about four times faster. The stock was also about a fifth larger, against our prediction, but this gain fades through the whole run because the worlds without self-help are still filling. By the rule: unclear.
- **Own error:** the mark for "still rising" was too coarse to catch this.
- **Decision:** the four missing chemistries and the larger worlds are no longer the best use of more GPU time, since nothing passed that could be repeated. A short test that switches self-help off in filled worlds would answer the open half. It needs the owner's yes and its own plan.

## 2026-12-27 14:34 — exp-027 stage a reviewed; a gap in our reasoning closed
- Review: agree. Its own code gives the same stocks (docs/reviews/2026-12-27-exp-027-result.md).
- **Own error, and the reviewer's:** the argument "self-help speeds up loading and loss alike" left out swaps, which it speeds up less. Counted from saved events: a tenth of the losses. So a lasting gain of up to about 1.1 is possible under the laws; the paper must not say that it cannot be.
- **Decision:** the short test (self-help switched off in filled worlds) stays a question for the owner. Its plan must allow for a gain of 1.0 to 1.1, not only for zero.

## 2026-12-27 14:36 — Paper draft updated with exp-026 and exp-027
- New sections 5.10 (similar molecules) and 5.11 (a store that helps to fill itself); changed: abstract, 4, 6, 7, 8. The discussion no longer says "we would look there first": we have looked.
- Said openly: "larger" is unclear, the prediction had overlooked swaps, four chemistries and the repeat were not run, the time limit was exceeded.
- All numbers traced again (`claims.py`, 141 claims, no problem; four planted errors were caught). Review of the changed parts is under way.

## 2026-12-27 14:38 — Paper update reviewed; handoff rewritten
- Review: accept after changes (docs/reviews/2026-12-27-paper-update.md). All made but two, with reasons. Numbers traced again: 146 claims, no problem.
- **Decision:** from now on every run starts with a time limit in its command and with the CS2 check (handoff, "The PC").
- Nothing is running. One question is with the owner: a two-hour test with self-help switched off in filled worlds.
