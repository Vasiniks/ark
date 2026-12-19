# ARK master plan

Approved by the owner on 2026-12-18. Changes to this plan are recorded as ADRs (see docs/DECISIONS.md).

## Conclusion (top of page)
The niche is open: nobody has combined graph chemistry + continuous 2D + an energy ledger + zero hardcoded biology. Recommended next move: set up the repo's memory system (log, handoffs, decision records), write the Phase 0 law spec, then build a tiny exact Python "oracle" simulation whose first job is to prove the universe is *dead* without an energy source. The experiment section explains what a run looks like, how free the rules are, the procedure and honest expected results. Five questions remain (bottom of page).

## 1. What the research found

### Prior art — closest systems and what they hardcoded
| System | Year | Showed | What was hardcoded / missing |
|---|---|---|---|
| Cabaret, "autopoietic vesicles" (arXiv:2311.10761) | 2023–24 | Vesicles form, grow, repair and divide from 4 particle types in continuous 2D | Membrane curvature angle hardcoded to force fission; no energy accounting; formation and reproduction had to be run as separate experiments |
| Hutton, self-reproducing cells (Artif Life 13) | 2007 | Membrane + genome cells copy and divide in 2D | Same-type copy rule = heredity built in; reactions free and irreversible; food bath replenished externally |
| Ono & Ikegami lattice protocells | 2000–01 | Closed membranes self-assemble and divide | Grid, fixed chemistry |
| Fellermann, Rasmussen, Ziock, Solé (DPD protocell) | 2007 | Protocell life cycle | Fine-tuned feeding, implicit energy |
| Benkö/Flamm/Stadler, MØD graph chemistry | 2003, 2016–25 | Molecules as graphs, reactions as graph rewrites | No space, no life |
| Agüera y Arcas et al., "Computational Life" | 2024 | Self-replicators emerge from random programs | Programs, not chemistry |

### Six design lessons
1. No copy rule. Heredity must come from generic bond-energy complementarity, not a "same type attracts" reaction.
2. Division from geometry, not a coded angle — amphiphile shape/packing should make large vesicles unstable on their own.
3. Energy ledger with detailed balance (k_f/k_r = e^(−ΔE/kT)) and explicit fuel → waste coupling. Neither Cabaret nor Hutton had this.
4. Length-scale separation: interaction range ≪ compartment size, so "inside" vs "outside" means something.
5. Solve feeding: food must not just react everywhere — needs activation barriers that only catalysts (concentrated inside) overcome.
6. Instrument from day one: automated compartment detection, fission tracking, lineage trees. Both prior works relied on eyeballing.

### Compute on this machine
Dev machine: Apple M2 Pro, 19-core GPU, 16 GB, Metal, no CUDA.
- Taichi (Metal): tier-2, open GPU-hang bugs, low maintenance → avoid
- JAX (jax-metal): officially abandoned → avoid
- NVIDIA Warp: CPU-only on macOS → no
- PyTorch MPS: alive but awkward for custom bond rules
- Apple MLX: alive, custom Metal kernels with atomics; Apple-only, so a rewrite to move → not chosen
- Rust + wgpu: alive; Metal now, Vulkan for another GPU later, no rewrite → chosen

## 2. Decisions I recommend
1. **Physics model**: atoms are particles in continuous 2D; bonds are springs; a molecule is just a bonded cluster (no species list in the simulation loop). Concentration fields only for abundant small things (fuel, heat). Detailed balance everywhere. Large periodic torus with uneven energy input (vents/gradients), not an infinite plane.
2. **Stack, tuned for this Mac, swappable later**: everything runs on the M2 Pro for now. (a) A Python "oracle" — NumPy on CPU, small and exact, the reference every test checks against. (b) A Rust + wgpu engine, running compute shaders on Metal, tuned for Apple Silicon: unified memory means no CPU↔GPU copies, and data layouts and workgroup sizes are tuned for the 19-core GPU. All GPU code sits behind one backend boundary, so the owner's other GPU can be added later through Vulkan, with no physics rewrite. Memory budget: about 10 GB usable of 16 GB, roughly 10⁶–10⁷ atoms.
3. **Reproducibility**: counter-based RNG (Philox) keyed by seed, step and particle id; fixed-order reductions; no floating-point atomics. Same seed → same universe, bit for bit.

## 3. Repo architecture
```
ark/
  CLAUDE.md            agent rules: the 6 laws, model routing, conventions (<150 lines)
  README.md
  docs/
    spec/              Phase 0 laws, versioned (spec-v0.1.md …)
    adr/               decision records: 0001-physics-model.md, 0002-stack.md, 0003-determinism.md
    research/          agent reports + related-work.md
  lab/
    LOG.md             append-only lab notebook, one dated entry per session
    experiments/       exp-001/ hypothesis (written BEFORE running), config, results, negative results
  handoffs/
    CURRENT.md         where things stand now — rewritten every session, read first
    2026-12-18-*.md    archived handoffs
  oracle/              Python reference simulation + tests
  engine/              Rust + wgpu (from M4)
  viewer/              WebGPU browser viewer (later)
  tests/               invariant tests: conservation, detailed balance, determinism
  .claude/skills/      our own: ark-handoff, ark-log, ark-experiment
  runs/                simulation outputs (git-ignored)
  paper/               later
```

## 4. How memory works across sessions
- **LOG.md** — every session appends what was done, decided, and what failed. Never rewritten.
- **handoffs/CURRENT.md** — rewritten at the end of every session: state, next steps, open questions, traps. The first file any agent reads.
- **Decision records (ADRs)** — every hard-to-reverse choice gets a numbered page: context, decision, consequences.
- **Experiments** — hypothesis and success criteria written before running; negative results kept.

## 5. Skills
- **Already installed and enough for now**: superpowers (brainstorming, plans, TDD, debugging, subagent-driven development, verification), deep-research, dataviz, shader-dev, interview-me, claude-md-management.
- **Install now**: nothing.
- **Vet later (third-party code — read before installing)**: K-Dense-AI/claude-scientific-skills (only the GPU-optimisation, scientific-writing and citation parts), slosar/catskills (arXiv reading, real BibTeX — at paper time), Imbad0202/academic-research-skills (lab-notebook provenance — compare with our own).
- **Build our own (small)**: ark-handoff, ark-log, ark-experiment.
- **Graphify — not yet.** Knowledge graphs pay off on big corpora; the repo is nearly empty. Revisit with 30+ papers or real engine code.

## 6. Who does what
- Opus 5.5 (main session): talks with the owner, architecture, spec, review, integration
- Opus 5.5, high: coding — oracle, engine, tests
- Fable 5.2, high: UI — viewer, dashboards, pages like this one
- Ember 1.1, high: research, literature lookups, simple tasks
Every agent report is filed in docs/research and noted in LOG.md.

## 7. The experiment

### What a run looks like
A square world that wraps around at the edges (a torus), seen from above. Thousands to millions of dots — atoms — coloured by type, jiggling in an implicit solvent (Brownian motion). Lines between dots are bonds. A faint background heatmap shows the few concentration fields (fuel, heat). A few bright patches are "vents" where energy enters. You watch for minutes to hours of compute and see: does anything hold together, grow, enclose space, copy itself? Beside the view: live counters for the energy ledger (in, stored, dissipated, out — must always balance), atom counts (must never change), and what the detectors see (clusters, closed loops, recurring molecules, reaction cycles).

### The laws, v0.1 sketch (fixed for every experiment)
- **Atoms**: position, type (one of K, about 4–8), an internal energy state (ground or excited — how energy is stored and carried), and up to v bonds (valence depends on type).
- **Movement**: overdamped Brownian dynamics. Soft repulsion so atoms don't overlap; type-to-type attraction or repulsion; a per-type "solvent affinity" so some atoms avoid the solvent and some like it (this is what can make membranes possible — nothing says "membrane").
- **Bonds**: springs with a type-pair bond energy, plus a weak angle stiffness so chains have shape. Packing geometry, not a coded curvature angle, decides whether sheets curl.
- **Reactions**: neighbouring atoms try to form or break bonds, or swap partners. Accepted with probability set by the energy change and an activation barrier — always with detailed balance, so every reaction can run backwards.
- **Catalysis, generically**: the barrier for a reaction is lowered by nearby atoms, according to a fixed type table. A catalyst speeds both directions equally and isn't consumed — exactly like real catalysis, without naming any catalyst.
- **Energy input**: vents hold fuel at a fixed concentration (like a hydrothermal vent) and remove waste. Every unit of energy entering or leaving is booked in the ledger.

### How free should we be? Three layers
1. **Physics — fixed by us, forever (for a given spec version)**: the form of the laws above, conservation, detailed balance, temperature, space.
2. **Chemistry — drawn at random, never hand-tuned**: the numbers in the laws (attractions, bond energies, barriers, catalysis table, valences). To keep this compact and searchable, each atom type gets a small vector of hidden traits (about 4 numbers) and all tables are computed from those traits. One chemistry = one random draw = one seed.
3. **Everything else — emerges or doesn't**: molecules, reaction networks, structures, anything lifelike. Nobody designs these.
The one exception: Track A below uses a hand-designed chemistry, clearly labelled, only to prove the engine *can* do it.

### Procedure
- **Before every experiment**: write the hypothesis, the measurements and the pass/fail thresholds in lab/experiments/exp-NNN/ *before* running. Commit it. No moving goalposts.
- **Exp-001 · Dead universe (control)**: 10⁴ atoms, 4 types, no energy input, several seeds. Run to steady state. Check: atom counts exact; energy ledger closes to rounding error; bond statistics match the textbook equilibrium prediction; every reaction's forward and backward rates balance; no structure survives except ordinary equilibrium clumps. *Pass = the engine is trustworthy. Fail = a bug, not a discovery.*
- **Exp-002 · Track A, designed chemistry**: hand-pick a chemistry with amphiphile-like and catalytic types, switch the vents on. Do bilayers, vesicles or compartments form without a membrane rule? Benchmark against Cabaret 2024 (same question, but he hardcoded curvature and had no energy).
- **Exp-003 · Track B, random chemistries (the main result)**: draw about 1,000 random chemistries × 3 seeds each, all driven by vents, same budget per run. An automatic classifier sorts each run into outcome classes: gas (nothing), crystal or gel (frozen), dynamic clusters, persistent dissipative structures, compartments, compartments with internal autocatalysis. Then mutate the most interesting ones and search nearby (quality-diversity search), always reporting the whole distribution.
- **Ablations**: turn off one law at a time (no angle stiffness, no catalysis table, no vents, no excited state) and rerun the best cases. Shows which laws each result depends on.
- **Reproducibility**: every run = spec version + chemistry seed + run seed + code commit. Any run can be replayed bit for bit.

### What we measure (detectors are read-only — they never touch the simulation)
- Ledger: energy in / stored / dissipated / out; entropy production.
- Molecules: count of distinct bonded shapes, size distribution, lifetime of each shape, largest-molecule complexity (assembly index as one metric among several).
- Reaction network: which reactions actually happen; autocatalytic cycles found in that network.
- Space: closed loops of bonded atoms; whether inside differs from outside in composition; how long it persists; whether it grows or splits; lineage tree if it splits.

### Expected results (honest predictions, to be checked — not claims)
- **Exp-001**: matches equilibrium theory. Anything else means a bug.
- **Exp-002**: micelles and aggregates very likely; closed vesicles plausible with the right trait choices; vesicles that grow *and* divide on their own unlikely on the first attempt.
- **Exp-003**: most random chemistries (likely the large majority) are boring — gas, crystal or gel. A small fraction should show persistent driven structures. Compartments: rare. Self-copying: probably not in spec v0.1 — that is normal and is itself a reportable number.
- **The publishable outcome even if nothing "lives"**: a map of what fraction of random chemistries reaches each level of organisation, under strict thermodynamics. Nobody has published that for a graph chemistry in continuous space.
- **Compute on this Mac (estimates)**: Python oracle, 10⁴ atoms: hundreds to a few thousand steps a second — fine for Exp-001. Rust/Metal engine, 10⁵–10⁶ atoms: needed for Exp-002/003. A 1,000-chemistry sweep at 10⁵ atoms: roughly overnight to a few days, depending on run length. To be measured, not promised.

## 8. Roadmap — next four milestones
- **M0 · Setup** — repo skeleton, CLAUDE.md, LOG, CURRENT handoff, ADRs 0001–0003, related-work. About one session.
- **M1 · Spec v0.1** — atom alphabet and valence, energy function, bond rules, detailed-balance kinetics, integrator, fields, observables. Then an adversarial review by a fresh agent.
- **M2 · Dead-universe test** — Python oracle with 10³–10⁴ atoms. Without energy input it must relax to thermal equilibrium; atoms conserved exactly; same seed = same run. First scientific checkpoint.
- **M3 · Compartments benchmark** — with an energy source, do compartments form without any membrane rule? Compared against Cabaret; automated parameter sweeps.
- Then: Rust engine (M4), and phases 4+ of the research roadmap.

## 9. Settled (2026-12-18)
- License: Apache-2.0.
- Compute: everything runs on the M2 Pro (Metal) for now; engine tuned for it. The owner's RTX 5070 (12 GB) gets added later through Vulkan, behind the same backend boundary.
- Stack: Python oracle + Rust/wgpu engine.
- Headline goal: the random-chemistry map (Track B); designed chemistry (Track A) is only the existence proof.
- Autonomy: Claude runs the project; the owner approves this plan and reviews decisions in docs/DECISIONS.md.
- Chemistry style: as simple and experimental as possible. Complexity should come from combinatorics (many atoms, random constants), not from many rules. Laws grow only when an experiment shows they are needed (ADR-0005).
- Progress: a master dashboard served on a local port (tools/dashboard), with simulation samples.
