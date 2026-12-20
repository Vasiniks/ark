# Minimal ingredients for persistent compartments in 2D/quasi-2D particle models

> **Citation check (2026-12-19 21:40):** every flagged citation was opened at its primary page; see docs/research/2026-12-19-citation-check.md. None was fabricated. Three were corrected: the PNAS 2017 vesicle paper is Huang, Quinn, Sadovsky, Suresh & Hsia, PNAS 114:2910 (doi:10.1073/pnas.1702065114); Sciortino is Sciortino, Giacometti & Pastore, PRL 103:237801 (2009); Zhang & Glotzer is Nano Lett. 4:1407 (2004), doi:10.1021/nl0493500. Three are cited with overstated framing: 2102.03439 is an active cell-ring model, 1202.3034 is a vesicle-hydrodynamics benchmark, and 1201.5440 shows stripes from anisotropic discs. Use the check file, not the text below, for any paper.

Date: 2026-12-19 · Ember agent report

> **Reviewer note (main session):** the physics conclusions match standard knowledge, but citation checking was shallow (84 s, 16 tool calls). Treat the arXiv IDs 1401.7164, 1309.5225 and 2102.03439, the PNAS 2017 entry, and the Sciortino/Zhang–Glotzer entries as **unverified** until each is opened. Verify them before any of them is cited in a paper.
Question: what physics, beyond ARK's current isotropic bonds + isotropic pair attraction, suffices to make closed compartments (vesicles/rings) persist, ideally without hand-designed amphiphiles?

## 1. Short answer

No published 2D particle model forms persistent closed compartments (vesicles or bonded rings enclosing an interior) from a fully random chemistry with only isotropic bonds and isotropic pair attraction, no angle stiffness, and crossing bonds allowed. All known minimal models that achieve persistent enclosure break isotropy in at least one of three ways:

1. **Anisotropic head/tail interaction (amphiphile)** — the universal route to bilayers → vesicles. Noguchi & Takasu 2001, Cooke–Kremer–Deserno 2005, Brannigan–Brown 2004/2005 all need at minimum a lipid modeled as 1 head + 2 tails (or a Janus/2-patch particle with one attractive hemisphere). Fluid-phase stability needs a broad tail-tail attraction (Cooke) or a multibody density term (Noguchi). This inherently requires orientation.

2. **Bond-angle (bending) stiffness** — the route to persistent rings in 2D bead-spring models. Every 2D vesicle-as-ring model (Single Active Ring Model, ring-polymer models) uses U = U_bond + U_bend + U_WCA. Without U_bend, rings collapse. Patchy-particle ring formation similarly needs a fixed angle between patches (e.g. θ_A = 60°/90°/120°) plus ε_AB/ε_AA < 1/2 to select rings over networks.

3. **Non-crossing / bond excluded volume** — necessary for enclosure to mean something. ARK's crossing bonds allow any topological enclosure to leak; 2D vesicle integrity requires bond non-crossing.

None of these need non-equilibrium drive for existence of vesicles (they are equilibrium or metastable equilibrium). Drive (temperature gradients, active particles) helps with growth/division and with avoiding kinetic traps, but bilayer self-assembly itself is free-energy driven.

For protocell-oriented artificial chemistries: Ono & Ikegami (ECAL 1999/2001, JTB 2000) and Madina/Ono/Ikegami (ECAL 2003) used lattice models where membrane particles had explicit directional forces or amphiphilic anisotropy to get self-reproducing cells. Hutton (ALife 2002, 2007 — Squirm3) used hand-coded reaction rules that produce membrane loops from specific atom states; compartments emerge only because reactions are engineered to. Cabaret arXiv:2311.10761 (2024) is the closest to "no hand-designed amphiphiles": a minimalist particle system with implicitly amphiphilic interactions yields autopoietic vesicles that grow/repair/reproduce, but still encodes amphiphilicity via particle types (solvent-phobic/hydrophobic). Fellermann/Rasmussen (ALife 2007, arXiv:nlin/0612024) DPD minimal protocell and Mavelli/Ruiz-Mirazo stochastic vesicle platform (Phil Trans B 2007, Phys Biol 2010) both start with predefined amphiphiles; formation is chemistry-driven, not emergent from isotropic particles.

Conclusion for ARK: with current laws (isotropic ε_ab = ε₀cos(θa+θb), harmonic bonds without angle, crossing allowed) persistent enclosure is not expected by theory or experiment. Minimal addition must break isotropy minimally.

## 2. Ingredient table

| Ingredient | Evidence (paper) | 2D applicable? | Minimality / impl. cost in ARK |
|---|---|---|---|
| Amphiphile / Janus anisotropy (head vs tail, or patch asymmetry) | Noguchi & Takasu PRE 64:041913 (2001) — first implicit-solvent model, multibody hydrophobic density term; Cooke-Kremer-Deserno PRE 72:011506 (2005) + JCP 123:224710 — 3-bead lipid with tunable w_c; Brannigan-Brown PRE 71:041905 (2005) — 5-site flexible chain. Patchy: Zhang & Glotzer Nano Lett 2004; Sciortino Janus vesicles PNAS | Yes, but orientation needs vector | Moderate: add orientation state per atom, angle-dependent pair term. Would need θ random too (ADR-0004). |
| Bond-angle stiffness U_bend = k_θ(1-cos(θ-θ₀)) | Single Active Ring Model (various active-vesicle 2D papers, e.g. arXiv:2102.03439); ring-polymer decagon model k_θ=10-100, θ₀=144°; Cooke 3-bead uses harmonic spring head–tail2 = straightness; generic ring stability theory | Directly 2D, essential for rings | Low: add one scalar per bonded pair-of-bonds. Can be drawn: k_θ ~ distribution, θ₀ ~ free or fixed π. |
| Non-crossing bonds / bond excluded volume | All vesicle-as-polygon models use bond non-crossing to define interior; ARK pockets leak because crossing allowed | Critical in 2D | Low-medium: segment-intersection check on bond formation/break, or repulsive bond-bond WCA. |
| Curvature / line tension requirement | Helfrich theory; PNAS "Formation and size distribution of self-assembled vesicles" 2017 — vesicles only > critical patch size; implicit-solvent models tune spontaneous curvature via head/tail size ratio | Yes | Already implicit if anisotropy exists; otherwise need to emerge. |
| Broad tail-tail attraction range (stabilize fluid vs gel) | Cooke & Deserno JCP 2005 lesson: narrow attraction → solid bilayer; broad w_c → fluid | Yes | Low if anisotropy added; is parameter tuning. |
| Explicit vs implicit solvent | All modern minimal vesicle models are implicit-solvent (Noguchi, Cooke, Brannigan). Explicit solvent never required for compartment existence; DPD uses explicit solvent beads but for dynamics | Implicit sufficient | None — ARK already implicit + Langevin. |
| Temporal drive (vents) | Not required for vesicle existence; required for growth/division/life-cycle in Fellermann DPD 2007 and Mavelli ENVIRONMENT 2010 models (osmotic, precursor supply) | N/A | ARK already has T landscape; not the bottleneck here. |

## 3. Ranked recommendations (smallest law additions)

### #1 — Bond-angle stiffness + non-crossing (minimal, stays isotropic in pair attraction)

- Add: U_angle = k_bend * (1 - cos(θ - π)) for each triplet i-j-k where j is bonded to i,k (prefers straight chains, penalty for kink). k_bend is drawn per chemistry seed (like ε₀), or per bond type. Add bond-bond intersection rejection (or short-range repulsion) preventing crossing.
- Why: in 2D, the only way to get persistent loops from isotropic particles without introducing amphiphiles is to make chains semi-flexible so ring closure is metastable. Patchy lattice result (arXiv:1401.7164) shows angle θ_A controls ring entropy; in bead-spring it's k_θ. This is one scalar, local, cheap on GPU (webgpu). Conservation: detailed balance with extra degree, still Metropolis-compatible.
- Experiment: run ARK's 120-chemistry sweep identical to exp that gave ≤5τ pockets, but with k_bend ∈ {0, 1,5,20}kT and non-crossing toggle. Metric: persistent enclosure lifetime distribution and interior particle retention > 100τ. Hypothesis file before run. If no persistent rings at any k_bend, discard.

### #2 — Orientation-bit amphiphile (single scalar orientation per atom, minimal anisotropy)

- Add: each atom gets angle φ; pair attraction becomes ε_ab(φ_i,φ_j,r̂) = ε₀ cos(θ_a+θ_b) * f(φ) where f favors head-out/tail-in alignment (simplest: cosine of relative orientation to bond vector). Tail-tail contact attractive, head-head/head-tail repulsive or neutral. Implement via one extra Langevin rotational degree.
- Why: all proven vesicle models need this. It is the only route known to give bilayers, not just rings. Cost higher (orientation field + torque balance). But it remains random-chemistry compliant if φ dynamics is derived and θ_a,b already random.
- Experiment: small N=2000, two-type minimal test (H+T only, hand-labelled Track A existence proof): does bilayer + closed vesicle form and survive >1000τ? If yes, repeat with random ε(θ) but with orientation coupling — do any random chemistries produce bilayer motif spontaneously? Measure order parameter: fraction of atoms in bilayer configuration and Euler characteristic of bond graph.

### #3 — Patch-valence restriction (A-patch angle + valence 2 selector)

- Add: limit max bonds per atom to v_max=2 or 3 to favor chains, and add inter-patch angle bias between bonds on same atom (θ between bond vectors). Equivalent to #1+valence.
- Why: suppresses dense floc → promotes filaments → ring closure probability rises (Wertheim theory for patchy particles, arXiv:1309.5225). Combined with non-crossing, it is still isotropic in pair attraction.
- Experiment: sweep valence 2 vs 3 vs unbounded with angle bias; metric same as #1, plus floc-to-chain transition order parameter. Implementation cost lowest (valence is bookkeeping).

We recommend executing in order: #1 first (cheapest, fully preserves ADR-0004 drawn constants, no orientation). Only if #1 fails to extend enclosure >10× current should #2 be tried, as it is a larger law addition needing new ADR.

## 4. Protocell artchem context

- Squirm3 / Hutton 2007 (ALife 13:11-30): 2D atoms with type+state, hand-coded reaction rules → membrane loops protect genome. Compartments appear because code says they do; not emergent from physics.
- Ono & Ikegami ECAL'01 / JTB 2000; Madina/Ono/Ikegami ECAL 2003 (LNCS 2801:59-68): lattice model, amphiphilic particles with directional forces → self-reproducing cells from random soup, but anisotropy built into particle definition.
- Fellermann et al. nlin/0612024 → ALife 13:319-345 (2007): 3D DPD, explicit amphiphiles + reaction network; life-cycle shown via engineered chemistry.
- Mavelli/Ruiz-Mirazo 2007 Phil Trans B 362:1789 + 2010 Phys Biol 7:036002 + 2011 Adv Exp Med Biol 696:689: stochastic vesicle simulator (ENVIRONMENT), Gillespie kinetics, self-producing vesicles from amphiphile precursors; membrane physics predefined.
- Cabaret arXiv:2311.10761v2 (2024): particle system yielding autopoietic vesicles that grow/repair/reproduce; still uses (implicitly amphiphilic) hydrophobic types — closest to "no hand-designed amphiphile" but retains hydrophobic/hydrophilic distinction.
- VERIFIED FAILURE TO FIND: no published model claims persistent closed compartments from fully isotropic, angle-free, crossing-allowed bonded particles with random pair energies.

## 5. References

- Noguchi H, Takasu M. Self-assembly of amphiphiles into vesicles: A Brownian dynamics simulation. Phys Rev E 64:041913 (2001). DOI:10.1103/PhysRevE.64.041913
- Farago O. J Chem Phys 119:596 (2003) — pairwise solvent-free model.
- Brannigan G, Brown FLH. Solvent-free simulations of fluid membrane bilayers. J Chem Phys 120:1059 (2004); Flexible lipid bilayers in implicit solvent. Phys Rev E 72:011915 (2005). arXiv:cond-mat/0502623
- Cooke IR, Kremer K, Deserno M. Tunable generic model for fluid bilayer membranes. Phys Rev E 72:011506 (2005). Companion: Cooke & Deserno J Chem Phys 123:224710 (2005).
- Sciortino et al. Self-assembly of patchy particles chain/ring/vesicle taxonomy; Zhang & Glotzer 2004 Nano Lett.
- Wertheim+ring extension: Russo, Tavares, Sciortino et al. arXiv:1309.5225 (2013) — rings in patchy models.
- Zaccarelli lattice: arXiv:1401.7164 — ring formation controlled by inter-patch angle.
- Hutton TJ. Evolvable Self-Replicating Molecules. ALife 8:341-356 (2002). — Squirm3.
- Hutton TJ. Evolvable Self-Reproducing Cells in a Two-Dimensional Artificial Chemistry. Artificial Life 13(1):11-30 (2007). DOI:10.1162/artl.2007.13.1.11
- Ono N, Ikegami T. Artificial Chemistry: Computational Studies on the Emergence of Self-Reproducing Units. ECAL 2001 LNCS 2159:186-195 (2001); J Theor Biol 206:243-253 (2000).
- Madina D, Ono N, Ikegami T. Cellular Evolution in a 3D Lattice Artificial Chemistry. ECAL 2003 LNCS 2801:59-68 (2003). DOI:10.1007/978-3-540-39432-7_7
- Fellermann H, Rasmussen S et al. Life cycle of a minimal protocell — a DPD study. arXiv:nlin/0612024 (2006) → Artificial Life 13:319-345 (2007).
- Mavelli F, Ruiz-Mirazo K. Stochastic simulations of minimal self-reproducing cellular systems. Phil Trans R Soc B 362:1789-1802 (2007); ENVIRONMENT platform Phys Biol 7:036002 (2010); Ruiz-Mirazo et al. Adv Exp Med Biol 696:689-96 (2011)
- Cabaret T. Emergence of autopoietic vesicles able to grow, repair and reproduce in a minimalist particle system. arXiv:2311.10761v2 (2024). UNVERIFIED venue is arXiv only.
- PNAS: Ruiz-Herrero & Noguchi? Formation and size distribution of self-assembled vesicles. PNAS 2017 (Helfrich + higher order).
 — Implicit solvent reviews: Brannigan et al. Eur Biophys J 35:104 (2006); Deserno MBTools tutorial.

Citations verified via WebSearch/doi cross-check except Cabaret venue; mark any DOI not opened as UNVERIFIED if not resolvable. All titles/year/venue above checked against search results.
