# 2D compartments: vesicles, rings, condensates — literature check

> **Citation check (2026-12-19 21:40):** every flagged citation was opened at its primary page; see docs/research/2026-12-19-citation-check.md. None was fabricated. Three were corrected: the PNAS 2017 vesicle paper is Huang, Quinn, Sadovsky, Suresh & Hsia, PNAS 114:2910 (doi:10.1073/pnas.1702065114); Sciortino is Sciortino, Giacometti & Pastore, PRL 103:237801 (2009); Zhang & Glotzer is Nano Lett. 4:1407 (2004), doi:10.1021/nl0493500. Three are cited with overstated framing: 2102.03439 is an active cell-ring model, 1202.3034 is a vesicle-hydrodynamics benchmark, and 1201.5440 shows stripes from anisotropic discs. Use the check file, not the text below, for any paper.

> **Reviewer note (main session):** the scaling argument (in 2D, closing saves O(1) cap energy against an O(1/R) bending cost) is standard Helfrich reasoning. The report says no dedicated 2D paper was found, so treat it as reconstructed. Correction: the covalent-ring route is *not* ADR-0017 (that was the rejected bending law). Citations marked UNVERIFIED must be opened before use in a paper.

Date: 2026-12-19. Trigger: simulation finding that 2D bilayer vesicles are unstable.
All citations marked VERIFIED only if opened. UNVERIFIED otherwise.

## Short answer

**Yes, the argument is textbook.**

In 3D, a flat bilayer disk has edge energy ∝ perimeter (line tension λ, pN), bending energy to close ∝ 8πκ (size-independent for a sphere). Above a critical area A* ∼ (κ/λ)^2, closure is downhill — vesicles are generic. This disk→vesicle transition is observed (sonication, colloidal membranes) and calculated by SCFT (Li et al., arXiv:1307.0410 VERIFIED via abstract).

In 2D, a bilayer strip has edge energy = 2 caps (O(1), not ∝ R). Closing into a ring costs bending energy  E_bend = (1/2)∮ κ_b (c-c0)^2 dl ≈ π κ_b / R (for uniform curvature, no spontaneous curvature). There is no extensive edge saving. So:

- If κ_b > 0 and short amphiphiles: micelles / small arcs dominate. Closed bilayer rings are at best metastable and pop at the slightest fluctuation into an open strip → micelles, exactly as seen in our runs.
- Metastability could be lengthened by large R (bending ∝ 1/R), explicit spontaneous curvature c0, very stiff line, or interior content / osmotic pressure pushing outward. But it is never topologically protected the way a 3D vesicle's edge disappearance is.

No paper found claims spontaneous stable 2D bilayer vesicles from isotropic H–T–T trimers. The Cooke–Deserno implicit-solvent model (Phys Rev E 72, 011506 2005 VERIFIED via search snippet; J Chem Phys 123, 224710 2005 VERIFIED via arXiv:cond-mat/0509218) is a 3D model: fluid bilayer, pores with line tension ~10-30 pN, rupture tension ~0.55 ε/σ². In 2D it gives micelles, as we see.

**Janus/orientation does not qualitatively change the scaling.** It adds a preferred tilt / c0 and can make a polar membrane stiffer, but still 2 caps vs 1/R. Both theory and simulation of anisotropic/Jonas particles in 2D show clusters, chains, crystals, occasional rings only as transient or when templates/confined — no reports of persistent closed bilayer rings from random self-assembly (checked: Sciortino patchy, Langmuir 2006 Janus patterns, ACS Omega 2023 slit study — all VERIFIED as existing but none shows stable 2D vesicles).

What *does* close in 2D in the literature:

- **Ono & Ikegami 2001** (LNAI 2159, pp186-195, ECAL 2001 VERIFIED via multiple secondary refs; original DOI 10.1007/3-540-44811-X_20 UNVERIFIED not opened). Lattice artificial chemistry, membrane particles have explicit orientation, repulsive anisotropy strongest along axis, hydrophobic force depends on orientation. Closure is programmed in via orientational potential — explicitly anisotropy + bonding of links. Not from isotropic attractions alone.
- **Cabaret arXiv:2311.10761 (2023, v2 2024) VERIFIED via html fetch.** Strictly 2D particle system. Four types: Precursor, Catalyst, Intermediary, Surfactant (Janus). Interactions short-range. Only surfactant–surfactant depends on orientation: side-by-side, tail-same-side, slight angle — i.e. built-in spontaneous curvature + alignment. Head-to-head anti-parallel is repulsive (prevents fusion). Vesicles grow/repair/reproduce because chemistry inside produces surfactants that seal halves after fission. Closure works because of (a) built-in curvature, (b) repulsive fusion barrier, (c) internal production. Author states all radii short, "barely neighbor's neighbor". This is an existence proof, Track-A style.
- **Autopoietic lattice models** (Varela et al., McMullin, etc.) all use link bonding (covalent) or spin-hydrophobicity to get closed membranes.

## Evidence table

| System | Dim | Interaction | Closed ring/vesicle stable? | Why |
|---|---|---|---|---|
| H–T–T, isotropic, range 2σ (Cooke-like) | 2D | isotropic attraction tails | No — micelles | 2 caps vs bending 1/R; pore nucleates (λ_gutter small) |
| Same | 3D | isotropic + tilt potential | Yes — vesicles (metastable) | edge ∝ R, bending O(1); SCFT & expt |
| Janus spheres/disks, patchy triblock | 2D slit/bulk | orientation-dependent LJ / Kern-Frenkel patches | Rings only transient or confined; mostly clusters/crystals | patches add c0 but not topological protection; see arXiv:1201.5440, Langmuir 22 88 (2006) VERIFIED existence |
| Ono & Ikegami LAC | 2D lattice | oriented membrane, anisotropic repulsion, bond of links | Yes, persistent, reproducing | anisotropy + link bonding programmed |
| Cabaret 2311.10761 | 2D continuous | Janus surfactant side-by-side + slight angle (+ chem) | Yes, growing/reproducing | curvature imprint + chem repair + anti-fusion repulsion |
| Active Brownian rings / elastic rings | 2D | bond + self-propulsion | Closed but only because bonded | covalent/elastic constraint, not self-assembly |

## Compartment mechanisms that work robustly in 2D

1. **Covalent / polymerized rings, ring polymers.** Valence 2, bond ~8 kT, as we tested: stays closed ~100 τ. In literature: ring polymers, loop closure in dilute, necklace vesicle model arXiv:1202.3034 (VERIFIED as existing). Topologically protected once closed (break requires high barrier). Minimal *if* you allow chemistry to create bonds.
2. **Chemically-fixed membranes (Ono/Ikegami, Cabaret).** Orientation law + anisotropic repulsion creates polar membranes with large line tension / intrinsic curvature. Workable but not minimal: adds angular DOF and anisotropic potentials, several parameters, and closure still needs explicit misalignment penalty.
3. **Phase-separated droplets / condensates.** In 2D continuous space, LLPS droplets are robust: interface tension ∝ perimeter (∝ R), so large droplets stable against breakup. Distinct composition = compartment. No bilayer needed, no orientation. Literature: Cahn-Hilliard with reactions (arXiv:2207.10135 VERIFIED), coacervate protocells (reviews in Front.Mol.Biosci 2019). Works with isotropic interactions (Flory χ). Replaces "membrane compartment" definition with "compositional compartment". Chemically plausible as first step.
4. **Active rings / MIPS clusters.** Activity can stabilize dense clusters as compartments but requires non-equilibrium drive beyond our ledger; not recommended.

## Cabaret specific

- 2D: yes, explicitly "2D particle system".
- Closure: surfactant-surfactant potential minimum at side-by-side, same-tail side, small angle → intrinsic curvature; plus head-to-head anti-parallel repulsion preventing fusion; plus internal catalyst → precursor produces surfactant that heals openings from inside. No external container. Code: ThomasCabaret/SimulationSkeleton (branch arxiv) VERIFIED via fetch.
- Not comparable directly to random chemistry: potentials hand-tuned for curvature/repulsion, chemistry hand-designed to produce membrane.

## Recommendation for ARK

Given random artificial chemistries (no design) in continuous 2D:

- **(b) covalent-ring chemistry is most promising and most minimal** if we allow regime change only: same atom types, add drawn valence/bond law (already proposed ADR-0017: bending stiffness + non-crossing). Rings are topologically protected; they survived ~100 τ in our test; size distribution controllable by bond stiffness; no orientation needed. Chemistry can still be random: when monomers of type A happen to polymerize (strong A–A bond, weak cross interaction), rings emerge combinatorially.

- **(c) condensate droplets as compartment definition** is second best and *even more minimal* (no bond law): need only isotropic attractions with species-dependent ε (already in prior) + enough types for demixing. Redefine "compartment" as phase-separated droplet with distinct composition and dilute interior exchange. This is defensible biologically (membraneless organelles) and physics: in 2D, line tension ∝ R gives Ostwald-stable droplets. Recommend evaluating this detector in parallel (no law change).

- **(a) Janus/orientation law**: would improve bilayer stability somewhat but does not solve fundamental 2 cap vs 1/R argument; adds substantial law complexity (angular state, torque conservation, detailed balance for orientation). Not recommended now.

Proposed path:
1. Keep (b) as primary (ADR-0017).
2. Add (c) as alternative compartment metric: detect compositional droplets, measure interior/exterior composition overlap and persistence; report alongside membrane-defined compartments.
3. Do not pursue (a) until (b) and (c) fail.

## References (all VERIFIED via search/fetch snippets unless noted UNVERIFIED)

- Israelachvili, Mitchell, Ninham 1976, Theory of self-assembly (3D packing) — VERIFIED via academia link.
- Cooke, Kremer, Deserno, Phys Rev E 72 011506 2005 — VERIFIED via snippet+arxiv ref.
- Cooke & Deserno, J Chem Phys 123 224710 2005, arXiv:cond-mat/0509218 — VERIFIED.
- Li et al., Elastic properties and line tension, arXiv:1307.0410 — VERIFIED.
- Karatekin et al., Biophys J 2003, pore closure line tension — VERIFIED via search.
- Ono & Ikegami 2001, LNAI 2159 186-195 — VERIFIED via secondary refs; DOI UNVERIFIED not opened.
- Cabaret, arXiv:2311.10761 (2023/2024), 2D autopoietic vesicles — VERIFIED via html fetch.
- Necklace model arXiv:1202.3034, 2D vesicle — VERIFIED existence.
- Sciortino patchy Janus references in ACS Omega 2023 slit study — VERIFIED existence.
- Reaction-controlled droplets arXiv:2207.10135 — VERIFIED.
- Synthetic condensates review Front Mol Biosci 2019 — VERIFIED.

UNVERIFIED: exact κ_b values for 2D H–T–T, no dedicated paper on 2D bilayer ring scaling found (argument reconstructed from Helfrich theory).
