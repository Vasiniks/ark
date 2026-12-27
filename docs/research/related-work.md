# Related work

Verified by a research agent on 2026-12-18 unless marked. Closest to ARK first.

| Work | Year | What it showed | Gap relative to ARK |
|---|---|---|---|
| Cabaret, "Emergence of autopoietic vesicles in a minimalist particle system", [arXiv:2311.10761](https://arxiv.org/abs/2311.10761); code: ThomasCabaret/SimulationSkeleton | 2023–24 | Continuous 2D, 4 particle types, 2 reactions; vesicles form, grow, repair, divide | Hardcoded curvature angle drives fission; no energy accounting; no graph chemistry |
| Hutton, "Evolvable self-reproducing cells in a two-dimensional artificial chemistry", Artif. Life 13:11–30 | 2007 | Membrane + genome cells copy and divide | Same-type copy rule builds heredity in; irreversible, free reactions |
| Hutton, "Evolvable self-replicating molecules in an artificial chemistry", Artif. Life 8:341–356 (squirm3) | 2002 | Templating replicator chains in 2D | Templating rules hardcoded |
| Ono & Ikegami, J. Theor. Biol. 206:243–253; ECAL 2001 | 2000–01 | Lattice protocells: self-assembling membranes, division | Lattice, fixed chemistry |
| Madina, Ono & Ikegami, ECAL 2003 | 2003 | 3D lattice version | Lattice |
| Mayer & Rasmussen, lattice molecular automaton, Int. J. Mod. Phys. C 9:157–177 | 1998 | Micelle self-assembly and self-reproduction | Lattice |
| Fellermann, Rasmussen, Ziock & Solé, Artif. Life 13:319–345 | 2007 | Minimal protocell life cycle in DPD | Tuned feeding; implicit energy |
| Benkö, Flamm & Stadler, J. Chem. Inf. Comput. Sci. 43:1085–1093 | 2003 | Graph-based toy model of chemistry | No space, no life |
| Andersen, Flamm, Merkle & Stadler, MØD (ICGT 2016; extensions 2025, arXiv:2509.01504) | 2016–25 | Graph-grammar chemistry, large reaction networks | Aspatial |
| Agüera y Arcas et al., "Computational Life", arXiv:2406.19108 | 2024 | Self-replicators emerge in random program soups | Programs, not chemistry |
| Kruszewski & Mikolov, combinatory chemistry (ALIFE 2020; Artif. Life, arXiv:2103.08245) | 2020–22 | Self-reproducing metabolisms in a conservative chemistry | Aspatial |
| Plantec et al., Flow-Lenia, arXiv:2212.07906 | 2023 | Mass-conserving Lenia | Fields, not chemistry |
| Sayama, Swarm Chemistry (2009); Hash Chemistry (2019); Structural Cellular Hash Chemistry, arXiv:2412.12790 | 2009–25 | Open-ended complexity growth experiments | Not thermodynamic chemistry |
| Sci. Rep. 2024, emergent cell-like shapes, arXiv:2204.09680 | 2024 | Cell-like shapes replicate on a hex lattice | Lattice |
| Kumar et al., ASAL, arXiv:2412.17799 | 2024 | Foundation models search for lifelike simulations | Search method, relevant to Track B |
| Hordijk & Steel, RAF sets, J. Theor. Biol. 227:451–461 | 2004 | Formal autocatalytic sets | Theory; use for detection |
| Segrè & Lancet, GARD; PNAS 97:4112 | 1998–2000 | Compositional inheritance | Aspatial |
| Assembly theory: Marshall et al. 2021, Nat. Commun. 12:3033; Sharma et al. 2023, Nature 622:321 | 2021–23 | Complexity metric | Contested; one metric among several |
| Reviews: Dittrich, Ziegler & Banzhaf 2001, Artif. Life 7:225; Bedau et al. 2000; Packard et al. 2019, Artif. Life 25:93 | — | Artificial chemistry and open-ended evolution | — |

**Conclusion (2026-12-18):** no work found combines graph-structured molecules, continuous 2D space, detailed-balance energy accounting and no hardcoded biology.

## Added 2026-12-26, while writing the paper (ADR-0031)
| Work | Why it matters to us | What it lacks compared with ARK |
|---|---|---|
| Sienkiewicz & Jędruch, DigiHive (*Artificial Life* 2023; thesis 2010) | The closest in physics: bonded particles in continuous 2D, mass and energy conserved, photons | Functions of structures are written in a programming language; no detailed balance in the thesis; no world without energy to compare with, as far as we read |
| Virgo, Ikegami & McGregor 2016 | The closest in its question: reversible, simple chemistries that organise into autocatalytic cycles | No space in the abstract; direct reactions suppressed |
| Ducharme et al. 2012 | Bond and internal energy, controlled supply and removal of energy | Read as an abstract only |
| Müller, Flamm & Stadler 2022 | When a reaction network can stand for real chemistry (matter, no perpetual motion) | Theory of networks, no space |

How each reference was checked: 2026-12-26-paper-references.md.
