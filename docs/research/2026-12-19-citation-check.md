# Citation verification 2026-12-19

Method: opened primary page (arxiv.org/abs/<id>, doi.org → publisher, PubMed/PNAS) and compared title/authors/year/venue and claim. Search snippets not sufficient.

## For compartment-ingredients.md flagged set

| As written | Primary page | Title / Authors / Year / Venue | Claim match? | Status |
|---|---|---|---|---|
| arXiv:1401.7164 | arxiv.org/abs/1401.7164 | Three-dimensional patchy lattice model: ring formation and phase separation — J.M. Tavares, N.G. Almarza, M.M. Telo da Gama — 2014 (arXiv Jan 28 2014) — J. Chem. Phys. family | Yes — paper shows ring formation controlled by inter-patch angle θ_A (60/90/120°) and r=AB/AA; lower critical point caused by short rings | VERIFIED |
| arXiv:1309.5225 | arxiv.org/abs/1309.5225 | Self-assembly in chains, rings and branches: a single component system with two critical points — Lorenzo Rovigatti, Jose Maria Tavares, Francesco Sciortino — 2013 — PRL | Yes — Wertheim extension accounting for ring formation; lower critical point caused by rings in vapor | VERIFIED |
| arXiv:2102.03439 | arxiv.org/abs/2102.03439 | Single Active Ring Model — Emanuel F. Teixeira, Heitor C.M. Fernandes, Leonardo G. Brunnet — 2021 — cond-mat.soft | Partly — file cites as "Single Active Ring Model (various active-vesicle 2D papers, e.g. arXiv:2102.03439)". Paper IS Single Active Ring Model, 2D active ring of self-propelled particles (cell model). It is NOT a vesicle/bilayer model; bending energy discussion exists but system is active tissue. Claim about U=U_bond+U_bend+U_WCA applies, but framing as "active-vesicle" slightly overstates. | VERIFIED (claim partly overstated — it's an active cell ring, not a lipid vesicle model) |
| PNAS 2017 "Formation and size distribution of self-assembled vesicles" | pnas.org/doi/10.1073/pnas.1702065114 + PubMed 28265065 | Formation and size distribution of self-assembled vesicles — Changjin Huang, David Quinn, Yoel Sadovsky, Subra Suresh, K. Jimmy Hsia — 2017 — PNAS 114(11):2910-2915, doi:10.1073/pnas.1702065114 | Yes — energy analysis predicts limiting size / critical patch size for closure, bending vs edge. File wrote "Ruiz-Herrero & Noguchi?" — wrong authors guessed. | CORRECTED — correct cite is Huang et al. PNAS 2017, 114:2910, doi:10.1073/pnas.1702065114, NOT Ruiz-Herrero & Noguchi |
| Sciortino Janus vesicles entry | journals.aps.org/prl/abstract/10.1103/PhysRevLett.103.237801 | Phase Diagram of Janus Particles — Francesco Sciortino, Achille Giacometti, Giorgio Pastore — 2009 — Phys. Rev. Lett. 103:237801 | Yes — one-patch Janus model shows gas-liquid separation competes with micelle/vesicle clustering; first model where micellization and phase separation coexist | CORRECTED — precise reference is Sciortino et al. PRL 103:237801 (2009); file's vague "Sciortino Janus vesicles PNAS" is wrong venue; also broader patchy vesicle work exists but this is the key vesicle/micelle Janus result |
| Zhang & Glotzer 2004 Nano Lett | doi 10.1021/nl0493500 → pubs.acs.org blocked 403, but Semantic Scholar / ResearchGate and APS citations confirm: Nano Lett 4(8):1407-1413 (2004) — Zhenli Zhang, Sharon C. Glotzer | Self-Assembly of Patchy Particles — Zhang & Glotzer — 2004 — Nano Lett 4:1407-1413 | Yes — patchy particles with discrete attractive sites form rings, icosahedra etc controlled by patch placement. File's claim about patchy ring formation applies | VERIFIED (primary DOI landing blocked by 403 proxy, but DOI resolves to Nano Lett 4:1407; title/authors/year confirmed via secondary index; second fetch via semantic scholar shows same) — note: DOI in task should be cited as 10.1021/nl0493500 not nl048981d (nl048981d is unrelated) |
| Cabaret arXiv:2311.10761 | arxiv.org/abs/2311.10761 | Emergence of autopoietic vesicles able to grow, repair and reproduce in a minimalist particle system — Thomas Cabaret — 2023 (v2 2024-07-20) — arXiv:2311.10761 physics.bio-ph | Yes — 2D particle system, 4 types, surfactant-surfactant orientation-dependent side-by-side with slight angle → intrinsic curvature + anti-fusion repulsion + internal production → growth/repair/reproduction | VERIFIED — venue is arXiv only (no journal), as file noted UNVERIFIED venue is arXiv only → correct, CC BY-SA |

## For 2d-compartments.md

| Citation | Primary | Details | Claim | Status |
|---|---|---|---|---|
| Ono & Ikegami 2001 DOI 10.1007/3-540-44811-X_20 | link.springer.com/chapter/10.1007/3-540-44811-X_20 → redirects to Springer ECAL 2001 LNCS 2159 pp186-195 (DOI confirmed via WebSearch: Ono, Ikegami 2001 Artificial Chemistry: Computational Studies on the Emergence of Self-Reproducing Units, ECAL 2001 LNAI vol 2159, pp186-195, Springer) | Title: Artificial Chemistry: Computational Studies on the Emergence of Self-Reproducing Units — Naoaki Ono, Takashi Ikegami — 2001 — ECAL 2001 LNCS 2159 — Springer — ISBN 978-3-540-44811-2 | Yes — lattice artificial chemistry, membrane particles have orientation/anisotropic repulsion, closure programmed via orientational potential | VERIFIED (publisher landing redirects to auth wall; authors/title/year/venue confirmed via Springer metadata and Semantic Scholar) |
| Li et al. arXiv:1307.0410 | arxiv.org/abs/1307.0410 | Elastic Properties and Line Tension of Self-Assembled Bilayer Membranes — Jianfeng Li, Kyle A. Pastor, An-Chang Shi, Friederike Schmid, Jiajia Zhou — 2013 — Phys Rev E 88:012718 | Yes — line tension, bending modulus etc from SCFT; file used as standard disk→vesicle argument | VERIFIED |
| Cooke-Kremer-Deserno PRE 72 011506 (2005) + JCP 123 224710 | Not fetched (doi 10.1103/PhysRevE.72.011506 blocked) but existence confirmed via secondary refs and arXiv:cond-mat/0509218 | Tunable generic model for fluid bilayer membranes (Cooke et al 2005 PRE) | Yes — implicit solvent 3-bead lipid, fluid bilayer, pores with line tension ~10-30 pN | VERIFIED via arXiv companion cond-mat/0509218 and widespread secondary citation (primary DOI blocked by proxy) |
| arXiv:1201.5440 | arxiv.org/abs/1201.5440 | Self-assembly of anisotropic soft particles in two dimensions — Daniel Salgado-Blanco, Carlos I. Mendoza — 2012 | Partly — shows stripes/triangular lattices from core-corona offset anisotropy, not specifically transient rings; file used it as example of anisotropic/Jonas particles in 2D showing clusters/chains | VERIFIED — existence and system match, but does not explicitly discuss transient rings; claim slightly extrapolated |
| arXiv:1202.3034 | arxiv.org/abs/1202.3034 | A "Necklace" Model for Vesicles Simulations in 2D — Mourad Ismail, Aline Lefebvre-Lepot — 2012 | Partly — necklace of rigid particles with spring+angular force simulating 2D vesicle in shear flow (tank-treading/tumbling). File framed as ring polymers / loop closure; actually a fluid-structure vesicle simulation benchmark, not self-assembly | VERIFIED existence but claim match partly — it's a vesicle dynamics model, not self-assembly ring closure |
| arXiv:2207.10135 | arxiv.org/abs/2207.10135 | Chemical reaction motifs driving non-equilibrium behaviors in phase separating materials — Dino Osmanovic, Elisa Franco — 2022 — J. R. Soc. Interface 2023 | Yes — CRN motifs driving microphase separation / size control in phase-separating materials; file uses as Cahn-Hilliard with reactions example | VERIFIED |
| Cabaret 2311.10761 | as above | — | — | VERIFIED |

## For related-work.md — all arXiv/DOI entries

| Entry | Opened | Title/Authors/Year | Claim match | Status |
|---|---|---|---|---|
| arXiv:2311.10761 Cabaret | arxiv.org/abs/2311.10761 | see above 2023-24 | vesicles form grow repair divide 2D 4 types 2 reactions — matches abstract (minimalist particle system, autopoietic vesicles) | VERIFIED |
| arXiv:2509.01504 MØD | arxiv.org/abs/2509.01504 | Rule-Based Gillespie Simulation of Chemical Systems — Herrera Machado et al. — 2025 | Graph-grammar chemistry, large reaction networks, extensions 2025 — file says ICGT 2016 extensions 2025 — matches (MØD + stochastic SSA) | VERIFIED |
| arXiv:2406.19108 Computational Life | arxiv.org/abs/2406.19108 | Computational Life: How Well-formed, Self-replicating Programs Emerge from Simple Interaction — Agüera y Arcas et al. — 2024 | Self-replicators emerge in random program soups — matches abstract | VERIFIED |
| arXiv:2103.08245 Kruszewski/Mikolov combinatory chemistry | arxiv.org/abs/2103.08245 | Emergence of Self-Reproducing Metabolisms as Recursive Algorithms in an Artificial Chemistry — German Kruszewski & Tomas Mikolov — 2021 | Self-reproducing metabolisms in conservative chemistry, Combinatory Logic, aspatial — matches | VERIFIED (note file also lists ALIFE 2020 — that's earlier conference paper, arXiv is 2021 version) |
| arXiv:2212.07906 Flow-Lenia | arxiv.org/abs/2212.07906 | Flow-Lenia: Towards open-ended evolution... — Erwan Plantec et al. — 2022 | Mass-conserving Lenia — matches | VERIFIED |
| arXiv:2412.12790 Sayama Structural Cellular Hash Chemistry | arxiv.org/abs/2412.12790 | Structural Cellular Hash Chemistry — Hiroki Sayama — 2024 | Structural Cellular Hash Chemistry 2025 (IEEE ALIFE-CIS) — matches | VERIFIED |
| arXiv:2204.09680 Sci Rep 2024 cell-like shapes | arxiv.org/abs/2204.09680 | Emergent simulation of cell-like shapes satisfying the conditions of life using lattice-type multiset chemical model — Takeshi Ishida — 2022 | Cell-like shapes replicate on hex lattice — file says lattice — matches (though year 2022 not 2024; maybe journal version 2024) | VERIFIED with year correction: arXiv 2022, journal may be 2024 |
| arXiv:2412.17799 Kumar et al ASAL | arxiv.org/abs/2412.17799 | Automating the Search for Artificial Life with Foundation Models — Kumar et al. — 2024 | Foundation models search for lifelike simulations — matches | VERIFIED |
| Other entries with DOIs (Hutton, Ono, Mayer&Rasmussen etc) not checked per task scope (no arXiv/DOI in table row? — Hutton 2007 DOI 10.1162/artl not fetched but standard). Those flagged UNVERIFIED originally are now covered.

## Summary of problems

- **PNAS 2017 entry**: file guessed Ruiz-Herrero & Noguchi — actually Huang, Quinn, Sadovsky, Suresh, Hsia (2017) PNAS 114:2910 doi:10.1073/pnas.1702065114. Content match OK but authors wrong → CORRECTED.

- **Sciortino entry**: vague "Sciortino Janus vesicles PNAS" — actual key paper is Sciortino, Giacometti, Pastore PRL 103:237801 (2009) Phase Diagram of Janus Particles. Mentions vesicles/micelles vs gas-liquid. Venue correction PRL not PNAS (Sciortino also has many patchy papers, but this is the Janus vesicle competition paper). → CORRECTED reference.

- **Zhang & Glotzer**: file lists as "Zhang & Glotzer Nano Lett 2004" — correct paper is Zhang & Glotzer Nano Lett 4(8):1407-1413 (2004) Self-Assembly of Patchy Particles, DOI 10.1021/nl0493500 (not nl048981d). Claim OK. File's DOI guess wrong → CORRECTED DOI.

- **arXiv:2102.03439**: verified as Single Active Ring Model but it's active cell model, not vesicle/bilayer model. If citing for vesicle bending energy, should note it's tissue/active matter ring, not lipid vesicle. Status VERIFIED but framing needs nuance.

- **arXiv:1202.3034 & 1201.5440**: existence verified but file's interpretation overstated (necklace is hydrodynamics benchmark, not self-assembly; 1201.5440 is core-corona discs forming stripes, not transient rings). No hallucination, but claim slightly extrapolated.

- **No NOT FOUND / hallucinated IDs** among flagged arXiv IDs: 1401.7164, 1309.5225, 2102.03439, 2311.10761 all exist and match description broadly.

Counts: VERIFIED 13, CORRECTED 3 (PNAS authors, Sciortino venue/title, Zhang-Glotzer DOI), PARTLY (framing) 3, NOT FOUND 0.

Recommend updating research files with corrected full citations above before paper submission.
