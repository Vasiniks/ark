# ADR-0005: Minimal laws; complexity from combinatorics

- Date: 2026-12-18 · Status: accepted

## Context
Owner: "be a bit experimental or simplistic with the chem — but if you want emergence you'd still need a lot of complexity." Real chemistry has few laws; its complexity comes from huge numbers of atoms and combinatorial bonding. Prior systems (Cabaret 2024: 4 types, 2 reactions) got vesicles from very little.

## Decision
- Complexity must come from the **state space** (many atoms, many possible bonded graphs, random constants), not from many rules.
- Spec v0.1 is deliberately minimal: typed atoms, soft repulsion + trait-based pair attraction, bonds with valence limits and trait-based bond energies, bond form/break moves with detailed balance and barriers, generic environment-dependent catalysis, and chemostat "vents" for driving.
- Left OUT of v0.1 on purpose: bond-angle stiffness, internal excited states, concentration fields, charge. Each may be added only when an experiment fails in a way that shows it is needed, and the addition gets its own ADR citing that experiment.

## Consequences
Fewer knobs, cleaner science, faster code. Risk: v0.1 may be too poor to form membranes. That is itself a result, and the documented path to v0.2.
