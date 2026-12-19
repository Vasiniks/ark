# ADR-0001: Atoms as particles, molecules implicit

- Date: 2026-12-18 · Status: accepted

## Context
The original concept stored one concentration field per molecular species. Heredity depends on rare, unique molecules (one copy of a long polymer inside one compartment); a mean-field concentration smears that copy into nothing. A growing species list would also need millions of fields.

## Decision
- Atoms are discrete particles in continuous 2D space (periodic torus).
- Bonds are springs between atoms. A molecule is simply a connected cluster of bonded atoms. There is no species list inside the simulation loop.
- Canonical molecule identity (graph hashing) exists only in the observation layer, for counting and labelling.
- Concentration fields are allowed later only for abundant, small, featureless things (e.g. heat). Not in spec v0.1.
- Motion is overdamped Brownian dynamics in an implicit solvent.

## Consequences
+ Rare molecules and heredity are representable. + Scales on GPUs (cell lists). − Cost grows with atom count, not species count; total atom budget bounds what can emerge.
