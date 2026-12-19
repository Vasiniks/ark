# ADR-0004: Headline result is the random-chemistry map

- Date: 2026-12-18 · Status: accepted (owner chose this)

## Decision
- Three layers: **physics** (form of the laws; fixed by us), **chemistry** (the constants; drawn at random from a seed, never hand-tuned), **everything else** (emerges or doesn't).
- Each atom type gets a small vector of hidden traits; every interaction table is computed from traits. One chemistry = one seed.
- Track B (main result): sample ~1,000 chemistries, classify outcomes automatically, report the full distribution.
- Track A (existence proof): hand-designed chemistries are allowed but always labelled as designed.

## Consequences
Publishable even if nothing lifelike appears. Protects against cherry-picking.
