# ARK

An artificial chemical universe in continuous 2D space, built to find out whether increasingly complex structures (self-organization, protocells, metabolism, heredity, evolution and eventually multicellular organization) can emerge from a small, fixed set of abstract chemical laws.

ARK does not reproduce Earth biochemistry. It defines its own internally consistent chemistry and lets the rest happen, or not.

## Foundational rules

1. **No predefined organisms.** There is no `Cell`, `Membrane`, or `Organism` in the simulation core.
2. **No predefined biological behavior.** No programmed reproduction, metabolism, locomotion, growth, or differentiation.
3. **No free matter or energy.** Every transformation obeys ARK's conservation and energy accounting.
4. **Continuous 2D space.** Everything lives in the same spatial substrate.
5. **Compositional complexity.** A small set of laws generates an open-ended molecular space; we do not enumerate reactions by hand.
6. **Observation never feeds back.** Detectors may label something "cell-like"; they can never make it behave like one.

## Research roadmap

| Phase | Objective | Success criterion |
| ----- | --------- | ----------------- |
| 0 | Define the laws | Written, internally consistent mathematical spec |
| 1 | Molecular chemistry | Novel molecular structures generated |
| 2 | Reaction chemistry | Valid reactions; catalysis emerges |
| 3 | Spatial chemistry | Diffusion, reaction, phase separation |
| 4 | Chemical networks | Persistent cycles, autocatalysis |
| 5 | Self-organization | Stable compartments without predefined membranes |
| 6 | Artificial metabolism | Self-maintaining chemical systems |
| 7 | Artificial reproduction | Heritable descendants with variation |
| 8 | Artificial evolution | Sustained population-level evolution |
| 9 | Multicellularity | Persistent cooperation and specialization |

## Where to look

- [Master plan](docs/MASTER_PLAN.md) · [Decisions](docs/DECISIONS.md) · [Spec v0.6: the laws](docs/spec/spec-v0.6.md)
- [Lab log](lab/LOG.md) · [Current state](handoffs/CURRENT.md) · [Related work](docs/research/related-work.md)
- Progress dashboard: `python3 tools/dashboard/server.py`, then open http://127.0.0.1:8420

## Status

Spec v0.6. Worlds of random chemistry can capture, carry and store energy; so far nothing shows that energy builds organisation. See the [latest report](docs/reports/2026-12-24-longer-and-wider.md) and [current state](handoffs/CURRENT.md).

## License

Apache-2.0. See [LICENSE](LICENSE).
