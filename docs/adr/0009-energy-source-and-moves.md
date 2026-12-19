# ADR-0009: v0.1 is driven by a temperature landscape; three reaction moves

- Date: 2026-12-18 · Status: accepted

## Context
The universe needs a free-energy supply that is fully accountable, and chemistry needs a way to pass energy from one bond to another (otherwise released energy only becomes heat, and nothing like metabolism is possible).

## Decision
- **Energy source**: hot vents. The local temperature T(x) is raised in disks; everywhere else is at T₀. Heat flowing from hot to cold is the only free-energy supply. It is booked per bath class; entropy production −Σ Q/T must be ≥ 0. Analogy: hydrothermal vents, or sun and space. Rejected for v0.1: chemical-potential "fuel" reservoirs. Those need a choice of which molecule is fuel, which is a design decision we want to avoid, and they break exact atom conservation inside the box.
- **Moves**: Form, Break and Swap (group transfer a–b + c → a + b–c). Swap is the minimal coupling that lets the energy of one bond pay for another. Nothing in it is specific to any molecule.
- **Kinetics**: a transition-state acceptance rule, exp(−[max(E_i, E_f) + G‡ − E_i]/kT), with catalysis lowering G‡ symmetrically. Detailed balance is exact at uniform T.

## Consequences
At uniform T, any persistent structure must be equilibrium structure (Exp-001 tests this). Any dissipative structure must be paid for by measured heat flow.
