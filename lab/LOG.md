# ARK lab log

Append-only. Newest at the bottom. Each entry: what was done, what was decided, what failed.

## 2026-12-18 22:30 — Project start
- Owner shared the ARK concept: abstract graph chemistry in continuous 2D, aiming at emergent life and eventually multicellularity, with no predefined biology.
- Prior-art search (Ember): no system combines graph chemistry, continuous space, an energy ledger and no hardcoded biology. Closest is Cabaret 2023–24 (vesicles; hardcoded curvature; no energy). See docs/research/related-work.md.
- Created the public repo github.com/Vasiniks/ark.

## 2026-12-18 23:45 — Plan approved, M0 setup
- Research: compute stack (Taichi/jax-metal unhealthy on Metal; chose Rust+wgpu with a Python oracle); Cabaret/Hutton mechanisms; skills and conventions.
- Owner decisions: Apache-2.0; fully autonomous; headline = random-chemistry map; everything on the M2 Pro now, RTX 5070 later; chemistry as simple and experimental as possible; master dashboard on a local port; simulation samples by morning.
- Wrote CLAUDE.md, MASTER_PLAN, ADR-0001…0009, DECISIONS index, related work, research notes.
- Wrote spec v0.1 (docs/spec/spec-v0.1.md): minimal laws. Key choices: hot vents as the only energy source (ADR-0009); Swap move for energy transfer; transition-state kinetics with exact detailed balance.
- Preregistered exp-001 (dead universe) before any code exists.
- Dashboard build delegated to Fable.
