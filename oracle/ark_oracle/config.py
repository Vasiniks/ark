"""Constants of the spec (§9) and the run configuration.

All physical constants live here and nowhere else. If the spec is revised,
edit `Physics` (and bump SPEC_VERSION); kernels read the constants through the
flat float64 array built by `Physics.as_array()` (indices `P_*` below), so no
kernel hard-codes a number from the spec.
"""
from __future__ import annotations

import dataclasses
import json
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

SPEC_VERSION = "v0.2.3"
# Recorded instead of SPEC_VERSION when the proposed §6.7 excitation channel is switched on
# (RunConfig.law_excitation, ADR-0022). With the law off the dynamics are v0.2.3 bit for bit (§6.8).
SPEC_VERSION_EXCITATION = "v0.3-draft"
# Recorded when the §3.7 kinetic lock is switched on with arm F and without light (RunConfig.law_kinetic_lock, ADR-0023),
# with or without the §6.7 channel. With G1 = 0 and arm A the dynamics are v0.3 bit for bit (§6.9).
SPEC_VERSION_KINETIC_LOCK = "v0.4-draft"
# Spec v0.4 "Run label" (ADR-0023 accepted with arm A, 2026-12-20): a run with the lock on and arm A is
# labelled v0.4. Arm F without light keeps "v0.4-draft" (arm F was adopted only together with light, spec v0.6);
# lock-on runs made before acceptance keep theirs.
SPEC_VERSION_LOCK_A = "v0.4"
# Recorded when the §6.7 light law is switched on (RunConfig.law_light, ADR-0024; it needs the excitation law)
# without the full v0.6 set below. With it off the dynamics are v0.4 (or the run's other label) bit for bit (§6.10).
SPEC_VERSION_LIGHT = "v0.5-draft"
# Spec v0.6 "Run label" (ADR-0024 light and ADR-0025 arm F, accepted as a pair 2026-12-21): excitation, kinetic
# lock with arm F, and light, all on. Runs made before acceptance keep "v0.5-draft"; their dynamics are the same.
SPEC_VERSION_V06 = "v0.6"


def spec_version_for(law_excitation: bool, law_kinetic_lock: bool, kinetic_lock_arm: str = "A",
                     law_light: bool = False) -> str:
    """The spec label of a run: v0.6 (excitation, lock with arm F, and light), v0.5-draft (any other light-on
    run), v0.4 (lock on, arm A), v0.4-draft (lock on, arm F, no light), v0.3-draft (excitation law only), else
    SPEC_VERSION."""
    if law_light:
        if law_excitation and law_kinetic_lock and str(kinetic_lock_arm).upper() == "F":
            return SPEC_VERSION_V06
        return SPEC_VERSION_LIGHT
    if law_kinetic_lock:
        return SPEC_VERSION_LOCK_A if str(kinetic_lock_arm).upper() == "A" else SPEC_VERSION_KINETIC_LOCK
    return SPEC_VERSION_EXCITATION if law_excitation else SPEC_VERSION


@dataclass(frozen=True)
class Physics:
    """§9 default physical constants (v0.2.1 core, ADR-0011; v0.2.3 reaction attempt rate,
    ADR-0015), plus §1 units."""

    # §1.1 units
    sigma: float = 1.0          # atom diameter
    mu: float = 1.0             # mobility
    T0: float = 1.0             # background temperature (k_B T0 = 1)
    # §4.1 non-bonded. v0.2.1 core: U_rep = (A_r/2)(1 − r/σ)² for r < σ
    A: float = 100.0            # A_r, core stiffness
    r_c: float = 2.0            # contact cut-off
    eps0: float = 1.5           # §3.2 ε_ab = ε0 cos(θ_a + θ_b)
    # §3.3 / §4.2 bonds: B_ab = −B1 cos(φ_a + φ_b)
    B1: float = 4.0
    k_s: float = 40.0
    r0: float = 1.0
    # §6 reactions
    r_react: float = 1.5
    r_cat: float = 2.0
    kappa0: float = 3.0         # §3.4 λ_c(a,b) = κ0 max(0, cos(ψ_c − φ_a − φ_b))^n_cat
    n_cat: int = 8
    G0: float = 4.0             # §6.3 Form/Break barrier
    G0s: float = 3.0            # §6.3 Swap barrier
    # §6.2 v0.2.3: reaction attempts per unit time. One sweep after every motion step;
    # a visited atom proposes with p_att = k_att·Δt (≤ P_ATT_MAX). An explicit p_att
    # overrides the derived value (tests and controls only, e.g. p_att = 0 for the
    # motion-only control); it is recorded in config.json and must also be ≤ P_ATT_MAX.
    k_att: float = 100.0        # attempt rate per atom, 1/τ
    p_att: float | None = None  # None -> k_att·dt
    # §5 integrator
    dt: float = 0.001
    density: float = 0.4
    # §8.1 bath-class threshold: "hot" when T > T0 + hot_threshold
    hot_threshold: float = 0.05
    # §8.2 ledger tolerance (relative, float64)
    ledger_rtol: float = 1e-9
    # ADR-0017 candidate law (PROPOSED; used only when RunConfig.law_bend_noncross is True).
    # Bending U = κ_t(1 − cos(ψ − ψ0_t)) with κ_t ~ U[0, kappa_max], ψ0_t ~ U[psi0_min, psi0_max]
    # drawn per type (Philox purpose BEND); non-crossing U_seg = (A_s/2)(1 − d/σ_s)² for d < σ_s.
    A_s: float = 100.0
    sigma_s: float = 0.5
    kappa_max: float = 20.0
    psi0_min: float = 2.0 * math.pi / 3.0
    psi0_max: float = math.pi
    # Spec v0.3-draft, ADR-0022 (PROPOSED; used only when RunConfig.law_excitation is True).
    # §6.7 excitation channel: a visited atom attempts with p_x = k_att·Δt (the §6.2 rate, no new
    # rate constant). An explicit p_x overrides the derived value (tests only; ≤ P_ATT_MAX, recorded).
    # §9: G_x is the flip barrier and the uncatalysed coupled barrier; §3.6 draws
    # E*_t ~ U[Estar_lo, Estar_hi] (units of k_B T0).
    G_x: float = 10.0  # ADR-0022 A1 (was 8)
    Estar_lo: float = 3.0
    Estar_hi: float = 7.0
    p_x: float | None = None    # None -> k_att·dt (law on); ignored (0) with the law off
    # Spec v0.4-draft, ADR-0023 (PROPOSED; used only when RunConfig.law_kinetic_lock is True).
    # §3.7 kinetic lock ΔG_ab = G1·max(0, cos(χ_a + χ_b))^n_cat; §9: G1 = G_x + κ0 − G0 = 9 (an anchor,
    # not derived at run time: overriding G_x does not change G1). G1 = 0 zeroes the lock table, so
    # with arm A the dynamics are exactly v0.3 (§6.9 nesting).
    G1: float = 9.0
    # Spec v0.6, ADR-0024 (accepted with ADR-0025 arm F; used only when RunConfig.law_light is True). §7.4 / §9: the
    # uniform light temperature at which the §6.7 Flip is accepted and booked (= T_v, not tuned).
    T_L: float = 3.0

    def __post_init__(self):
        pa = self.p_att_eff
        if not (0.0 <= pa <= P_ATT_MAX):
            src = "explicit p_att" if self.p_att is not None else f"k_att·dt = {self.k_att}·{self.dt}"
            raise ValueError(f"§6.2: p_att = {pa} ({src}) must be in [0, {P_ATT_MAX}]")

    @property
    def p_att_eff(self) -> float:
        """§6.2 v0.2.3 proposal probability per visited atom per sweep."""
        return float(self.p_att) if self.p_att is not None else self.k_att * self.dt

    def p_x_eff(self, law_on: bool) -> float:
        """§6.7 (v0.3-draft, ADR-0022) attempt probability per visited atom per step:
        0 with the law off (§6.8 nesting), else k_att·Δt or the explicit test override."""
        if not law_on:
            return 0.0
        px = float(self.p_x) if self.p_x is not None else self.k_att * self.dt
        if not (0.0 <= px <= P_ATT_MAX):
            raise ValueError(f"§6.7: p_x = {px} must be in [0, {P_ATT_MAX}]")
        return px

    def as_array(self) -> np.ndarray:
        p = np.zeros(N_PARAMS, dtype=np.float64)
        p[P_A] = self.A
        p[P_RC] = self.r_c
        p[P_KS] = self.k_s
        p[P_R0] = self.r0
        p[P_RREACT] = self.r_react
        p[P_RCAT] = self.r_cat
        p[P_G0] = self.G0
        p[P_G0S] = self.G0s
        p[P_PATT] = self.p_att_eff
        p[P_DT] = self.dt
        p[P_T0] = self.T0
        p[P_MU] = self.mu
        p[P_HOT] = self.hot_threshold
        p[P_SIGMA] = self.sigma
        p[P_AS] = self.A_s
        p[P_SIGS] = self.sigma_s
        p[P_PX] = 0.0                # set by Simulation from p_x_eff(law_on); 0 = §6.8 nesting
        p[P_GX] = self.G_x
        p[P_KAPPA0] = self.kappa0     # §6.3 v0.4-draft arm F cap on each Λ term (read only when P_ARMF = 1)
        p[P_ARMF] = 0.0               # set by Simulation: 1 = arm F (Λ_eff = min(Λ, κ0)), 0 = arm A / law off
        p[P_TL] = 0.0                 # set by Simulation: T_L with the light law on, 0 = off (§6.7 at T(x_b))
        return p

    def replace(self, **kw) -> "Physics":
        return dataclasses.replace(self, **kw)

    def to_dict(self) -> dict:
        d = dataclasses.asdict(self)
        d["p_att_effective"] = self.p_att_eff
        return d


P_ATT_MAX = 0.2                 # §6.2 v0.2.3 requirement

# Indices into the flat parameter array passed to numba kernels.
P_A, P_RC, P_KS, P_R0, P_RREACT, P_RCAT, P_G0, P_G0S, P_PATT, P_DT, P_T0, P_MU, P_HOT, P_SIGMA = range(14)
P_AS, P_SIGS = 14, 15            # ADR-0017 candidate terms (read only when the law flag is on)
P_PX, P_GX = 16, 17              # §6.7 v0.3-draft (ADR-0022): p_x (0 = channel off) and G_x
P_KAPPA0, P_ARMF = 18, 19        # §6.3 v0.4-draft (ADR-0023): κ0 and the arm flag (1 = arm F cap)
P_TL = 20                        # §6.7 (ADR-0024, spec v0.6): light temperature T_L (0 = light off)
N_PARAMS = 21
KINETIC_LOCK_ARMS = ("A", "F")   # ADR-0023 §6.3: A = Λ_eff = Λ (the §6.3 sum), F = Λ_eff = min(Λ, κ0)

DEFAULT_PHYSICS = Physics()


@dataclass
class RunConfig:
    """Everything needed to replay a run (ADR-0003: spec version + chemistry
    seed + run seed + git commit)."""

    run_id: str = ""
    experiment: str = ""
    N: int = 2000
    density: float = 0.4           # §9: L = sqrt(N / density) unless L given
    L: float | None = None
    steps: int = 1000
    run_seed: int = 1
    # {"seed": int} for Track B (§3.5) or {"designed": {...}} for Track A.
    chemistry: dict = field(default_factory=lambda: {"seed": 1})
    # §7.1 vents: list of {"x","y","R","T"} in absolute units (σ).
    vents: list = field(default_factory=list)
    dt: float | None = None        # None -> Physics.dt
    # §5 motion integrator: "lm" (Leimkuhler–Matthews, spec v0.2.2, ADR-0012) or
    # "euler" (Euler–Maruyama, v0.2.1; for comparison only, not the spec).
    integrator: str = "lm"
    n_obs: int = 100               # §11.2 observation interval (steps)
    n_check: int = 100             # §8.2/§8.4 ledger + atom check interval
    render_every: int = 0          # 0 = no rendering
    render_size: int = 640
    threads: int = 0               # numba threads; 0 = numba default
    checkpoint_every: int = 0      # 0 = no checkpoints
    snapshot_every: int = 0        # 0 = off; else snapshots/pos_<step>.f32 + bonds_<step>.i32 (engine format)
    physics_overrides: dict = field(default_factory=dict)  # tests only; recorded
    # ADR-0017 candidate law (PROPOSED, exp-005): bond bending stiffness + soft non-crossing
    # bond segments. False = spec v0.2.3 exactly (bit-identical).
    law_bend_noncross: bool = False
    # ADR-0022 proposed law (spec v0.3-draft): per-atom excited state e ∈ {0, 1}, energies E*_t
    # (§3.6) and the §6.7 excitation channel with p_x = k_att·Δt. False = spec v0.2.3 exactly
    # (bit-identical, §6.8). Track A designed chemistries must give "Estar" per type.
    law_excitation: bool = False
    # ADR-0023 proposed law (spec v0.4-draft): per-type kinetic angle χ_t (§3.1, CHEM group 5), the
    # §3.7 lock table ΔG_ab and the §6.3 barrier change for Form/Break and Swap. Independent of
    # law_excitation (the §6.7 coupled barrier is unchanged). False = the v0.3 code path exactly.
    # Track A designed chemistries must give "chi" (per type) or "dG" (K×K) when it is on.
    law_kinetic_lock: bool = False
    # ADR-0023 §6.3 arm: "A" Λ_eff = Λ (nests v0.3 at G1 = 0); "F" Λ_eff = min(Λ, κ0) per Λ term
    # (does not nest v0.3 wherever Λ > κ0; accepted by ADR-0025 together with light, spec v0.6). "F" requires
    # law_kinetic_lock.
    kinetic_lock_arm: str = "A"
    # ADR-0024 light law (accepted with ADR-0025 arm F, spec v0.6): the §6.7 Flip is accepted at the uniform light temperature
    # T_L (Physics.T_L) instead of T(x_b), and its heat is booked to its own "light" ledger line. Needs
    # law_excitation. False = the v0.4 code path exactly (bit-identical, §7.4).
    law_light: bool = False
    # exp-006 (Track A′, labelled prior-edge scan): global energy scalings applied to the drawn or
    # designed tables: B_ab -> scale_B·B_ab, ε_ab -> scale_eps·ε_ab. 1.0 = spec v0.2.3 exactly
    # (bit-identical; the multiplication is skipped).
    scale_B: float = 1.0
    scale_eps: float = 1.0
    # snapshots (snapshot_every > 0) are written only at steps ≥ snapshot_start (0 = from step 0)
    snapshot_start: int = 0
    # initial state: {} = the §-unspecified default lattice of free atoms (world.initial_state);
    # {"kind": "linear", "template": [t0, t1, ...], "n_mol": int, "bond_length": 1.0, "min_dist": 1.0}
    # = prebuilt straight molecules (Track A, exp-007; world.initial_molecules). N must equal
    # n_mol·len(template) and the chemistry's counts must match the template's.
    # {"kind": "vesicle", "template": [H, T, T], "n_mol": int, "lumen_radius": 6.0, "spacing": 1.0, ...}
    # = a pre-built bilayer ring at the box centre (world.vesicle_ring; molecules 0..n_membrane−1)
    # plus random straight molecules outside it (Track A, exp-007b).
    # {"kind": "rings", "n_ring": int, "ring_size": int, "bond_length": 1.0} = closed regular
    # polygons of one type on a grid (world.initial_rings; Track A, exp-008).
    init: dict = field(default_factory=dict)
    notes: str = ""

    @property
    def box(self) -> float:
        if self.L is not None:
            return float(self.L)
        return math.sqrt(self.N / self.density)

    def physics(self) -> Physics:
        p = DEFAULT_PHYSICS
        kw = dict(self.physics_overrides)
        if self.dt is not None:
            kw["dt"] = float(self.dt)
        return p.replace(**kw) if kw else p

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["L"] = self.box
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "RunConfig":
        names = {f.name for f in dataclasses.fields(cls)}
        return cls(**{k: v for k, v in d.items() if k in names})

    @classmethod
    def from_json(cls, path: str) -> "RunConfig":
        with open(path) as f:
            return cls.from_dict(json.load(f))
