"""§3 Chemistry: traits -> interaction tables (spec v0.2: traits are angles).

A chemistry is K, valences, type fractions and per-type traits (§3.1). Each type
t has three angles θ_t (contact), φ_t (bond), ψ_t (catalysis). All interaction
constants come from traits by fixed formulas:
  eps[a, b]     §3.2 ε_ab = ε0 cos(θ_a + θ_b)
  B[a, b]       §3.3 B_ab = −B1 cos(φ_a + φ_b)            (bonds in [−B1, +B1])
  lam[c, a, b]  §3.4 λ_c(a, b) = κ0 max(0, cos(ψ_c − φ_a − φ_b))^n_cat
  valence[t]    §2.3
Track B chemistries are drawn from the §3.5 prior with Philox keyed by
(chemistry_seed, CHEM). Track A ("designed", always labelled) may give traits or
explicit tables (overriding the traits-derived ones).

§3.5 draw layout (counter = (group, t, sub, 0), key = derive_key(seed, CHEM)):
  K:          group 0, t = 0, sub 0 -> u53(w0, w1); K = 3 + floor(6 u)
  angles:     group 1, t, sub 0 -> θ_t = 2π u53(w0, w1), φ_t = 2π u53(w2, w3);
              group 1, t, sub 1 -> ψ_t = 2π u53(w0, w1)
  valence:    group 2, t, 0 -> u53(w0, w1); categorical {1:.2, 2:.4, 3:.3, 4:.1}
              by cumulative thresholds (u < .2 -> 1, < .6 -> 2, < .9 -> 3, else 4)
  Dirichlet:  group 3, t, 0 -> u53(w0, w1); g_t = −ln(1 − u) (Gamma(1) = Exp(1));
              fractions f_t = g_t / Σ g
  counts:     largest-remainder rounding of f_t · N, ties by type index.
SPEC-AMBIGUITY: the word-to-draw assignment above is ours unless the spec fixes it.

ADR-0017 candidate law (PROPOSED; only used when the run's law_bend_noncross flag is on):
per-type bending constants κ_t ~ U[0, κ_max], ψ0_t ~ U[ψ0_min, ψ0_max] are drawn from a
SEPARATE Philox stream, key = derive_key(chemistry_seed, BEND = 10), counter (0, t, 0, 0):
  κ_t = κ_max · u53(w0, w1),  ψ0_t = ψ0_min + (ψ0_max − ψ0_min) · u53(w2, w3).
The CHEM stream above is not touched, so every v0.2.3 draw is unchanged. Track A may give
"kappa" and "psi0" (radians) per type explicitly; a designed chemistry without them has
κ = 0 (no bending; segment repulsion still applies when the flag is on).

Spec v0.3-draft, ADR-0022 (PROPOSED; only used when the run's law_excitation flag is on):
§3.6 excitation energy per type, drawn from the CHEM stream at a NEW group (review R2):
  E*:         group 4, t, 0 -> E*_t = E*_lo + (E*_hi − E*_lo) · u53(w0, w1)
Groups 0–3 are frozen, so K, traits, valences, fractions and the ε, B, λ tables of every seed
are exactly the v0.2.3 ones (a test checks the hash). Track A gives "Estar" per type directly.

Spec v0.4-draft, ADR-0023 (PROPOSED; only used when the run's law_kinetic_lock flag is on):
§3.1 addition, a kinetic angle per type, drawn from the CHEM stream at another NEW group:
  χ:          group 5, t, 0 -> χ_t = 2π · u53(w0, w1)
§3.7 lock table ΔG[a, b] = G1 · max(0, cos(χ_a + χ_b))^n_cat (n_cat = 8, the §3.4 exponent), so
G0(a, b) = G0 + ΔG_ab. Groups 0–4 are frozen: K, traits, valences, fractions, ε, B, λ and E* of
every seed are exactly the v0.3 ones (a test checks the hash). Track A gives "chi" per type (the
table then follows the formula with the run's G1) or the table "dG" (K×K, ≥ 0, symmetric; used as
given, G1 does not enter). A G0(a, b) table is given as dG = G0(a, b) − G0.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .config import DEFAULT_PHYSICS, Physics
from .rng import PURPOSE_CHEM, Purpose, derive_key, philox_py

VALENCE_CUM = (0.2, 0.6, 0.9, 1.0)  # §3.5 categorical over valence 1..4


def _u53(w0: int, w1: int) -> float:
    return ((w0 >> 5) * 67108864.0 + (w1 >> 6)) * (1.0 / 9007199254740992.0)


TWO_PI = 6.283185307179586


def round_counts(fractions: np.ndarray, N: int) -> np.ndarray:
    """§3.5 counts sum to N: largest remainder — floor(f·N), then +1 to the
    types with the largest fractional parts, ties by lower type index (v0.2).
    A type may get 0 atoms."""
    f = np.asarray(fractions, dtype=np.float64)
    raw = f * N
    base = np.floor(raw).astype(np.int64)
    rem = int(N - base.sum())
    frac = raw - base
    order = sorted(range(len(f)), key=lambda t: (-frac[t], t))
    for t in order[:rem]:
        base[t] += 1
    return base


@dataclass
class Chemistry:
    K: int
    valence: np.ndarray            # int32[K]
    fractions: np.ndarray          # float64[K]
    eps: np.ndarray                # float64[K, K]
    B: np.ndarray                  # float64[K, K]
    lam: np.ndarray                # float64[K, K, K]  lam[c, a, b]
    track: str = "B"               # "B" random prior, "A" designed (labelled)
    seed: int | None = None
    traits: dict | None = None     # {"theta": [...], "phi": [...], "psi": [...]}
    label: str = ""
    counts_override: list | None = field(default=None)
    kappa: np.ndarray | None = None    # ADR-0017 Track A overrides (per type); None -> drawn / 0
    psi0: np.ndarray | None = None
    Estar: np.ndarray | None = None    # ADR-0022 §3.6 Track A override (per type); None -> drawn
    chi: np.ndarray | None = None      # ADR-0023 §3.1 Track A kinetic angles (per type); None -> drawn
    dG: np.ndarray | None = None       # ADR-0023 §3.7 Track A lock table ΔG[K, K]; overrides chi

    # ---------------------------------------------------------------- ADR-0023
    @staticmethod
    def draw_kinetic_angles(seed: int, K: int) -> np.ndarray:
        """§3.1 (v0.4-draft, ADR-0023) χ_t = 2π u53(w0, w1) from CHEM group 5, counter (5, t, 0, 0)."""
        key = derive_key(seed, PURPOSE_CHEM)
        out = np.zeros(K)
        for t in range(K):
            w = philox_py([5, t, 0, 0], key)
            out[t] = TWO_PI * _u53(w[0], w[1])
        return out

    @staticmethod
    def lock_from_angles(chi, G1: float, phys: Physics = DEFAULT_PHYSICS) -> np.ndarray:
        """§3.7 ΔG_ab = G1 · max(0, cos(χ_a + χ_b))^n_cat. χ_a + χ_b is one IEEE addition (commutative),
        so the table is bit-symmetric in (a, b)."""
        c = np.asarray(chi, dtype=np.float64)
        return float(G1) * np.maximum(0.0, np.cos(c[:, None] + c[None, :])) ** phys.n_cat

    def kinetic_angles(self) -> np.ndarray | None:
        """χ[K]: explicit Track A values, else the Track B §3.1 group-5 draw; None for a Track A
        chemistry that gives neither χ (it may still give the table dG)."""
        if self.chi is not None:
            return np.asarray(self.chi, dtype=np.float64).reshape(self.K)
        if self.track == "B":
            return self.draw_kinetic_angles(int(self.seed), self.K)
        return None

    def lock_table(self, phys: Physics = DEFAULT_PHYSICS) -> np.ndarray:
        """ΔG[K, K] for the §6.3 v0.4-draft barriers: an explicit Track A table, else the §3.7 formula
        from χ (Track A values or the Track B draw) with G1 = phys.G1."""
        if self.dG is not None:
            dG = np.asarray(self.dG, dtype=np.float64).reshape(self.K, self.K)
        else:
            chi = self.kinetic_angles()
            if chi is None:
                raise ValueError("ADR-0023 §3.1: a Track A (designed) chemistry must give chi (per type) or the "
                                 "lock table dG when the kinetic-lock law is on")
            dG = self.lock_from_angles(chi, phys.G1, phys)
        assert np.all(np.isfinite(dG)) and np.all(dG >= 0.0), "§3.7: lock ΔG_ab ≥ 0"
        assert np.array_equal(dG, dG.T), "§3.7: lock table must be symmetric (bit-exact)"
        return np.ascontiguousarray(dG)

    # ---------------------------------------------------------------- ADR-0022
    @staticmethod
    def draw_excitation(seed: int, K: int, phys: Physics = DEFAULT_PHYSICS) -> np.ndarray:
        """§3.6 (v0.3-draft, ADR-0022) E*_t from CHEM group 4, counter (4, t, 0, 0)."""
        key = derive_key(seed, PURPOSE_CHEM)
        out = np.zeros(K)
        for t in range(K):
            w = philox_py([4, t, 0, 0], key)
            out[t] = phys.Estar_lo + (phys.Estar_hi - phys.Estar_lo) * _u53(w[0], w[1])
        return out

    def excitation_energies(self, phys: Physics = DEFAULT_PHYSICS) -> np.ndarray:
        """E*[K] for the §6.7 channel: explicit Track A values, else the Track B §3.6 draw."""
        if self.Estar is not None:
            es = np.asarray(self.Estar, dtype=np.float64).reshape(self.K)
        elif self.track == "B":
            es = self.draw_excitation(int(self.seed), self.K, phys)
        else:
            raise ValueError("ADR-0022 §3.6: a Track A (designed) chemistry must give Estar per type "
                             "when the excitation law is on")
        assert np.all(es > 0.0), "§3.6: E*_t > 0"
        return es

    # ---------------------------------------------------------------- ADR-0017
    @staticmethod
    def draw_bend(seed: int, K: int, phys: Physics = DEFAULT_PHYSICS):
        """ADR-0017 per-type κ_t, ψ0_t from Philox purpose BEND (layout in the module docstring)."""
        key = derive_key(seed, int(Purpose.BEND))
        kap = np.zeros(K)
        psi0 = np.zeros(K)
        for t in range(K):
            w = philox_py([0, t, 0, 0], key)
            kap[t] = phys.kappa_max * _u53(w[0], w[1])
            psi0[t] = phys.psi0_min + (phys.psi0_max - phys.psi0_min) * _u53(w[2], w[3])
        return kap, psi0

    def bend_params(self, phys: Physics = DEFAULT_PHYSICS):
        """(κ[K], ψ0[K]) for the ADR-0017 terms: explicit Track A values, else Track B draws,
        else κ = 0 (designed chemistry without bending constants)."""
        if self.kappa is not None or self.psi0 is not None:
            kap = np.zeros(self.K) if self.kappa is None else np.asarray(self.kappa, dtype=np.float64).reshape(self.K)
            psi0 = np.full(self.K, np.pi) if self.psi0 is None else np.asarray(self.psi0, dtype=np.float64).reshape(self.K)
        elif self.track == "B":
            kap, psi0 = self.draw_bend(int(self.seed), self.K, phys)
        else:
            kap, psi0 = np.zeros(self.K), np.full(self.K, np.pi)
        assert np.all(kap >= 0.0), "ADR-0017: κ ≥ 0"
        return kap, psi0

    # ---------------------------------------------------------------- tables
    @staticmethod
    def tables_from_traits(theta, phi, psi, phys: Physics = DEFAULT_PHYSICS):
        """§3.2–§3.4 fixed formulas (v0.2 angle traits)."""
        th = np.asarray(theta, dtype=np.float64)
        ph = np.asarray(phi, dtype=np.float64)
        ps = np.asarray(psi, dtype=np.float64)
        eps = phys.eps0 * np.cos(th[:, None] + th[None, :])                 # §3.2
        B = -phys.B1 * np.cos(ph[:, None] + ph[None, :])                    # §3.3
        # ψ_c − (φ_a + φ_b): the sum first, so the table is bit-symmetric in (a, b)
        arg = ps[:, None, None] - (ph[None, :, None] + ph[None, None, :])   # [c, a, b]
        lam = phys.kappa0 * np.maximum(0.0, np.cos(arg)) ** phys.n_cat     # §3.4
        return eps, B, lam

    # ---------------------------------------------------------------- Track B
    @classmethod
    def from_seed(cls, seed: int, phys: Physics = DEFAULT_PHYSICS) -> "Chemistry":
        """§3.5 random prior (draw layout in the module docstring)."""
        key = derive_key(seed, PURPOSE_CHEM)
        w = philox_py([0, 0, 0, 0], key)
        K = 3 + int(np.floor(6.0 * _u53(w[0], w[1])))
        th = np.zeros(K)
        ph = np.zeros(K)
        ps = np.zeros(K)
        val = np.zeros(K, dtype=np.int32)
        g = np.zeros(K)
        for t in range(K):
            w = philox_py([1, t, 0, 0], key)
            th[t] = TWO_PI * _u53(w[0], w[1])
            ph[t] = TWO_PI * _u53(w[2], w[3])
            w = philox_py([1, t, 1, 0], key)
            ps[t] = TWO_PI * _u53(w[0], w[1])
            wv = philox_py([2, t, 0, 0], key)
            uv = _u53(wv[0], wv[1])
            val[t] = 1 + next(i for i, c in enumerate(VALENCE_CUM) if uv < c or i == 3)
            wd = philox_py([3, t, 0, 0], key)
            g[t] = -np.log(1.0 - _u53(wd[0], wd[1]))
        fr = g / g.sum()
        eps, B, lam = cls.tables_from_traits(th, ph, ps, phys)
        return cls(K=K, valence=val, fractions=fr, eps=eps, B=B, lam=lam, track="B",
                   seed=int(seed), traits={"theta": th.tolist(), "phi": ph.tolist(), "psi": ps.tolist()},
                   label=f"random chemistry seed {seed}")

    # ---------------------------------------------------------------- Track A
    @classmethod
    def designed(cls, valence, fractions=None, counts=None, *, traits=None, eps=None, B=None,
                 lam=None, label="designed", kappa=None, psi0=None, Estar=None, chi=None, dG=None,
                 phys: Physics = DEFAULT_PHYSICS) -> "Chemistry":
        """Track A designed chemistry (always labelled as designed).

        Give either `traits` = {"theta","phi","psi"} (tables via §3.2–3.4) or explicit
        tables eps[K,K], B[K,K], lam[K,K,K] (missing ones default to 0). Give
        `fractions` (rounded per §3.5) or exact `counts`.
        """
        val = np.asarray(valence, dtype=np.int32)
        K = len(val)
        if traits is not None:
            e2, b2, l2 = cls.tables_from_traits(traits["theta"], traits["phi"], traits["psi"], phys)
            eps = e2 if eps is None else eps
            B = b2 if B is None else B
            lam = l2 if lam is None else lam
        eps = np.zeros((K, K)) if eps is None else np.asarray(eps, dtype=np.float64).reshape(K, K)
        B = np.zeros((K, K)) if B is None else np.asarray(B, dtype=np.float64).reshape(K, K)
        lam = np.zeros((K, K, K)) if lam is None else np.asarray(lam, dtype=np.float64).reshape(K, K, K)
        if counts is not None:
            c = np.asarray(counts, dtype=np.float64)
            fr = c / c.sum()
        else:
            fr = np.asarray(fractions if fractions is not None else np.ones(K) / K, dtype=np.float64)
            fr = fr / fr.sum()
        assert np.allclose(eps, eps.T) and np.allclose(B, B.T), "§3: tables must be symmetric"
        # make the symmetry exact to the bit (forward/reverse moves must see identical numbers)
        eps = 0.5 * (eps + eps.T)
        B = 0.5 * (B + B.T)
        lam = 0.5 * (lam + lam.transpose(0, 2, 1))
        assert np.allclose(lam, lam.transpose(0, 2, 1)), "§3.4: λ_c(a,b) must be symmetric in a,b"
        assert np.all(lam >= 0), "§3.4: catalytic lowering is non-negative"
        assert np.all((val >= 1) & (val <= 4)), "§2.3: valence in 1..4"
        if dG is not None:                       # ADR-0023 Track A lock table: symmetric to the bit
            dG = np.asarray(dG, dtype=np.float64).reshape(K, K)
            assert np.allclose(dG, dG.T), "§3.7: lock table must be symmetric"
            dG = 0.5 * (dG + dG.T)
            assert np.all(dG >= 0.0), "§3.7: lock ΔG_ab ≥ 0"
        if chi is not None:
            chi = np.asarray(chi, dtype=np.float64).reshape(K)
        return cls(K=K, valence=val, fractions=fr, eps=eps, B=B, lam=lam, track="A", seed=None,
                   traits=traits, label=f"[Track A, designed] {label}",
                   counts_override=None if counts is None else [int(x) for x in counts],
                   kappa=None if kappa is None else np.asarray(kappa, dtype=np.float64),
                   psi0=None if psi0 is None else np.asarray(psi0, dtype=np.float64),
                   Estar=None if Estar is None else np.asarray(Estar, dtype=np.float64),
                   chi=chi, dG=dG)

    # ---------------------------------------------------------------- misc
    def counts(self, N: int) -> np.ndarray:
        if self.counts_override is not None:
            c = np.asarray(self.counts_override, dtype=np.int64)
            assert c.sum() == N, "designed counts must sum to N"
            return c
        return round_counts(self.fractions, N)

    def to_dict(self) -> dict:
        d = {"track": self.track, "label": self.label, "K": self.K}
        if self.track == "B":
            d["seed"] = self.seed
            return d
        d["designed"] = {
            "valence": self.valence.tolist(),
            "fractions": self.fractions.tolist(),
            "counts": self.counts_override,
            "eps": self.eps.tolist(), "B": self.B.tolist(), "lam": self.lam.tolist(),
            "traits": self.traits, "label": self.label,
        }
        if self.kappa is not None:
            d["designed"]["kappa"] = np.asarray(self.kappa).tolist()
        if self.psi0 is not None:
            d["designed"]["psi0"] = np.asarray(self.psi0).tolist()
        if self.Estar is not None:
            d["designed"]["Estar"] = np.asarray(self.Estar).tolist()
        if self.chi is not None:
            d["designed"]["chi"] = np.asarray(self.chi).tolist()
        if self.dG is not None:
            d["designed"]["dG"] = np.asarray(self.dG).tolist()
        return d

    @classmethod
    def from_config(cls, spec: dict, phys: Physics = DEFAULT_PHYSICS) -> "Chemistry":
        """Build from a run config's "chemistry" entry."""
        if "designed" in spec:
            d = spec["designed"]
            lab = d.get("label", "designed")
            lab = lab.replace("[Track A, designed] ", "")
            return cls.designed(d["valence"], fractions=d.get("fractions"), counts=d.get("counts"),
                                traits=d.get("traits"), eps=d.get("eps"), B=d.get("B"),
                                lam=d.get("lam"), label=lab, kappa=d.get("kappa"), psi0=d.get("psi0"),
                                Estar=d.get("Estar"), chi=d.get("chi"), dG=d.get("dG"), phys=phys)
        return cls.from_seed(int(spec["seed"]), phys)
