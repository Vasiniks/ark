"""The time step loop: §5 move, §8.1 motion heat, §6 reaction sweep.

One step s (0-based):
  1. x' = move(x, F(x, S))                          §5 (LM: noise MOVE(s, i) and
                                                    MOVE(s+1, i); Euler: MOVE(s, i))
  2. cell list of x'; F', E' = forces_energies(x', S)
  3. §8.1 per atom, in index order: Δx_i = minimg(x'_i − x_i) (the LM or Euler displacement),
       Q_i = −½(F_i + F'_i)·Δx_i  (Sekimoto heat) booked at T(x_i), class of x_i;
       R  += (E'_i − E_i) − Q_i     (integrator residual line; Σ_i E'_i − E_i = ΔU_move)
       Σ_env −= Q_i / T(x_i)        (§8.4)
  4. reaction sweep at x' (step counter s; one sweep after every motion step,
     §6 v0.2). Each accepted reaction patches F', E' for the changed pair terms
     and books ΔE at the reaction point (§8.2).
  5. x, F, E <- x', F', E'
ADR-0017 candidate law (cfg.law_bend_noncross; default off = v0.2.3 bit-identical): step 2
adds bendseg.extra_forces (bending + segment forces and per-atom energies) to F', E', the
sweep includes those terms in ΔE and in its cache patches, and recompute_U adds them.
ADR-0022 proposed law (cfg.law_excitation; default off = v0.2.3 bit-identical, §6.8): after step 4
the §6.7 excitation channel runs (excitation.excite_sweep) on the per-atom state e (int8, all
ground initially); U is then U_total = U + Σ_i e_i E*_{t_i} (§4.4) in the identity below.
ADR-0023 proposed law (cfg.law_kinetic_lock; default off = the v0.3 code path, §6.9): the §6.2 sweep
reads the §3.7 lock table ΔG (zeros with the law off) and the arm flag P[P_ARMF] in its Form/Break
and Swap barriers (reactions.pair_barrier, swap_barrier). No state, energy or ledger term changes.
ADR-0024 proposed law (cfg.law_light; needs law_excitation; default off = the v0.4 code path, §7.4):
P[P_TL] = T_L and Q gets one more slot after the bath classes, the light line (index light_slot); the
§6.7 Flip is accepted at T_L and booked there. Motion, §6.2 and coupled moves never book to it.
Identity (§8.3): U(t) − U(0) = Σ_class Q_class (+ Q_light) + R. All accumulators are Kahan.
F and E are always consistent with the current (x, S) up to rounding, and a
checkpoint stores them so resumed runs are bit-identical.
"""
from __future__ import annotations

import numpy as np
from numba import njit

from .chemistry import Chemistry
from .config import KINETIC_LOCK_ARMS, P_ARMF, P_PX, P_TL, RunConfig
from .dynamics import integrator_id, move
from .bendseg import extra_energy, extra_forces
from .energy import forces_energies, total_energy
from .excitation import N_XTOTALS, excitation_keys, excite_sweep, excited_energy
from .ledger import bonds_consistent, booked_U, entropy_production, ledger_tolerance
from .reactions import N_TOTALS, kahan_add, n_rbins, reaction_keys, sweep
from .rng import PURPOSE_MOVE, derive_key
from .temperature import bath_classes, vents_array
from .world import CellList, build_cells, initial_molecules, initial_rings, initial_state, min_image, vesicle_ring


@njit(cache=True)
def advance(nsteps, step0, do_move, pos, pos_new, types, bonds, F, E, F_new, E_new, T_old, cls_old,
            valence, eps, Btab, lam, P, L, nc, cell_of, cell_start, cell_atoms, cell_fill,
            vents, vent_class, mk0, mk1, integrator, keys, Q, Qc, R, Rc, S, Sc,
            form_cnt, break_cnt, swap_cnt, totals, buf, bn, kap, bc0, bs0, kbuf,
            e, Estar, xkeys, xflip_cnt, xform_cnt, xbreak_cnt, xtotals, dG):
    N = pos.shape[0]
    for s in range(nsteps):
        step = step0 + s
        if do_move:
            move(pos, F, step, mk0, mk1, vents, vent_class, P, L, pos_new, T_old, cls_old, integrator)
            build_cells(pos_new, L, nc, cell_of, cell_start, cell_atoms, cell_fill)
            forces_energies(pos_new, types, bonds, L, nc, cell_of, cell_start, cell_atoms, eps, Btab, P,
                            F_new, E_new)
            if bn:
                extra_forces(pos_new, types, bonds, L, kap, bc0, bs0, P, F_new, E_new)
            for i in range(N):
                dx = min_image(pos_new[i, 0] - pos[i, 0], L)
                dy = min_image(pos_new[i, 1] - pos[i, 1], L)
                Qi = -0.5 * ((F[i, 0] + F_new[i, 0]) * dx + (F[i, 1] + F_new[i, 1]) * dy)
                kahan_add(Q, Qc, cls_old[i], Qi)
                kahan_add(R, Rc, 0, (E_new[i] - E[i]) - Qi)
                kahan_add(S, Sc, 0, -Qi / T_old[i])
            pos[:, :] = pos_new
            F[:, :] = F_new
            E[:] = E_new
        sweep(step, pos, types, bonds, valence, eps, Btab, lam, P, L, nc, cell_of, cell_start, cell_atoms,
              vents, vent_class, keys, F, E, Q, Qc, S, Sc, form_cnt, break_cnt, swap_cnt, totals, buf,
              bn, kap, bc0, bs0, kbuf, dG)
        if P[P_PX] > 0.0:      # §6.7 excitation channel (v0.3-draft, ADR-0022); p_x = 0 -> v0.2.3
            excite_sweep(step, pos, types, bonds, e, Estar, valence, eps, Btab, lam, P, L, nc, cell_of,
                         cell_start, cell_atoms, vents, vent_class, xkeys, F, E, Q, Qc, S, Sc, xflip_cnt,
                         xform_cnt, xbreak_cnt, xtotals, buf, bn, kap, bc0, bs0, kbuf)


class Simulation:
    """Holds the full state of one run and advances it."""

    def __init__(self, cfg: RunConfig, chem: Chemistry | None = None):
        self.cfg = cfg
        self.phys = cfg.physics()
        self.P = self.phys.as_array()
        self.L = float(cfg.box)
        self.chem = chem if chem is not None else Chemistry.from_config(cfg.chemistry, self.phys)
        counts = self.chem.counts(cfg.N)
        if cfg.init:
            ini = dict(cfg.init)
            if ini.get("kind") not in ("linear", "vesicle", "rings"):
                raise ValueError(f"unknown init kind {ini.get('kind')!r}")
            if ini["kind"] == "rings":          # exp-008: pre-built regular rings of one type
                tpl = [int(ini.get("atom_type", 0))] * int(ini["ring_size"])
                ini["n_mol"] = int(ini["n_ring"])
            else:
                tpl = [int(t) for t in ini["template"]]
            if int(ini["n_mol"]) * len(tpl) != cfg.N:
                raise ValueError("init: n_mol·len(template) must equal N")
            fixed = exclude = None
            if ini["kind"] == "vesicle":       # exp-007b: pre-built bilayer ring at the box centre
                if len(tpl) != 3:
                    raise ValueError("init vesicle: template must be a trimer (head first)")
                c = (0.5 * self.L, 0.5 * self.L)
                fixed, self.init_info = vesicle_ring(c, float(ini.get("lumen_radius", 6.0)),
                                                     float(ini.get("spacing", 1.0)), float(ini.get("bond_length", 1.0)))
                exclude = (c[0], c[1], self.init_info["outer_radius"] + float(ini.get("min_dist", 1.0)))
            if ini["kind"] == "rings":
                self.pos, self.types, self.bonds = initial_rings(
                    int(ini["n_ring"]), int(ini["ring_size"]), self.L, cfg.run_seed,
                    float(ini.get("bond_length", 1.0)), int(ini.get("atom_type", 0)))
            else:
                self.pos, self.types, self.bonds = initial_molecules(
                    tpl, int(ini["n_mol"]), self.L, cfg.run_seed, float(ini.get("bond_length", 1.0)),
                    float(ini.get("min_dist", 1.0)), fixed=fixed, exclude=exclude)
            if not np.array_equal(np.bincount(self.types, minlength=self.chem.K), counts):
                raise ValueError("init: template type counts differ from the chemistry's counts")
            deg = (self.bonds >= 0).sum(axis=1)
            if np.any(deg > self.chem.valence[self.types]):
                raise ValueError("init: a prebuilt atom exceeds its valence (§2.3)")
        else:
            self.pos, self.types, self.bonds = initial_state(counts, self.L, cfg.run_seed)
        self.N = self.pos.shape[0]
        K = self.chem.K
        self.valence = self.chem.valence.astype(np.int64)
        self.eps = np.ascontiguousarray(self.chem.eps, dtype=np.float64)
        self.Btab = np.ascontiguousarray(self.chem.B, dtype=np.float64)
        # exp-006 energy scalings (Track A′); skipped at 1.0 so v0.2.3 stays bit-identical
        if float(cfg.scale_eps) != 1.0:
            self.eps = np.ascontiguousarray(self.eps * float(cfg.scale_eps))
        if float(cfg.scale_B) != 1.0:
            self.Btab = np.ascontiguousarray(self.Btab * float(cfg.scale_B))
        self.lam = np.ascontiguousarray(self.chem.lam, dtype=np.float64)
        self.vents = vents_array(cfg.vents)
        self.vent_class, self.class_T, self.class_names = bath_classes(self.vents, self.phys.T0)
        self.mk = derive_key(cfg.run_seed, PURPOSE_MOVE)
        self.integrator = integrator_id(cfg.integrator)   # §5: "lm" (v0.2.2) or "euler" (comparison)
        self.keys = reaction_keys(cfg.run_seed)
        # ADR-0017 candidate law (default off)
        self.bn = bool(cfg.law_bend_noncross)
        if self.bn:
            kap, psi0 = self.chem.bend_params(self.phys)
        else:
            kap, psi0 = np.zeros(K), np.full(K, np.pi)
        self.kappa = np.ascontiguousarray(kap, dtype=np.float64)
        self.psi0 = np.ascontiguousarray(psi0, dtype=np.float64)
        self.bc0 = np.cos(self.psi0)
        self.bs0 = np.sin(self.psi0)
        self.kbuf = np.zeros(1 << 15, dtype=np.int64)
        # ADR-0022 proposed law (spec v0.3-draft; default off). e: §2.5 per-atom state, all ground.
        self.law_x = bool(cfg.law_excitation)
        self.p_x = self.phys.p_x_eff(self.law_x)
        if self.phys.p_x is not None and not self.law_x:
            raise ValueError("p_x override given but the excitation law (law_excitation) is off")
        self.P[P_PX] = self.p_x
        self.Estar = (np.ascontiguousarray(self.chem.excitation_energies(self.phys), dtype=np.float64)
                      if self.law_x else np.zeros(K))
        self.xkeys = excitation_keys(cfg.run_seed)
        # ADR-0023 proposed law (spec v0.4-draft; default off). ΔG: §3.7 lock table, zeros with the law
        # off; arm F caps each §6.3 Λ term at κ0 (P[P_ARMF] = 1). G1 = 0 with arm A nests v0.3 (§6.9).
        self.law_lock = bool(cfg.law_kinetic_lock)
        self.lock_arm = str(cfg.kinetic_lock_arm).upper()
        if self.lock_arm not in KINETIC_LOCK_ARMS:
            raise ValueError(f"ADR-0023: kinetic_lock_arm must be one of {KINETIC_LOCK_ARMS}, got {cfg.kinetic_lock_arm!r}")
        if not self.law_lock:
            if self.lock_arm != "A":
                raise ValueError("kinetic_lock_arm 'F' given but the kinetic-lock law (law_kinetic_lock) is off")
            if "G1" in cfg.physics_overrides:
                raise ValueError("G1 override given but the kinetic-lock law (law_kinetic_lock) is off")
        self.dG = (self.chem.lock_table(self.phys) if self.law_lock else np.zeros((K, K)))
        self.dG = np.ascontiguousarray(self.dG, dtype=np.float64)
        self.chi = self.chem.kinetic_angles() if self.law_lock else None
        self.P[P_ARMF] = 1.0 if (self.law_lock and self.lock_arm == "F") else 0.0
        # ADR-0024 proposed law (spec v0.5-draft; default off): §6.7 Flip at the uniform light temperature T_L,
        # heat on its own ledger line Q[light_slot] (after the bath classes). Off: P[P_TL] = 0, v0.4 exactly.
        self.law_light = bool(cfg.law_light)
        self.light_slot = len(self.class_T) if self.law_light else None
        if self.law_light:
            if not self.law_x:
                raise ValueError("ADR-0024: the light law (law_light) needs the excitation law (law_excitation)")
            TL = float(self.phys.T_L)
            if not (TL > 0.0 and np.isfinite(TL)):
                raise ValueError(f"§9: T_L = {TL} must be finite and > 0")
            self.P[P_TL] = TL
        elif "T_L" in cfg.physics_overrides:
            raise ValueError("T_L override given but the light law (law_light) is off")
        cut = max(self.phys.r_c, self.phys.r_react, self.phys.r_cat)
        if self.L < 2.0 * cut:
            raise ValueError(f"box L={self.L} too small for minimum image with cut-off {cut}")
        self.cells = CellList(self.N, self.L, cut)
        N = self.N
        self.pos_new = np.zeros_like(self.pos)
        self.F = np.zeros((N, 2))
        self.E = np.zeros(N)
        self.F_new = np.zeros((N, 2))
        self.E_new = np.zeros(N)
        self.T_old = np.zeros(N)
        self.cls_old = np.zeros(N, dtype=np.int64)
        nclass = len(self.class_T) + (1 if self.law_light else 0)    # + the ADR-0024 light line
        self.Q = np.zeros(nclass)
        self.Qc = np.zeros(nclass)
        self.R = np.zeros(1)
        self.Rc = np.zeros(1)
        self.S = np.zeros(1)
        self.Sc = np.zeros(1)
        nb = n_rbins(self.phys.r_react)
        self.nbins = nb
        self.form_cnt = np.zeros((K, K, nb), dtype=np.int64)
        self.break_cnt = np.zeros((K, K, nb), dtype=np.int64)
        self.swap_cnt = np.zeros((K, K, K, nb, nb), dtype=np.int64)
        self.totals = np.zeros(N_TOTALS, dtype=np.int64)
        self.e = np.zeros(N, dtype=np.int8)
        self.xflip_cnt = np.zeros((K, 2), dtype=np.int64)
        self.xform_cnt = np.zeros((K, K, nb), dtype=np.int64)
        self.xbreak_cnt = np.zeros((K, K, nb), dtype=np.int64)
        self.xtotals = np.zeros(N_XTOTALS, dtype=np.int64)
        self.buf = np.zeros(512, dtype=np.int64)
        self.step = 0
        self.initial_counts = np.bincount(self.types, minlength=K).astype(np.int64)
        self._refresh()
        self.U0 = self.recompute_U()
        self.checks: list[dict] = []

    # ------------------------------------------------------------------
    def _refresh(self):
        """Rebuild the cell list and F, E from scratch for the current state."""
        c = self.cells
        c.build(self.pos, self.L)
        forces_energies(self.pos, self.types, self.bonds, self.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms,
                        self.eps, self.Btab, self.P, self.F, self.E)
        if self.bn:
            extra_forces(self.pos, self.types, self.bonds, self.L, self.kappa, self.bc0, self.bs0, self.P,
                         self.F, self.E)

    def advance(self, nsteps: int, do_move: bool = True):
        c = self.cells
        advance(int(nsteps), int(self.step), bool(do_move), self.pos, self.pos_new, self.types, self.bonds,
                self.F, self.E, self.F_new, self.E_new, self.T_old, self.cls_old, self.valence, self.eps,
                self.Btab, self.lam, self.P, self.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms, c.cell_fill,
                self.vents, self.vent_class, np.uint64(self.mk[0]), np.uint64(self.mk[1]), np.int64(self.integrator), self.keys,
                self.Q, self.Qc, self.R, self.Rc, self.S, self.Sc, self.form_cnt, self.break_cnt, self.swap_cnt, self.totals,
                self.buf, np.int64(self.bn), self.kappa, self.bc0, self.bs0, self.kbuf,
                self.e, self.Estar, self.xkeys, self.xflip_cnt, self.xform_cnt, self.xbreak_cnt, self.xtotals,
                self.dG)
        self.step += int(nsteps)

    # ------------------------------------------------------------------ §8
    def recompute_U(self) -> float:
        c = self.cells
        U = float(total_energy(self.pos, self.types, self.bonds, self.L, c.nc, c.cell_of, c.cell_start,
                               c.cell_atoms, self.eps, self.Btab, self.P))
        if self.bn:
            Ub, Us = self.extra_U()
            U += Ub + Us
        if self.law_x:
            U += self.excited_U()             # §4.4 U_total (v0.3-draft, ADR-0022)
        return U

    def excited_U(self) -> float:
        """§4.4 Σ_i e_i E*_{t_i} (0 when the excitation law is off)."""
        if not self.law_x:
            return 0.0
        return float(excited_energy(self.types, self.e, self.Estar))

    def extra_U(self):
        """ADR-0017 (U_bend, U_seg) from scratch (0, 0 when the law is off)."""
        if not self.bn:
            return 0.0, 0.0
        Ub, Us = extra_energy(self.pos, self.types, self.bonds, self.L, self.kappa, self.bc0, self.bs0, self.P)
        return float(Ub), float(Us)

    def booked_U(self) -> float:
        """§8.3: U(0) + Q_total + R_total."""
        return booked_U(self.U0, self.Q, float(self.R[0]))

    def entropy_prod(self) -> float:
        """§8.4 Σ_env = −Σ_bookings ΔQ / T_local (accumulated per booking)."""
        return float(self.S[0])

    def entropy_prod_classes(self) -> float:
        """Display only: −Σ_class Q_class / T_class (with light on, plus −Q_L/T_L)."""
        T = np.append(self.class_T, self.phys.T_L) if self.law_light else self.class_T
        return entropy_production(self.Q, T)

    def q_light(self) -> float:
        """ADR-0024 light line Q_L (> 0 = absorbed by the system; 0 with light off)."""
        return float(self.Q[self.light_slot]) if self.law_light else 0.0

    def ledger_check(self) -> dict:
        """§8.2 ledger identity and §8.4 atom conservation (plus bond sanity)."""
        U = self.recompute_U()
        Ub = self.booked_U()
        err = abs(U - Ub)
        tol = ledger_tolerance(U, self.phys.ledger_rtol)
        counts = np.bincount(self.types, minlength=self.chem.K)
        atoms_ok = bool(len(self.types) == self.N and np.array_equal(counts, self.initial_counts))
        bonds_ok, why = bonds_consistent(self.bonds, self.types, self.valence)
        rec = {"step": self.step, "U": U, "U_booked": Ub, "ledger_error": err, "ledger_tol": tol,
               "ledger_ok": bool(err <= tol), "atoms_ok": atoms_ok, "bonds_ok": bonds_ok, "bonds_msg": why}
        if self.law_light:
            rec["Q_light"] = self.q_light()   # ADR-0024: included in U_booked (one more heat term, §8.3)
        self.checks.append(rec)
        return rec

    # ------------------------------------------------------------------ io
    def state_arrays(self) -> dict:
        return {
            "pos": self.pos, "types": self.types, "bonds": self.bonds, "F": self.F, "E": self.E,
            "Q": self.Q, "Qc": self.Qc, "R": self.R, "Rc": self.Rc, "S": self.S, "Sc": self.Sc, "form_cnt": self.form_cnt,
            "break_cnt": self.break_cnt, "swap_cnt": self.swap_cnt, "totals": self.totals,
            "step": np.array(self.step), "U0": np.array(self.U0), "initial_counts": self.initial_counts,
            "L": np.array(self.L), "class_T": self.class_T, "valence": self.valence,
        } | ({
            # ADR-0022 state (only with the law on, so v0.2.3 checkpoints/hashes are unchanged)
            "e": self.e, "Estar": self.Estar, "xflip_cnt": self.xflip_cnt, "xform_cnt": self.xform_cnt,
            "xbreak_cnt": self.xbreak_cnt, "xtotals": self.xtotals,
        } if self.law_x else {})

    def save(self, path: str, extra: dict | None = None):
        arrs = dict(self.state_arrays())
        if extra:
            arrs.update(extra)
        tmp = path + ".tmp.npz"
        np.savez_compressed(tmp, **arrs)
        import os
        os.replace(tmp, path)

    def load(self, path: str):
        """Restore a checkpoint (bit-exact resume: F and E are restored, not recomputed)."""
        d = np.load(path)
        for k in ["pos", "types", "bonds", "F", "E", "Q", "Qc", "R", "Rc", "S", "Sc", "form_cnt", "break_cnt",
                  "swap_cnt", "totals", "initial_counts"]:
            getattr(self, k)[...] = d[k]
        if self.law_x:
            if "e" not in d:
                raise ValueError("checkpoint has no excitation state e, but the excitation law is on")
            for k in ["e", "xflip_cnt", "xform_cnt", "xbreak_cnt", "xtotals"]:
                getattr(self, k)[...] = d[k]
        elif "e" in d and np.any(d["e"] != 0):
            raise ValueError("checkpoint carries excited atoms, but the excitation law is off")
        self.step = int(d["step"])
        self.U0 = float(d["U0"])
        self.cells.build(self.pos, self.L)
