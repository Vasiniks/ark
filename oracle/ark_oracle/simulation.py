"""The time step loop: §5 move, §8.1 move-heat booking, §6 reaction sweep.

One step s (0-based):
  1. x' = move(x, F(x, S))                         §5 (noise counter (s, i, 0))
  2. cell list of x'; F', E' = forces_energies(x', S)
  3. book ΔE_i = E'_i − E_i to the class of x_i     §5.2, §8.1
  4. if (s + 1) % n_r == 0: reaction sweep at x' (step counter s)   §6
     (each accepted reaction patches F', E' for the changed pair terms and
     books its ΔE at the reaction point)
  5. x, F, E <- x', F', E'
F and E are therefore always consistent with the current (x, S) up to rounding,
and a checkpoint stores them so resumed runs are bit-identical.
"""
from __future__ import annotations

import numpy as np
from numba import njit

from .chemistry import Chemistry
from .config import P_NR, RunConfig
from .dynamics import move
from .energy import forces_energies, total_energy
from .ledger import bonds_consistent, booked_U, entropy_production, ledger_tolerance
from .reactions import N_TOTALS, kahan_add, sweep
from .rng import PURPOSE_MOVE, PURPOSE_ORDER, PURPOSE_REACT, derive_key
from .temperature import bath_classes, vents_array
from .world import CellList, build_cells, initial_state


@njit(cache=True)
def advance(nsteps, step0, do_move, pos, pos_new, types, bonds, F, E, F_new, E_new, T_old, cls_old,
            valence, eps, Btab, lam, P, L, nc, cell_of, cell_start, cell_atoms, cell_fill,
            vents, vent_class, class_T, mk0, mk1, rk0, rk1, ok0, ok1, Q, Qc, S, Sc,
            form_cnt, break_cnt, swap_cnt, totals, buf):
    N = pos.shape[0]
    n_r = int(P[P_NR])
    for s in range(nsteps):
        step = step0 + s
        if do_move:
            move(pos, F, step, mk0, mk1, vents, vent_class, P, L, pos_new, T_old, cls_old)
            build_cells(pos_new, L, nc, cell_of, cell_start, cell_atoms, cell_fill)
            forces_energies(pos_new, types, bonds, L, nc, cell_of, cell_start, cell_atoms, eps, Btab, P,
                            F_new, E_new)
            for i in range(N):
                dE = E_new[i] - E[i]
                kahan_add(Q, Qc, cls_old[i], dE)
                kahan_add(S, Sc, 0, -dE / T_old[i])
            pos[:, :] = pos_new
            F[:, :] = F_new
            E[:] = E_new
        if (step + 1) % n_r == 0:
            sweep(step, pos, types, bonds, valence, eps, Btab, lam, P, L, nc, cell_of, cell_start, cell_atoms,
                  vents, vent_class, class_T, rk0, rk1, ok0, ok1, F, E, Q, Qc, S, Sc, form_cnt, break_cnt,
                  swap_cnt, totals, buf)


class Simulation:
    """Holds the full state of one run and advances it."""

    def __init__(self, cfg: RunConfig, chem: Chemistry | None = None):
        self.cfg = cfg
        self.phys = cfg.physics()
        self.P = self.phys.as_array()
        self.L = float(cfg.box)
        self.chem = chem if chem is not None else Chemistry.from_config(cfg.chemistry, self.phys)
        counts = self.chem.counts(cfg.N)
        self.pos, self.types, self.bonds = initial_state(counts, self.L, cfg.run_seed)
        self.N = self.pos.shape[0]
        K = self.chem.K
        self.valence = self.chem.valence.astype(np.int64)
        self.eps = np.ascontiguousarray(self.chem.eps, dtype=np.float64)
        self.Btab = np.ascontiguousarray(self.chem.B, dtype=np.float64)
        self.lam = np.ascontiguousarray(self.chem.lam, dtype=np.float64)
        self.vents = vents_array(cfg.vents)
        self.vent_class, self.class_T, self.class_names = bath_classes(self.vents, self.phys.T0)
        self.mk = derive_key(cfg.run_seed, PURPOSE_MOVE)
        self.rk = derive_key(cfg.run_seed, PURPOSE_REACT)
        self.ok = derive_key(cfg.run_seed, PURPOSE_ORDER)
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
        nclass = len(self.class_T)
        self.Q = np.zeros(nclass)
        self.Qc = np.zeros(nclass)
        self.S = np.zeros(1)
        self.Sc = np.zeros(1)
        self.form_cnt = np.zeros((K, K), dtype=np.int64)
        self.break_cnt = np.zeros((K, K), dtype=np.int64)
        self.swap_cnt = np.zeros((K, K, K), dtype=np.int64)
        self.totals = np.zeros(N_TOTALS, dtype=np.int64)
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

    def advance(self, nsteps: int, do_move: bool = True):
        c = self.cells
        advance(int(nsteps), int(self.step), bool(do_move), self.pos, self.pos_new, self.types, self.bonds,
                self.F, self.E, self.F_new, self.E_new, self.T_old, self.cls_old, self.valence, self.eps,
                self.Btab, self.lam, self.P, self.L, c.nc, c.cell_of, c.cell_start, c.cell_atoms, c.cell_fill,
                self.vents, self.vent_class, self.class_T, np.uint64(self.mk[0]), np.uint64(self.mk[1]),
                np.uint64(self.rk[0]), np.uint64(self.rk[1]), np.uint64(self.ok[0]), np.uint64(self.ok[1]),
                self.Q, self.Qc, self.S, self.Sc, self.form_cnt, self.break_cnt, self.swap_cnt, self.totals,
                self.buf)
        self.step += int(nsteps)

    # ------------------------------------------------------------------ §8
    def recompute_U(self) -> float:
        c = self.cells
        return float(total_energy(self.pos, self.types, self.bonds, self.L, c.nc, c.cell_of, c.cell_start,
                                  c.cell_atoms, self.eps, self.Btab, self.P))

    def booked_U(self) -> float:
        return booked_U(self.U0, self.Q)

    def entropy_prod(self) -> float:
        return entropy_production(self.Q, self.class_T)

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
        self.checks.append(rec)
        return rec

    # ------------------------------------------------------------------ io
    def state_arrays(self) -> dict:
        return {
            "pos": self.pos, "types": self.types, "bonds": self.bonds, "F": self.F, "E": self.E,
            "Q": self.Q, "Qc": self.Qc, "S": self.S, "Sc": self.Sc, "form_cnt": self.form_cnt,
            "break_cnt": self.break_cnt, "swap_cnt": self.swap_cnt, "totals": self.totals,
            "step": np.array(self.step), "U0": np.array(self.U0), "initial_counts": self.initial_counts,
            "L": np.array(self.L), "class_T": self.class_T, "valence": self.valence,
        }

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
        for k in ["pos", "types", "bonds", "F", "E", "Q", "Qc", "S", "Sc", "form_cnt", "break_cnt",
                  "swap_cnt", "totals", "initial_counts"]:
            getattr(self, k)[...] = d[k]
        self.step = int(d["step"])
        self.U0 = float(d["U0"])
        self.cells.build(self.pos, self.L)
