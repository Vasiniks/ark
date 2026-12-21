"""Run a simulation and write the run-directory contract used by the dashboard.

    python -m ark_oracle.run --config path.json
    python -m ark_oracle.run --N 2000 --steps 5000 --chem-seed 1 --run-seed 1 \
        --vent c,c,12,3 --render-every 50

Outputs in runs/<run_id>/:
  config.json      everything needed to replay (spec version, chemistry, seeds,
                   N, L, vents, Δt, integrator, steps, physics constants, git commit)
  progress.json    rewritten atomically (~every 2 s): run_id, experiment, status
                   (running|done|failed), step, total_steps, started, updated,
                   atoms, steps_per_sec, latest{metric: number}
  metrics.csv      one row every n_obs steps. Columns:
                   step, time (τ), U (recomputed), U_booked, Q_cold, Q_hot,
                   [Q_<class> for extra vent classes], R_integrator,
                   ledger_error (|U − U_booked| at this row), entropy_prod (Σ_env §8.4),
                   n_bonds, n_molecules (size ≥ 2), n_distinct (distinct WL hashes,
                   size ≥ 2), largest_molecule, max_local_density, form_events,
                   break_events, swap_events, steps_per_sec.
                   With the ADR-0022 excitation law on (spec v0.3-draft): U and U_booked are
                   U_total = U + Σ e·E* (§4.4); extra columns U_excited, n_excited_t<k> (per type,
                   instantaneous), flip_up_events, flip_down_events, xform_events, xbreak_events
                   (cumulative §6.7 counts).
                   Q_*, R_integrator, entropy_prod and *_events are CUMULATIVE since
                   step 0; the others are instantaneous.
  SPEC-AMBIGUITY: the §8.3/§8.5 checks run at every metrics row (n_check = n_obs).
  ledger.csv       every §8.3/§8.5 check (step, U, U_booked, error, tol, ok, atoms_ok, bonds_ok)
  frames/          PNG frames (if render_every > 0), sample.gif, sample.mp4 (ffmpeg)
  snapshots/       if snapshot_every > 0, at step 0 and every multiple of snapshot_every:
                   pos_<step>.f32 (float32 [N,2], little-endian, atom-id order) and
                   bonds_<step>.i32 (int32 [N,4], ascending partners, −1 padded): the
                   engine's snapshot format (engine/README.md "Run directory contract")
                   With the excitation law on also e_<step>.i8 (int8 [N], per-atom excited state;
                   an oracle-only extra: the engine's own snapshots carry pos/bonds only).
                   The engine implements §6.7 (ADR-0022 engine port). An excitation-law state
                   reaches it through engine/tools/ark_export.py (export_from_run.py for a run's
                   final_state.npz), which writes e as e.i8 and E*_t as meta.json "Estar".
  final_state.npz  full state for replay/inspection (+ checkpoint.npz if enabled); with the
                   excitation law on it also carries e, Estar and the §6.7 event counters
  ADR-0023 kinetic-lock law (spec v0.4-draft; law_kinetic_lock): config.json records
                   spec_version "v0.4" (arm A) or "v0.4-draft" (arm F without light), and "kinetic_lock" = {G1, arm, chi, dG, kappa0_cap,
                   law_excitation, engine_support: true}. The law has no state, so the other outputs
                   are unchanged. The engine implements it (ADR-0023 engine port): a kinetic-lock run
                   reaches it through engine/tools/ark_export.py (export_from_run.py for a run's
                   final_state.npz), which writes the flags, the arm, χ and the ΔG table to meta.json.
  ADR-0024 light law (spec v0.6; law_light, needs law_excitation): config.json records spec_version
                   "v0.6" (with the kinetic lock and arm F; "v0.5-draft" otherwise) and "light" = {T_L, ledger_slot, engine_support: true}; metrics.csv adds
                   Q_light (cumulative §6.7 Flip heat at T_L, > 0 = absorbed; NOT in Q_hot) and
                   entropy_prod_light (−Q_light/T_L, the light part of entropy_prod); ledger.csv adds a
                   Q_light column. U_booked includes Q_light (§8.3).
"""
from __future__ import annotations

import argparse
import csv
import datetime as _dt
import json
import os
import pathlib
import subprocess
import sys
import time
import traceback

import numpy as np

from .config import RunConfig, spec_version_for
from .observe import event_totals, excitation_totals, excited_by_type, summary
from .render import draw_frame, write_gif, write_mp4
from .simulation import Simulation

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DEFAULT_RUNS = REPO_ROOT / "runs"


def now_iso() -> str:
    return _dt.datetime.now(_dt.timezone.utc).astimezone().isoformat(timespec="seconds")


def git_commit() -> str | None:
    try:
        out = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, timeout=5)
        return out.stdout.strip() or None
    except Exception:
        return None


def _json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def atomic_json(path: pathlib.Path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=_json_default)
    os.replace(tmp, path)


def default_run_id(cfg: RunConfig) -> str:
    ts = _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    ch = "A" if "designed" in cfg.chemistry else cfg.chemistry.get("seed")
    return f"{cfg.experiment or 'run'}-{ts}-c{ch}-s{cfg.run_seed}"


def _next_mult(s, k):
    return (s // k + 1) * k


def _fmt(v):
    return repr(v) if isinstance(v, float) else v


class Runner:
    """Drives a Simulation, writes outputs, calls optional observers.

    observers: objects with attribute `every` (steps) and `__call__(sim)`; they
    must treat `sim` as read-only (law 6).
    """

    def __init__(self, cfg: RunConfig, out_root=None, observers=(), quiet=False):
        if not cfg.run_id:
            cfg.run_id = default_run_id(cfg)
        self.cfg = cfg
        self.dir = pathlib.Path(out_root or DEFAULT_RUNS) / cfg.run_id
        self.dir.mkdir(parents=True, exist_ok=True)
        self.observers = list(observers)
        self.quiet = quiet
        if cfg.threads:
            import numba
            numba.set_num_threads(int(cfg.threads))
        self.sim = Simulation(cfg)
        self.started = now_iso()
        self.latest: dict = {}
        self.frames: list[str] = []
        self.sps = 0.0
        self.metric_cols = None
        self.ledger_rows = []

    # ------------------------------------------------------------------ io
    def write_config(self):
        d = self.cfg.to_dict()
        d.update({
            "spec_version": spec_version_for(self.sim.law_x, self.sim.law_lock, self.sim.lock_arm, self.sim.law_light),
            "git_commit": git_commit(),
            "chemistry_resolved": self.sim.chem.to_dict(),
            "type_counts": self.sim.initial_counts.tolist(),
            "physics": self.sim.phys.to_dict(),
            "bath_classes": {"names": self.sim.class_names, "T": self.sim.class_T.tolist()},
            "created": self.started,
        })
        if float(self.cfg.scale_B) != 1.0 or float(self.cfg.scale_eps) != 1.0:
            d["energy_scaling"] = {"scale_B": float(self.cfg.scale_B), "scale_eps": float(self.cfg.scale_eps),
                                   "note": "Track A′: B_ab and ε_ab tables multiplied after drawing",
                                   "eps_used": self.sim.eps.tolist(), "B_used": self.sim.Btab.tolist()}
        if getattr(self.sim, "init_info", None) is not None:
            d["init_info"] = self.sim.init_info
        if self.sim.bn:
            d["candidate_laws"] = ["ADR-0017 (proposed): bond bending stiffness + non-crossing bond segments"]
            d["bend_params"] = {"kappa": self.sim.kappa.tolist(), "psi0": self.sim.psi0.tolist(),
                                "A_s": self.sim.phys.A_s, "sigma_s": self.sim.phys.sigma_s}
        if self.sim.law_x:
            d.setdefault("candidate_laws", []).append(
                "ADR-0022 (proposed): excited-state carrier, §6.7 excitation channel (spec v0.3-draft)")
            d["excitation"] = {"Estar": self.sim.Estar.tolist(), "p_x_effective": self.sim.p_x,
                               "G_x": self.sim.phys.G_x, "engine_support": True}
        if self.sim.law_lock:
            sim = self.sim
            d.setdefault("candidate_laws", []).append(
                f"ADR-0023 (accepted, spec v0.4): kinetic locks, §3.7 + §6.3 arm {sim.lock_arm}"
                + (" (the cap of ADR-0025, accepted with light in spec v0.6)" if sim.lock_arm == "F" else ""))
            d["kinetic_lock"] = {"G1": sim.phys.G1, "arm": sim.lock_arm,
                                 "chi": None if sim.chi is None else [float(x) for x in sim.chi],
                                 "dG": sim.dG.tolist(), "dG_source": "table" if sim.chem.dG is not None else "chi",
                                 "kappa0_cap": sim.phys.kappa0 if sim.lock_arm == "F" else None,
                                 "law_excitation": bool(sim.law_x), "engine_support": True}
        if self.sim.law_light:
            d.setdefault("candidate_laws", []).append(
                "ADR-0024 (accepted with ADR-0025 arm F, spec v0.6): light, §6.7 Flip at the uniform T_L on its own "
                "ledger line")
            d["light"] = {"T_L": self.sim.phys.T_L, "ledger_slot": self.sim.light_slot, "engine_support": True}
        atomic_json(self.dir / "config.json", d)

    def write_progress(self, status, error=None):
        p = {"run_id": self.cfg.run_id, "experiment": self.cfg.experiment, "status": status,
             "step": int(self.sim.step), "total_steps": int(self.cfg.steps), "started": self.started,
             "updated": now_iso(), "atoms": int(self.sim.N), "steps_per_sec": round(self.sps, 2),
             "latest": {k: v for k, v in self.latest.items()
                        if isinstance(v, (int, float)) and not k.startswith("_")}}
        if error:
            p["error"] = error
        atomic_json(self.dir / "progress.json", p)

    def metrics_row(self):
        sim = self.sim
        chk = sim.ledger_check()
        self.ledger_rows.append(chk)
        st = summary(sim.pos, sim.types, sim.bonds, sim.L, sim.chem.K)
        nc = len(sim.class_T)                          # bath classes (the light line, if any, follows)
        row = {"step": sim.step, "time": sim.step * sim.phys.dt, "U": chk["U"], "U_booked": chk["U_booked"],
               "Q_cold": float(sim.Q[0]), "Q_hot": float(sim.Q[1:nc].sum()) if nc > 1 else 0.0}
        if len(sim.class_names) > 2:
            for n, q in zip(sim.class_names[1:], sim.Q[1:nc]):
                row[f"Q_{n}"] = float(q)
        if sim.law_light:                              # ADR-0024 light line (not a vent class)
            row["Q_light"] = sim.q_light()
            row["entropy_prod_light"] = -sim.q_light() / sim.phys.T_L
        row.update({"R_integrator": float(sim.R[0]), "ledger_error": chk["ledger_error"],
                    "entropy_prod": sim.entropy_prod()})
        for k in ["n_bonds", "n_molecules", "n_distinct", "largest_molecule", "max_local_density"]:
            row[k] = st[k]
        row.update(event_totals(sim.form_cnt, sim.break_cnt, sim.swap_cnt))
        if sim.law_x:                                  # ADR-0022 observables (read-only)
            row["U_excited"] = sim.excited_U()
            for t, c in enumerate(excited_by_type(sim.types, sim.e, sim.chem.K)):
                row[f"n_excited_t{t}"] = int(c)
            row.update(excitation_totals(sim.xflip_cnt, sim.xform_cnt, sim.xbreak_cnt))
        row["steps_per_sec"] = round(self.sps, 2)
        if not (chk["ledger_ok"] and chk["atoms_ok"] and chk["bonds_ok"]):
            row["_invariant_violation"] = 1
        return row, chk

    def append_metrics(self, row):
        path = self.dir / "metrics.csv"
        if self.metric_cols is None:
            self.metric_cols = [k for k in row if not k.startswith("_")]
            with open(path, "w", newline="") as f:
                csv.writer(f).writerow(self.metric_cols)
        with open(path, "a", newline="") as f:
            csv.writer(f).writerow([_fmt(row.get(k, "")) for k in self.metric_cols])

    def write_ledger(self):
        with open(self.dir / "ledger.csv", "w", newline="") as f:
            w = csv.writer(f)
            light = self.sim.law_light                  # ADR-0024: Q_light column only with light on
            w.writerow(["step", "U", "U_booked", "ledger_error", "ledger_tol", "ledger_ok", "atoms_ok", "bonds_ok"]
                       + (["Q_light"] if light else []))
            for r in self.ledger_rows:
                w.writerow([r["step"], _fmt(r["U"]), _fmt(r["U_booked"]), _fmt(r["ledger_error"]),
                            _fmt(r["ledger_tol"]), int(r["ledger_ok"]), int(r["atoms_ok"]), int(r["bonds_ok"])]
                           + ([_fmt(r["Q_light"])] if light else []))

    def render(self):
        fd = self.dir / "frames"
        fd.mkdir(exist_ok=True)
        sim = self.sim
        img = draw_frame(sim.pos, sim.types, sim.bonds, sim.L, sim.vents, self.cfg.render_size,
                         label=f"step {sim.step}  t={sim.step * sim.phys.dt:.2f}")
        p = fd / f"frame_{len(self.frames):06d}.png"
        img.save(p)
        self.frames.append(str(p))

    def snapshot(self):
        """Engine-format snapshot (read-only on the state, law 6)."""
        sd = self.dir / "snapshots"
        sd.mkdir(exist_ok=True)
        s = int(self.sim.step)
        np.ascontiguousarray(self.sim.pos, dtype="<f4").tofile(sd / f"pos_{s}.f32")
        np.ascontiguousarray(self.sim.bonds, dtype="<i4").tofile(sd / f"bonds_{s}.i32")
        if self.sim.law_x:     # ADR-0022 §2.5 e (oracle-only; the engine takes e from an export's e.i8)
            np.ascontiguousarray(self.sim.e, dtype="i1").tofile(sd / f"e_{s}.i8")

    def _load_ledger(self, step):
        path = self.dir / "ledger.csv"
        if not path.exists():
            return
        for r in csv.DictReader(open(path)):
            if int(r["step"]) <= step:
                self.ledger_rows.append({"step": int(r["step"]), "U": float(r["U"]), "U_booked": float(r["U_booked"]),
                                         "ledger_error": float(r["ledger_error"]), "ledger_tol": float(r["ledger_tol"]),
                                         "ledger_ok": r["ledger_ok"] == "1", "atoms_ok": r["atoms_ok"] == "1",
                                         "bonds_ok": r["bonds_ok"] == "1"})

    def _trim_metrics(self, step):
        path = self.dir / "metrics.csv"
        if not path.exists():
            return
        with open(path) as f:
            rows = list(csv.reader(f))
        self.metric_cols = rows[0]
        keep = [r for r in rows[1:] if int(float(r[0])) <= step]
        with open(path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(rows[0])
            w.writerows(keep)

    # ------------------------------------------------------------------ run
    def run(self):
        cfg, sim = self.cfg, self.sim
        self.write_config()
        ck = self.dir / "checkpoint.npz"
        if cfg.checkpoint_every and ck.exists():
            sim.load(str(ck))
            self._trim_metrics(sim.step)
            self._load_ledger(sim.step)
        self.write_progress("running")
        try:
            if sim.step == 0:
                row, _ = self.metrics_row()
                self.latest = row
                self.append_metrics(row)
                if cfg.render_every:
                    self.render()
                if cfg.snapshot_every and sim.step >= cfg.snapshot_start:
                    self.snapshot()
                for ob in self.observers:
                    ob(sim)
            last_write = time.time()
            t_rate, s_rate = time.time(), sim.step
            max_chunk = 50
            while sim.step < cfg.steps:
                targets = [cfg.steps, _next_mult(sim.step, cfg.n_obs)]
                if cfg.render_every:
                    targets.append(_next_mult(sim.step, cfg.render_every))
                if cfg.checkpoint_every:
                    targets.append(_next_mult(sim.step, cfg.checkpoint_every))
                if cfg.snapshot_every:
                    targets.append(max(_next_mult(sim.step, cfg.snapshot_every), cfg.snapshot_start))
                for ob in self.observers:
                    targets.append(_next_mult(sim.step, ob.every))
                n = min(min(targets) - sim.step, max_chunk)
                t0 = time.time()
                sim.advance(n)
                el = time.time() - t0
                if el > 0:
                    max_chunk = int(min(10000, max(1, n * 0.5 / el)))
                s = sim.step
                if s % cfg.n_obs == 0 or s == cfg.steps:
                    now = time.time()
                    if now > t_rate:
                        self.sps = (s - s_rate) / (now - t_rate)
                    t_rate, s_rate = now, s
                    if not np.all(np.isfinite(sim.F)):
                        raise FloatingPointError(f"numerical blow-up (non-finite forces) by step {s}")
                    row, chk = self.metrics_row()
                    self.latest = row
                    self.append_metrics(row)
                    if "_invariant_violation" in row:
                        raise AssertionError(f"invariant violated at step {s}: {chk}")
                if cfg.render_every and s % cfg.render_every == 0:
                    self.render()
                if cfg.snapshot_every and s % cfg.snapshot_every == 0 and s >= cfg.snapshot_start:
                    self.snapshot()
                for ob in self.observers:
                    if s % ob.every == 0:
                        ob(sim)
                if cfg.checkpoint_every and s % cfg.checkpoint_every == 0:
                    sim.save(str(ck))
                    self.write_ledger()
                if time.time() - last_write > 2.0:
                    self.write_progress("running")
                    last_write = time.time()
                    if not self.quiet:
                        print(f"[{cfg.run_id}] step {s}/{cfg.steps}  {self.sps:.0f} steps/s", flush=True)
            sim.save(str(self.dir / "final_state.npz"),
                     extra={"config_json": np.array(json.dumps(cfg.to_dict(), default=_json_default))})
            self.write_ledger()
            if self.frames:
                write_gif(self.frames, str(self.dir / "sample.gif"))
                write_mp4(str(self.dir / "frames"), str(self.dir / "sample.mp4"))
            self.write_progress("done")
        except BaseException as e:
            self.write_ledger()
            self.write_progress("failed", error=f"{type(e).__name__}: {e}")
            if not self.quiet:
                traceback.print_exc()
            raise
        return self.dir


def execute(cfg: RunConfig, out_root=None, observers=(), quiet=False):
    return Runner(cfg, out_root, observers, quiet).run()


def parse_vent(s: str, L: float) -> dict:
    x, y, R, T = s.split(",")
    return {"x": L / 2 if x == "c" else float(x), "y": L / 2 if y == "c" else float(y),
            "R": float(R), "T": float(T)}


def main(argv=None):
    ap = argparse.ArgumentParser(description="ARK oracle run")
    ap.add_argument("--config", help="RunConfig JSON; flags override it")
    ap.add_argument("--N", type=int)
    ap.add_argument("--steps", type=int)
    ap.add_argument("--chem-seed", type=int)
    ap.add_argument("--run-seed", type=int)
    ap.add_argument("--density", type=float)
    ap.add_argument("--dt", type=float)
    ap.add_argument("--integrator", choices=["lm", "euler"], help="§5 motion integrator (default lm, spec v0.2.2)")
    ap.add_argument("--vent", action="append", default=[], help="x,y,R,T  (x or y = 'c' for the box centre)")
    ap.add_argument("--render-every", type=int)
    ap.add_argument("--render-size", type=int)
    ap.add_argument("--n-obs", type=int)
    ap.add_argument("--threads", type=int)
    ap.add_argument("--checkpoint-every", type=int)
    ap.add_argument("--snapshot-every", type=int, help="engine-format pos/bonds snapshots every k steps (0 = off)")
    ap.add_argument("--law-bend-noncross", action="store_true", default=None,
                    help="switch on the ADR-0017 candidate terms (proposed; default off = spec v0.2.3)")
    ap.add_argument("--law-excitation", action="store_true", default=None,
                    help="switch on the ADR-0022 excitation channel (proposed, spec v0.3-draft; default off)")
    ap.add_argument("--law-kinetic-lock", action="store_true", default=None,
                    help="switch on the ADR-0023 kinetic locks (proposed, spec v0.4-draft; default off)")
    ap.add_argument("--kinetic-lock-arm", choices=["A", "F"],
                    help="ADR-0023 §6.3 arm: A = Λ sum (default), F = each Λ capped at κ0 (ADR-0025, spec v0.6)")
    ap.add_argument("--law-light", action="store_true", default=None,
                    help="switch on the ADR-0024 light law (spec v0.6 with arm F; needs --law-excitation; default off)")
    ap.add_argument("--run-id")
    ap.add_argument("--experiment")
    ap.add_argument("--out", help="runs root (default: <repo>/runs)")
    a = ap.parse_args(argv)
    cfg = RunConfig.from_json(a.config) if a.config else RunConfig()
    for k in ["N", "steps", "run_seed", "density", "dt", "integrator", "render_every", "render_size", "n_obs", "threads",
              "checkpoint_every", "snapshot_every", "run_id", "experiment", "law_bend_noncross",
              "law_excitation", "law_kinetic_lock", "kinetic_lock_arm", "law_light"]:
        v = getattr(a, k)
        if v is not None:
            setattr(cfg, k, v)
    if a.n_obs is not None:
        cfg.n_check = a.n_obs
    if a.chem_seed is not None:
        cfg.chemistry = {"seed": a.chem_seed}
    if a.vent:
        cfg.vents = [parse_vent(v, cfg.box) for v in a.vent]
    print(execute(cfg, a.out))


if __name__ == "__main__":
    sys.exit(main())
