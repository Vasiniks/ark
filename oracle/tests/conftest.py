"""Shared fixtures + writes <repo>/lab/tests.json after every pytest session."""
import datetime as _dt
import json
import os
import pathlib

import numpy as np
import pytest

# Pin numba's thread-pool size to its own default (the CPU count) before numba is imported.
# scripts/scan_compartments.py does os.environ.setdefault("NUMBA_NUM_THREADS", "4") when a test
# imports it; once the pool has launched, numba's next config reload would then raise
# "Cannot set NUMBA_NUM_THREADS ... once the threads have been launched". With the variable
# already set, that setdefault is a no-op. (Thread count never changes results, §10.)
os.environ.setdefault("NUMBA_NUM_THREADS", str(os.cpu_count() or 1))

REPO = pathlib.Path(__file__).resolve().parents[2]
_RESULTS = {}


def pytest_runtest_logreport(report):
    rec = _RESULTS.setdefault(report.nodeid, {"name": report.nodeid, "outcome": "passed", "detail": ""})
    if report.when == "call" or report.failed or report.skipped:
        if report.failed:
            rec["outcome"] = "failed"
            rec["detail"] = str(report.longreprtext)[-1500:]
        elif report.skipped:
            rec["outcome"] = "skipped"
            rec["detail"] = str(report.longrepr)[-300:]
        elif rec["outcome"] != "failed":
            rec["outcome"] = "passed"
            rec["detail"] = f"{report.duration:.2f}s"


def pytest_sessionfinish(session, exitstatus):
    if os.environ.get("ARK_NO_TEST_REPORT"):
        return
    tests = list(_RESULTS.values())
    out = {
        "time": _dt.datetime.now(_dt.timezone.utc).astimezone().isoformat(timespec="seconds"),
        "passed": sum(t["outcome"] == "passed" for t in tests),
        "failed": sum(t["outcome"] == "failed" for t in tests),
        "skipped": sum(t["outcome"] == "skipped" for t in tests),
        "suite": "oracle",
        "tests": tests,
    }
    # ARK_TEST_REPORT redirects the report (used to run the suite in parallel chunks and merge).
    p = pathlib.Path(os.environ.get("ARK_TEST_REPORT", REPO / "lab" / "tests.json"))
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(out, indent=1))
    os.replace(tmp, p)


def small_sim(N=400, chem=None, run_seed=1, density=0.4, vents=(), dt=None, integrator="lm", **phys):
    from ark_oracle.config import RunConfig
    from ark_oracle.simulation import Simulation
    cfg = RunConfig(N=N, density=density, run_seed=run_seed, chemistry=chem or {"seed": 1},
                    vents=list(vents), dt=dt, integrator=integrator, physics_overrides=phys)
    return Simulation(cfg)


def frozen_sim(positions, types_counts, chem, L=10.0, run_seed=1, vents=(), **phys):
    """Simulation with hand-placed atoms (positions given in type-block order)."""
    from ark_oracle.config import RunConfig
    from ark_oracle.simulation import Simulation
    N = len(positions)
    cfg = RunConfig(N=N, L=L, run_seed=run_seed, chemistry=chem, vents=list(vents), physics_overrides=phys)
    sim = Simulation(cfg)
    assert list(np.bincount(sim.types, minlength=len(types_counts))) == list(types_counts)
    sim.pos[:] = np.asarray(positions, dtype=np.float64)
    sim._refresh()
    sim.U0 = sim.recompute_U()
    return sim


def full_state(sim):
    return {k: np.array(v, copy=True) for k, v in sim.state_arrays().items()}


@pytest.fixture
def fresh_sim():
    return small_sim()
