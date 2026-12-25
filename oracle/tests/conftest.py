"""Shared fixtures + writes <repo>/lab/tests.json after every pytest session."""
import datetime as _dt
import json
import os
import pathlib
import platform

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


# The nesting tests compare with hashes of older code. cos, log and exp round the last bit differently on each
# machine, so a hash belongs to one machine (ADR-0029). The tests hold the Mac's (Darwin-arm64); this table maps each
# to the Windows PC's, computed there from the named old commit, not from the code under test.
PC_HASH = {
    "9d2875a8cdbb06240481de24789971044953830e601b9b6934db3aac999f04ca":
        "01cd60454ad74912ba16412830fd386db49ba053e03fbc0737bfa7d87451ddec",   # b83797f
    "e34b16b68397e1c7a80ca23de3011ebda26aa0dc708f9f34fe67d4451db3ddb3":
        "f33e8187f9e6dd29f1ac73955b8101438ca72bd821ec3d3e859fb0b9be63879b",   # b83797f
    "2fa95b20c88c9ee5bcab6f8cdbda910922039edb2115ee2ebe2aac28cc32972d":
        "c83536a20acbb347d38dd4eab9e0d3490f64db030013db530f59a7007627d325",   # b83797f
    "d5654514a1def7096cc768fe21bb65a646af1aef6035f6c892ed88071114bf37":
        "1c638724201b9d36ac6fa79c2854dcff7e43f8223bd415adad8e87fc526afc69",   # 52c90cc
    "3274ee90711654b58352007bcc1459d8d777903a87d59c8d2f29bb1a64a2fb3d":
        "1d01c2f091c7d36e86f17aa98fd766e0ca9cd3e7fcfec4bf1e0a9c8d2d7fb18f",   # 52c90cc
    "b94eb2fc715ac87468db245281f3b1e91783bea16f524ca05a5accb4017c551b":
        "5ac3c835e06a25441c0919531acb004f0ffa6295d57aff9db7458c79151590d9",   # 52c90cc
    "c50e3288d319053ed8edf9563b0d39984468acf27811bfa29748a2c651d85777":
        "233805ce0a2cf2b10af609e2f4578a4410e7eeaebd4f322041c9a74c1994c37c",   # e9048e3
    "f01cf5ea62d7e39fa923388d4e9c5ca6ea5a5b7ebe630eeb3737971df08dfe9c":
        "a8be238147cf558da60865c3b1345a35334999af4f4c9939485d60d0c910b5bf",   # e9048e3
    "d27456b4de74e1d4d50a2c5b73f51d0dd9b59100d86c0d0d5f40fe0116d7f4a2":
        "41c77325bd8a32e05b97023be5a6cf0c19660e2e855d063c96b8b98633cfef64",   # e9048e3
    "43d1a2ea3f9d25f21ad302cd7f21d69d20668da8f3dfbb4831cfc6cc9b57487a":
        "c633c6c5711f2256c6e3f3592a245821a1b3688fe71905d842cbd8c33808b54e",   # e9048e3
    "0a2f99f7fe8f48704a52ecc1d7450b173f4eeaa3351d470c85c9f6df9c584dea":
        "2bc00abdac3b22e7b75841bdc2113011917b72e69ff11529215306da5bf12771",   # 8164075
    "45fe7c2e84e1747e55dde6c177eed02e97de66c787b811b98635ef45b44e4341":
        "3f55d18f5e09e7131773341b94f52624238498f4dbfba4d7cce66de4be034e59",   # 8164075
}


def here(mac_hash):
    """The recorded hash for this machine; fails on a machine with none recorded."""
    m = f"{platform.system()}-{platform.machine()}"
    if m == "Darwin-arm64":
        return mac_hash
    if m == "Windows-AMD64":
        return PC_HASH[mac_hash]
    pytest.fail(f"no reference hashes recorded for {m} (ADR-0029)")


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
