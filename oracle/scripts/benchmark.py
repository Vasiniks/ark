"""Benchmark steps/sec of the oracle (random chemistry, uniform T, spec defaults).

    python scripts/benchmark.py [--N 2000 10000] [--threads 0 1] [--steps 3000]
"""
import argparse
import json
import time

import numba

from ark_oracle.config import RunConfig
from ark_oracle.simulation import Simulation


def bench(N, threads, steps, chem=1, warm=300):
    if threads:
        numba.set_num_threads(threads)
    sim = Simulation(RunConfig(N=N, density=0.4, run_seed=1, chemistry={"seed": chem}))
    sim.advance(warm)
    t = time.perf_counter()
    sim.advance(steps)
    el = time.perf_counter() - t
    return {"N": N, "threads": numba.get_num_threads(), "steps": steps, "steps_per_sec": steps / el,
            "atom_steps_per_sec": N * steps / el, "bonds": int((sim.bonds >= 0).sum() // 2)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, nargs="+", default=[2000, 10000])
    ap.add_argument("--threads", type=int, nargs="+", default=[1, 0])
    ap.add_argument("--steps", type=int, default=3000)
    a = ap.parse_args()
    default_threads = numba.get_num_threads()
    for N in a.N:
        for th in a.threads:
            r = bench(N, th or default_threads, a.steps)
            print(json.dumps({k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items()}), flush=True)
