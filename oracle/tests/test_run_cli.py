"""Run-directory contract used by the dashboard."""
import csv
import json

from ark_oracle.run import main


def test_run_writes_contract(tmp_path):
    main(["--N", "300", "--steps", "400", "--chem-seed", "1", "--run-seed", "1", "--n-obs", "100",
          "--render-every", "200", "--render-size", "160", "--run-id", "t1", "--experiment", "test",
          "--vent", "c,c,5,3", "--out", str(tmp_path)])
    d = tmp_path / "t1"
    cfg = json.loads((d / "config.json").read_text())
    assert cfg["spec_version"].startswith("v0.2") and cfg["run_seed"] == 1 and cfg["vents"][0]["T"] == 3.0
    p = json.loads((d / "progress.json").read_text())
    for k in ["run_id", "experiment", "status", "step", "total_steps", "started", "updated", "atoms",
              "steps_per_sec", "latest"]:
        assert k in p
    assert p["status"] == "done" and p["step"] == 400 and "+" in p["updated"] or "-" in p["updated"][19:]
    rows = list(csv.DictReader(open(d / "metrics.csv")))
    assert rows[0].keys() >= {"step", "U", "Q_cold", "Q_hot", "ledger_error", "entropy_prod", "n_bonds",
                              "n_molecules", "n_distinct", "largest_molecule", "form_events",
                              "break_events", "swap_events", "R_integrator", "max_local_density"}
    assert [int(r["step"]) for r in rows] == [0, 100, 200, 300, 400]
    assert (d / "final_state.npz").exists() and (d / "sample.gif").exists()
    assert len(list((d / "frames").glob("*.png"))) == 3


def test_run_writes_engine_format_snapshots(tmp_path):
    import numpy as np
    from ark_oracle.compartments import detect
    main(["--N", "300", "--steps", "300", "--chem-seed", "1", "--run-seed", "2", "--n-obs", "100",
          "--snapshot-every", "150", "--run-id", "t2", "--experiment", "test", "--out", str(tmp_path)])
    d = tmp_path / "t2"
    sd = d / "snapshots"
    assert sorted(p.name for p in sd.iterdir()) == sorted(
        f"{k}_{s}.{e}" for s in (0, 150, 300) for k, e in (("pos", "f32"), ("bonds", "i32")))
    z = np.load(d / "final_state.npz")
    pos = np.fromfile(sd / "pos_300.f32", dtype="<f4").reshape(300, 2)
    bonds = np.fromfile(sd / "bonds_300.i32", dtype="<i4").reshape(300, 4)
    assert np.array_equal(pos, z["pos"].astype(np.float32)) and np.array_equal(bonds, z["bonds"])
    assert json.loads((d / "config.json").read_text())["snapshot_every"] == 150
    # the compartment scanner reads them (engine layout needs final_state/; read directly here)
    assert detect(pos, z["types"], bonds, float(z["L"]))["n_regions"] >= 1
