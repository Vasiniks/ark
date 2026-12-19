"""Add the §3.4 catalysis table `lam` (and `chemistry_cfg`) to existing export
directories written before engine phase 2:

    oracle/.venv/bin/python engine/tools/add_lam.py engine/testdata/n4000 engine/runs/bench/eq-n1e4/final_state ...

The table is rebuilt from the export's chemistry entry with the oracle's own code.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ark_export as ax  # noqa: E402,F401  (sets up the oracle import path)
from ark_oracle.chemistry import Chemistry  # noqa: E402
from ark_oracle.config import Physics  # noqa: E402


def chemistry_cfg(meta: dict) -> dict:
    if "chemistry_cfg" in meta:
        return meta["chemistry_cfg"]
    ch = meta["chemistry"]
    if ch.get("track") == "A" or "designed" in ch:
        return {"designed": ch["designed"]}
    return {"seed": int(ch.get("seed", meta["chem_seed"]))}


def main(dirs):
    for d in dirs:
        p = pathlib.Path(d) / "meta.json"
        meta = json.loads(p.read_text())
        cfg = chemistry_cfg(meta)
        fields = Physics.__dataclass_fields__
        phys = Physics(**{k: v for k, v in meta["physics"].items() if k in fields})
        chem = Chemistry.from_config(cfg, phys)
        assert chem.K == meta["k"], (chem.K, meta["k"])
        meta["lam"] = chem.lam.tolist()
        meta["chemistry_cfg"] = cfg
        ax.write_meta(p, meta)
        print(f"{p}: lam[{chem.K}]^3 max {chem.lam.max():.3f}")


if __name__ == "__main__":
    main(sys.argv[1:])
