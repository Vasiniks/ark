"""ARM (repo testdata) against x86 (regenerated): every file, every number."""
import json, pathlib, sys
import numpy as np
A, B = pathlib.Path("engine/testdata"), pathlib.Path(sys.argv[1])
def ulp(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.abs(a - b) / np.spacing(np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-300))
def walk(p, a, b, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b: out.append((f"{p}.{k}", "missing", None)); continue
            walk(f"{p}.{k}", a[k], b[k], out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): out.append((p, "length", (len(a), len(b)))); return
        for i, (x, y) in enumerate(zip(a, b)): walk(f"{p}[]", x, y, out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if a != b: out.append((p, "int" if isinstance(a, int) and isinstance(b, int) else "float", (a, b)))
    elif a != b: out.append((p, "value", (a, b)))
for d in sorted(p for p in A.iterdir() if p.is_dir()):
    e = B / d.name
    if not e.exists(): print(d.name, "NOT REGENERATED"); continue
    print("==", d.name)
    for f in sorted(d.iterdir()):
        g = e / f.name
        if not g.exists(): print("  ", f.name, "missing"); continue
        if f.read_bytes() == g.read_bytes(): print("  ", f.name, "identical"); continue
        if f.suffix == ".json":
            out = []; walk("", json.loads(f.read_text("utf8")), json.loads(g.read_text("utf8")), out)
            by = {}
            for p, k, v in out: by.setdefault((p, k), []).append(v)
            print("  ", f.name, "differs in", len(out), "values" if out else "(formatting only)")
            for (p, k), v in by.items():
                if k == "float":
                    x, y = np.array(v, float).T
                    print(f"      {p}: {len(v)} floats, max |diff| {np.abs(x-y).max():.2e}, max ulp {ulp(x,y).max():.0f}")
                else: print(f"      {p}: {k} x{len(v)} e.g. {str(v[0])[:120]}")
        else:
            t = {".f64": "<f8", ".i32": "<i4", ".i8": "i1", ".f32": "<f4"}[f.suffix]
            x, y = np.fromfile(f, t), np.fromfile(g, t)
            if x.shape != y.shape: print("  ", f.name, "SHAPE", x.shape, y.shape); continue
            n = int((x != y).sum())
            print(f"   {f.name}: {n}/{len(x)} differ, max |diff| {np.abs(x.astype(float)-y).max():.2e}")
