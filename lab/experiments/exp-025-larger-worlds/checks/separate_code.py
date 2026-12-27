"""exp-025: own recomputation from raw snapshots, sharing no code with bigworld.py; and what each copy test could have passed."""
import sys, json, math, collections, numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
R = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
def cfg(d):
    return json.loads((d/"config.json").read_text())
def refine(ty, nb):                       # own kind label: neighbourhood refinement until the partition is stable, as exact ints
    lab = ty.astype(np.int64).copy()
    _, lab = np.unique(lab, return_inverse=True)
    for _ in range(400):
        s = np.sort(np.where(nb >= 0, lab[np.clip(nb, 0, None)], -1), 1)
        _, new = np.unique(np.concatenate([lab[:, None], s], 1), axis=0, return_inverse=True)
        new = new.ravel()
        if new.max() == lab.max(): break
        lab = new
    return lab
def one(j):
    R, c, a, p, step = j
    d = Path(R)/f"runs/exp-025/exp-025-c{c}-{a}-s31/p{p:02d}"
    pos = np.fromfile(d/f"snapshots/pos_{step}.f32","<f4").astype(float).reshape(-1,2); nb = np.fromfile(d/f"snapshots/bonds_{step}.i32","<i4").reshape(-1,4)
    ty = np.fromfile(d/"final_state/types.i32","<i4"); n = len(ty); L = math.sqrt(n/0.4)
    par = list(range(n))                  # union-find, plain Python
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, k in zip(*np.nonzero(nb >= 0)):
        q = nb[i, k]
        if q > i:
            x, y = find(int(i)), find(int(q))
            if x != y: par[max(x, y)] = min(x, y)
    root = np.array([find(i) for i in range(n)]); ids, m = np.unique(root, return_inverse=True); size = np.bincount(m)
    dd = pos - pos[root]; dd -= L*np.round(dd/L)
    cen = (pos[ids] + np.stack([np.bincount(m, dd[:, q])/size for q in (0,1)], 1)) % L
    nbond = np.bincount(m, (nb >= 0).sum(1))/2
    sp = L/20; v = np.abs((cen/sp) % 1 - .5)*sp; far = np.hypot(v[:,0], v[:,1]) >= 14.3
    big = size >= 8
    lab = refine(ty, nb); order = np.lexsort((lab, m)); cuts = np.concatenate([[0], np.cumsum(size)])
    key = {}; kind = np.empty(len(size), np.int64); sl = lab[order]
    for q in np.nonzero(big)[0]:
        kind[q] = key.setdefault(sl[cuts[q]:cuts[q+1]].tobytes(), len(key))
    sel = np.nonzero(big & far)[0]; C = cen[sel]; K = kind[sel]        # neighbours by a dict of cells
    nc = int(L//20); cell = collections.defaultdict(list)
    for q, (x, y) in enumerate((C/L*nc).astype(int) % nc): cell[x, y].append(q)
    allp = same = 0
    for (x, y), A in cell.items():
        for dx, dy in ((0,0),(1,0),(0,1),(1,1),(1,-1)):
            B_ = cell.get(((x+dx) % nc, (y+dy) % nc), []) if (dx or dy) else A
            for i in A:
                for k in B_:
                    if (dx or dy) or k > i:
                        e = C[i]-C[k]; e -= L*np.round(e/L)
                        if e[0]**2+e[1]**2 < 400: allp += 1; same += K[i] == K[k]
    # direct Fourier sums for the longest waves (over 160 sigma), vent-lattice waves cannot fall in this band
    P = cen[big]; S = []
    qm = int(L//160)
    for qx in range(0, qm+1):
        for qy in range(-qm, qm+1):
            r = math.hypot(qx, qy)
            if r == 0 or L/r <= 160 or (qx == 0 and qy < 0): continue
            ph = 2*np.pi/L*(qx*P[:,0]+qy*P[:,1]); S.append((np.cos(ph).sum()**2+np.sin(ph).sum()**2)/len(P))
    mine = dict(size=(nbond*size)[far].sum()/nbond[far].sum(), large=int(big.sum()), largest=int(size.max()), near_all=allp, near_same=int(same), s160=float(np.mean(S)))
    row = [r for r in json.loads((Path(R)/f"runs/exp-025/series/exp-025-c{c}-{a}-s31-p{p:02d}.json").read_text()) if r["t"] == (step-700000)/1000][0]
    tool = dict(size=row["size"], large=row["large"], largest=row["largest"], near_all=sum(row["near_all"]), near_same=sum(row["near_same"]), s160=row["s_large"][0])
    return (c, a, p, step), mine, tool
if __name__ == "__main__":
    jobs = [(str(R),1095,"lit",5,3700000),(str(R),1095,"dark",4,3100000),(str(R),1007,"lit",5,3500000),(str(R),1115,"lit",3,2700000),(str(R),1016,"lit",4,3000000),(str(R),1016,"dark",5,3700000)]
    with ProcessPoolExecutor(2) as ex:
        for k, a, b in ex.map(one, jobs):
            print(k, "\n   own ", {q: round(v, 4) for q, v in a.items()}, "\n   tool", {q: round(v, 4) for q, v in b.items()}, flush=True)
