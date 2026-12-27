"""Best kind of the spot search, from raw files with code shared with neither bigworld.py nor exp025_spots.py (kinds, molecules, neighbours, score)."""
import sys, math, collections, numpy as np
sys.path.insert(0, sys.argv[2])
from separate_code import refine
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
def one(j):
    R, c, a, t = j; step = 700000+1000*t; d = Path(R)/f"runs/exp-025/exp-025-c{c}-{a}-s31/p{(t-1)//500:02d}"
    pos = np.fromfile(d/f"snapshots/pos_{step}.f32","<f4").astype(float).reshape(-1,2); nb = np.fromfile(d/f"snapshots/bonds_{step}.i32","<i4").reshape(-1,4)
    ty = np.fromfile(d/"final_state/types.i32","<i4"); n = len(ty); L = math.sqrt(n/0.4); par = list(range(n))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, k in zip(*np.nonzero(nb >= 0)):
        q = nb[i, k]
        if q > i:
            x, y = find(int(i)), find(int(q))
            if x != y: par[max(x, y)] = min(x, y)
    root = np.array([find(i) for i in range(n)]); ids, m = np.unique(root, return_inverse=True); size = np.bincount(m)
    dd = pos-pos[root]; dd -= L*np.round(dd/L); cen = (pos[ids]+np.stack([np.bincount(m, dd[:, q])/size for q in (0,1)],1)) % L
    sp = L/20; v = np.abs((cen/sp)%1-.5)*sp; sel = np.nonzero((size>=8)&(np.hypot(v[:,0],v[:,1])>=14.3))[0]
    lab = refine(ty, nb); order = np.lexsort((lab, m)); cuts = np.concatenate([[0], np.cumsum(size)]); sl = lab[order]
    K = [sl[cuts[q]:cuts[q+1]].tobytes() for q in sel]; C = cen[sel]; cnt = collections.Counter(K); nc = int(L//20); cell = collections.defaultdict(list); allp = 0; per = collections.Counter()
    for q, (x, y) in enumerate((C/L*nc).astype(int)%nc): cell[x,y].append(q)
    for (x, y), A in cell.items():
        for dx, dy in ((0,0),(1,0),(0,1),(1,1),(1,-1)):
            for k in (A if not (dx or dy) else cell.get(((x+dx)%nc,(y+dy)%nc), [])):
                for i in A:
                    if (dx or dy) or k > i:
                        e = C[i]-C[k]; e -= L*np.round(e/L)
                        if e[0]**2+e[1]**2 < 400:
                            allp += 1
                            if K[i] == K[k]: per[K[i]] += 1
    N = len(K); f = lambda k, u: k*math.log(k/u)-(k-u) if k > u else 0
    s, kind = max((f(k, cnt[q]*(cnt[q]-1)/2*allp/(N*(N-1)/2)), q) for q, k in per.items())
    return (c, a, t), round(s, 5), per[kind], cnt[kind]
if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex:
        for r in ex.map(one, [(sys.argv[1],1016,"lit",2500),(sys.argv[1],1016,"dark",2500),(sys.argv[1],1007,"lit",2500),(sys.argv[1],1095,"lit",3000)]): print(*r, flush=True)
