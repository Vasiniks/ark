"""How many extra copies of a COMMON kind in one place would the spot search find?  n neighbours become the commonest kind."""
import sys, numpy as np
from pathlib import Path
R = Path(sys.argv[1]); sys.path[:0] = [str(R/"engine/tools"), str(R/"oracle")]
import bigworld as B, exp019 as X, exp025_spots as Z
for c in (1016, 1007, 1095):
    w = B.World("025", c, "lit", 31); d, step = w.piece(5), B.START+3_000_000
    ty = np.fromfile(d/"final_state/types.i32","<i4"); pos = np.fromfile(d/f"snapshots/pos_{step}.f32","<f4").astype(float).reshape(-1,2); b = np.fromfile(d/f"snapshots/bonds_{step}.i32","<i4").reshape(-1,4).astype(np.int64)
    size,_,h,cen,_ = B.molecules(pos,b,ty,w.L); v = (cen*20/w.L)%1-.5; use = (size>=8)&(np.hypot(v[:,0],v[:,1])*w.L/20>=B.R_FAR)
    C, K = cen[use], np.unique(h[use],return_inverse=True)[1].ravel(); p,q = X.close_pairs(C,w.L,20.); reg = np.zeros(len(p),int); nreg = np.array([len(p)])
    rng = np.random.default_rng(3); bar = np.quantile([Z.best(rng.permutation(K),p,q,reg,nreg)[0] for _ in range(100)],.99); top = np.bincount(K).argmax(); out = {}
    for n in (3,5,8,12,16,24,32):
        hit = 0
        for _ in range(20):
            off = C-C[rng.integers(len(C))]; off -= w.L*np.round(off/w.L); K2 = rng.permutation(K); K2[np.argsort((off**2).sum(1))[:n]] = top; hit += int(Z.best(K2,p,q,reg,nreg)[0] > bar)
        out[n] = hit
    print(c, "commonest kind has", np.bincount(K).max(), "in the world; planted found of 20:", out, flush=True)
