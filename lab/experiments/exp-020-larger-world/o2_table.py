"""Bond counts and molecule sizes (O2) in all four 1095 pairs, old and larger world (exploratory, zero runs)."""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "exp-019-free-partners"))
import swap_null as Q  # noqa: E402

X=Q.X; ci=X.W.ci_full(1095); val=np.asarray(ci['valence']); K=len(ci['Estar'])
print('valence',val,'pairs',ci['pairs'])
tp=X.TP_MAIN; T=[t for t in tp.coarse_times() if t>tp.late[0]]
for pre,sufs in (('exp-019-c1095',('','s2')),('exp-020-c1095',('','s2'))):
  for s in sufs:
    out={}
    for a in X.ARMS:
      c=X.Z.RunCtx(X.RUNS/f'{pre}-{a}{s}'); M=[];o=[]
      for t in T:
        p,b=c.load(X.START_STEP+X.E.tstep(t)); M.append(Q.counts(p,b,c,K)*1e4)
        o.append((Q.o2(p,b,c),Q.o2(p,X.without_pairs(b,c.types,ci['pairs']),c)))
      out[a]=np.mean(M,0); o=np.array(o)
      print(pre,s,a,'O2 with/without mean',o.mean(0).round(2),'thirds without',[round(x.mean(),2) for x in np.array_split(o[:,1],3)])
    d=out['F9']-out['F0']
    print('  changes ≥5 per 1e4:',{(i,j):(round(out['F0'][i,j]),round(out['F9'][i,j])) for i in range(K) for j in range(K) if abs(d[i,j])>=5})
