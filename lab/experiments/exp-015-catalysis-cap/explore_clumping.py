import numpy as np, json, sys, os
run=sys.argv[1]; a,b=int(sys.argv[2]),int(sys.argv[3]); R=float(sys.argv[4]) if len(sys.argv)>4 else 5.0
d=f'runs/{run}'; c=json.load(open(f'{d}/config.json')); L=c['L']
V=np.array([[v['x'],v['y']] for v in c['vents']]); far=8.0+4.7
ty=np.fromfile(f'{d}/final_state/types.i32',dtype=np.int32)
st=sorted(int(f[6:-4]) for f in os.listdir(f'{d}/snapshots') if f.startswith('bonds_'))
st=[s for s in st if 2200000< s <=3700000]
rng=np.random.default_rng(0)
def mind(P):
    dd=P[:,None,:]-V[None]; dd-=L*np.round(dd/L); return np.sqrt((dd**2).sum(-1)).min(1)
def neigh(P):
    if len(P)<2: return np.nan
    dd=P[:,None,:]-P[None]; dd-=L*np.round(dd/L); r=np.sqrt((dd**2).sum(-1)); np.fill_diagonal(r,1e9)
    return (r<R).sum(1).mean()
sc=a if (ty==a).sum()<=(ty==b).sum() else b
out=[]
for s in st[::5]:
    B=np.fromfile(f'{d}/snapshots/bonds_{s}.i32',dtype=np.int32).reshape(-1,4)
    P=np.fromfile(f'{d}/snapshots/pos_{s}.f32',dtype=np.float32).reshape(-1,2).astype(float)
    i=np.repeat(np.arange(len(B)),4); j=B.ravel(); m=(j>i)
    i,j=i[m],j[m]; pm=((ty[i]==a)&(ty[j]==b))|((ty[i]==b)&(ty[j]==a)); i,j=i[pm],j[pm]
    dv=P[j]-P[i]; dv-=L*np.round(dv/L); M=(P[i]+dv/2)%L
    M=M[mind(M)>=far]; n=len(M)
    S=P[(ty==sc)]; S=S[mind(S)>=far]
    if n<3: continue
    obs=neigh(M); nul=np.mean([neigh(S[rng.choice(len(S),n,replace=False)]) for _ in range(20)])
    out.append((n,obs,nul))
o=np.array(out)
if len(o): print(run, 'snaps',len(o),'mean n',o[:,0].mean().round(1),'obs',o[:,1].mean().round(2),'null',o[:,2].mean().round(2),'C',(o[:,1].mean()/o[:,2].mean()).round(2))
else: print(run,'too few')
