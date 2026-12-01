import numpy as np, json, sys
from pathlib import Path
D=Path(sys.argv[1])
A=np.load(D/'code.npz')
R=np.load(D/'relations.npz')['relation']
exp=A['points'];xx=exp[A['physical']];N=4095
assert R.shape==(250,4024)
cols=[int.from_bytes(np.packbits(c,bitorder='little').tobytes(),'little') for c in R.T]
rows=[int.from_bytes(np.packbits(r,bitorder='little').tobytes(),'little') for r in R]
def select(inactive):
    basis={}
    for i in inactive:
        v=cols[i]
        while v:
            k=v.bit_length()-1
            if k not in basis:basis[k]=v;break
            v^=basis[k]
    free=next((i for i in range(250) if i not in basis),None)
    if free is None:return 0,0
    t=1<<free
    for k,v in sorted(basis.items()):
        if (t&v).bit_count()%2:t^=1<<k
    rel=0
    for i,r in enumerate(rows):
        if (t>>i)&1:rel^=r
    assert rel and all(not((rel>>int(i))&1) for i in inactive)
    return 250-len(basis),rel
rng=np.random.default_rng(20261201)
log=np.zeros(4096,np.int32);log[exp]=np.arange(N);omega=int(exp[N//3])
def m(a,b):return np.where((a!=0)&(b!=0),exp[(log[a]+log[b])%N],0)
v=np.arange(4096,dtype=np.int32);tr=v.copy()
for _ in range(11):v=m(v,v);tr^=v
co=rng.integers(0,4096,(512,36),dtype=np.int32);z=np.zeros((len(co),len(xx)),np.int32)
for c in co.T[::-1]:z=m(z,xx)^c[:,None]
p=((1^tr[z])&(1^tr[m(z,omega)])).astype(np.uint8)
pv=[int.from_bytes(np.packbits(row,bitorder='little').tobytes(),'little') for row in p]
report={}
for k in [0,70,128,249,250,300]:
    dims=[];weights=[];checks=0;errors=0
    for i in range(512):
        inactive=np.union1d(np.arange(k),np.flatnonzero(rng.integers(0,4096,len(xx))==0))
        dim,rel=select(inactive);dims.append(dim)
        if rel:
            pivot=rel.bit_length()-1;rest=rel^(1<<pivot)
            weights.append(rel.bit_count());a=(pv[i]&rest).bit_count()%2;orig=(pv[i]>>pivot)&1
            for hmr in [0,1]:
                errors+=int(a!=orig or (hmr&a)!=(hmr&orig));checks+=1
    report[str(k)]={'panels':512,'dimension_min':min(dims),'dimension_max':max(dims),'dimension_mean':sum(dims)/512,'eligible_panels':len(weights),'mean_relation_weight':sum(weights)/len(weights) if weights else None,'checks':checks,'errors':errors}
print(json.dumps(report,indent=2));assert all(v['errors']==0 for v in report.values())
