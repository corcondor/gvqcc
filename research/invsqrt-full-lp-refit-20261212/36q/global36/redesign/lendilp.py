import json, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
d=json.load(open('lend.json'))
Z={int(k):v for k,v in d['Z'].items()}; keeps=d['keeps']; L=d['opts']
nk=len(keeps); nl=len(L)
times=sorted(set(t for k in keeps for t in range(k[2]+1,k[3]+1)))
for scale in (1.0,0.75,0.5):
    A=[];ub=[]
    for t in times:
        row=[1 if k[2]<t<=k[3] else 0 for k in keeps]+[-1 if o['e']<=t<o['r'] else 0 for o in L]
        if sum(row[:nk])==0: continue
        A.append(row); ub.append(Z.get(t,0))
    for s in sorted(set(k[0] for k in keeps)):
        A.append([1 if k[0]==s else 0 for k in keeps]+[0]*nl); ub.append(1)
    for w in set(o['w'] for o in L):
        for t in times:
            row=[0]*nk+[1 if (o['w']==w and o['e']<=t<o['r']) else 0 for o in L]
            if sum(row)>1: A.append(row); ub.append(1)
    c=-np.array([k[1] for k in keeps]+[-scale*o['cost'] for o in L])
    r=milp(c,constraints=LinearConstraint(np.array(A),-np.inf,np.array(ub)),integrality=np.ones(nk+nl),bounds=Bounds(0,1))
    x=np.round(r.x).astype(int)
    print('lend cost x',scale,'net saved',round(-r.fun,3),'keeps',x[:nk].sum(),'kept weight',round(sum(k[1] for k,v in zip(keeps,x[:nk]) if v),3),'lends',[(o['w'],o['stretch'],o['cost']) for o,v in zip(L,x[nk:]) if v])
