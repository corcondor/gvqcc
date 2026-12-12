import json, itertools, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
d=json.load(open('pairlb.json')); keys=np.array(d['keys']); K=len(keys)
pats=set()
for mask in range(1,1<<7):
    for c in (0,1):
        p=tuple(int((keys[k][[i for i in range(7) if mask>>i&1]].sum()+c)%2) for k in range(K))
        if len(set(p))>1: pats.add(p)
pats=sorted(pats); P=np.array(pats); print('patterns',len(P))
pairs=[(a,b) for a in range(K) for b in range(a+1,K)]
for name,R in d['R'].items():
    R=np.array(R)
    A=np.array([[int(P[j,a]!=P[j,b]) for j in range(len(P))] for a,b in pairs])
    lb=np.array([R[a,b] for a,b in pairs])
    res=milp(c=np.ones(len(P)),constraints=LinearConstraint(A,lb,np.inf),integrality=np.ones(len(P)),bounds=Bounds(0,np.inf))
    orig={'B3':3,'B4':3,'B5':6,'B5C7':7,'B6':6,'all':22}[name]
    print(name,'pair-bound min gates',round(res.fun),'(current',orig,')')
