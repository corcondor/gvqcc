import json, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
d=json.load(open('pairlb.json')); K=len(d['keys'])
P=np.array([[m>>k&1 for k in range(K)] for m in range(1,1<<(K-1))])  # 任意のブール制御（補集合は同じ）
pairs=[(a,b) for a in range(K) for b in range(a+1,K)]
A=np.array([(P[:,a]!=P[:,b]).astype(int) for a,b in pairs])
for name in ['B3','B5','B5C7','all']:
    R=np.array(d['R'][name]); lb=np.array([R[a,b] for a,b in pairs])
    res=milp(c=np.ones(len(P)),constraints=LinearConstraint(A,lb,np.inf),integrality=np.ones(len(P)),bounds=Bounds(0,np.inf),options={'time_limit':300})
    print(name,'any-control bound',res.fun,res.status,flush=True)
