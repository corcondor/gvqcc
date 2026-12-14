import json, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
Z={int(k):v for k,v in json.load(open('Z.json')).items()}
r=json.load(open('gkeep.json'))
opts=[]
for d in r:
    for (m,b2,k2,tf,mz,fx) in d.get('opts',[]):
        opts.append((d['b'],d['w'],m,tf))
print('options',len(opts),'total weight',round(sum(o[1] for o in opts),2))
times=sorted(set(t for o in opts for t in range(o[2]+1,o[3]+1)))
for extra in (0,1,2,3):
    A=[];ub=[]
    for t in times:
        row=[1 if o[2]<t<=o[3] else 0 for o in opts]
        if sum(row)>1 or Z[t]+extra<1:
            A.append(row); ub.append(Z[t]+extra)
    # one option per site
    sites=sorted(set(o[0] for o in opts))
    for s in sites:
        A.append([1 if o[0]==s else 0 for o in opts]); ub.append(1)
    c=-np.array([o[1] for o in opts])
    res=milp(c,constraints=LinearConstraint(np.array(A),-np.inf,np.array(ub)),integrality=np.ones(len(opts)),bounds=Bounds(0,1))
    print('extra wires',extra,'saved paid',round(-res.fun,2),'chosen',int(round(sum(res.x))))
