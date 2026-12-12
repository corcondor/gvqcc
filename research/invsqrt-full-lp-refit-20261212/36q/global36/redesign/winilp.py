import json, numpy as np, itertools
from scipy.optimize import milp, LinearConstraint, Bounds
d=json.load(open('lend.json'))
Z={int(k):v for k,v in d['Z'].items()}; keeps=d['keeps']; nk=len(keeps)
times=sorted(set(t for k in keeps for t in range(k[2]+1,k[3]+1)))
WIN={'q7':(8716,10727),'q24':(9477,13254),'q31':(9852,14024),'q22':(9977,14036)}
def solve(wins):
    A=[];ub=[]
    for t in times:
        row=[1 if k[2]<t<=k[3] else 0 for k in keeps]
        if sum(row)==0: continue
        ex=sum(1 for w in wins if WIN[w][0]<=t<WIN[w][1])
        A.append(row); ub.append(Z.get(t,0)+ex)
    for s in sorted(set(k[0] for k in keeps)):
        A.append([1 if k[0]==s else 0 for k in keeps]); ub.append(1)
    r=milp(-np.array([k[1] for k in keeps]),constraints=LinearConstraint(np.array(A),-np.inf,np.array(ub)),integrality=np.ones(nk),bounds=Bounds(0,1))
    return round(-r.fun,2)
for k in range(1,5):
    for c in itertools.combinations(WIN,k): print(c,solve(c))
