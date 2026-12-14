# rank-LP bound for a pattern-controlled linear window, auto wire selection.
# usage: rb3.py LO HI   (patterns = pid.npy thermometer patterns)
import sys;sys.path.insert(0,'/home/claude/deg');sys.path.insert(0,'/home/claude/q23')
import fsim,numpy as np,itertools,random
from scipy.optimize import linprog
K=fsim.load('/home/claude/q23/candb.kmb');ops=K[-1]
LO,HI=int(sys.argv[1]),int(sys.argv[2])
xs=np.arange(1,fsim.N+1,dtype=np.uint32);NS=len(xs)
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
pid=np.load('pid.npy'); P=int(pid.max()+1)
qa=fsim.run(ops[:LO],None,xs=xs)[0]; qb=fsim.run(ops[:HI],None,xs=xs)[0]
def datawires(q):
    out=[]
    for w in range(len(q)):
        u=unpack(q[w])
        if all(len(set(u[pid==p].tolist()))==1 for p in range(P)): continue
        out.append(w)
    return out
import os
Win=datawires(qa); Wout=[w for w in datawires(qb) if str(w) not in os.environ.get("EXCL","").split(",")]
print('inputs',Win); print('outputs',Wout)
A=np.stack([unpack(qa[w]) for w in Win],1).astype(object); B=np.stack([unpack(qb[w]) for w in Wout],1).astype(object)
ni,no=len(Win),len(Wout)
wa=[1<<i for i in range(ni)]; ai=(A*np.array(wa,dtype=object)).sum(1); ai=np.array([int(v)|(1<<ni) for v in ai],dtype=object)
bi=(B*np.array([1<<i for i in range(no)],dtype=object)).sum(1)
random.seed(1)
def insert(basis,x,tag=0):
    # basis: dict pivot->(vec,tag)
    while x:
        p=x.bit_length()-1
        if p in basis: bx,bt=basis[p]; x^=bx; tag^=bt
        else: basis[p]=(x,tag); return True,0
    return False,tag
maps={}
for p in range(P):
    m=np.nonzero(pid==p)[0]
    idx=m if len(m)<=6000 else np.random.default_rng(p).choice(m,6000,replace=False)
    basis={}; bad=0
    for k in idx:
        ok,res=insert(basis,int(ai[k]),int(bi[k]))
        if not ok and res: bad+=1
    maps[p]=basis
    print('pattern',p,'span dim',len(basis),'inconsistent',bad)
def apply(p,v):
    basis=maps[p]; tag=0
    while v:
        q=v.bit_length()-1
        if q not in basis: return None
        bx,bt=basis[q]; v^=bx; tag^=bt
    return tag
def intersect(p,q):
    # Zassenhaus over ints: vectors (u,u) for span p, (v,0) for span q, width ni+1
    W=ni+1; basis={}
    for bx,_ in maps[p].values(): insert(basis,(bx<<W)|bx)
    for bx,_ in maps[q].values(): insert(basis,(bx<<W))
    # reduce fully then pick vectors with high part zero
    res=[v for v in (vx for vx,_ in basis.values()) if (v>>W)==0]
    return res
def rank(vs):
    b={}; r=0
    for v in vs:
        ok,_=insert(b,v); r+=ok
    return r
req={}
for a_,b_ in itertools.combinations(range(P),2):
    I=intersect(a_,b_)
    D=[apply(a_,v)^apply(b_,v) for v in I]
    req[(a_,b_)]=rank(D)
print('required ranks',req)
pairs=list(req); cuts=[]
for mask in range(1,1<<(P-1)):
    S={i for i in range(P-1) if mask>>i&1}
    cuts.append([1 if ((a in S)!=(b in S)) else 0 for a,b in pairs])
r=linprog(np.ones(len(cuts)),A_ub=-np.array(cuts).T,b_ub=-np.array([req[p] for p in pairs]),bounds=(0,None),method='highs')
print("LP lower bound:",r.fun)
for k,v in enumerate(r.x):
    if v>1e-6: print(round(v,3),sorted(i for i in range(P-1) if (k+1)>>i&1))
