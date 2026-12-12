"""Cost certificate on an exact b1384 branch. Run as degree_tail.py."""
from pathlib import Path
import hashlib,json,sys,kickmix
from itertools import combinations as cb
from functools import reduce
import numpy as np

sys.path.insert(0,str(Path(sys.argv[2]).resolve()))
import sym
path=Path(sys.argv[1])
digest=hashlib.sha256(path.read_bytes()).hexdigest()
assert digest=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
rows=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
assert rows[13368]=='HMR q15 b1384' and rows[13532]=='HMR q14 b1388'
s=sym.State()
s.apply(rows[:13368]);P=s.q[15]
s.apply(rows[13368:13369]);s.bits['b1384']=sym.ONE
s.apply(rows[13369:13500])
s.apply(rows[13500:13501]);s.bits['b1778']={}
s.apply(rows[13501:13532])
I=[8,20,24,12,33,4,19,3,0,23]
z=np.zeros(sym.N,dtype='u4')
for w in [sym.add(P,s.q[14])]+[s.q[i] for i in I[::-1]]:
    assert not any(map(len,w))
    v=w.get(frozenset(),0)
    z=2*z+np.unpackbits(np.frombuffer(v.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N]
zs=list(map(int,np.unique(z)))
assert len(zs)==len({z&1023 for z in zs})==550
L=[z&1023 for z in zs]
U=(1<<len(L))-1
a,b,d,f,g,h,j,l,e,p=[sum(((v>>r)&1)<<i for i,v in enumerate(L)) for r in range(10)]
n=a&p
G=((U^l^g^f^a^p^n)&(e^p^n))^p^n
H=((l^U^a^f)&(g^U^a^f))^U^a^f
X=[a,b,d,f,g,h,j,l,e,p,n,G,H]
q=sum(1<<i for i,z in enumerate(zs) if z>>10)

def ins(B,x,t=0):
    while x:
        h=x.bit_length()
        if h not in B:
            B[h]=x,t
            return 0
        v,m=B[h]
        x^=v
        t^=m
    return t
def red(B,x):
    for i in sorted(B,reverse=True):
        if x>>(i-1)&1:x^=B[i][0]
    return x
def sp(M):
    a=[0]
    for x in M:a+=[s^x for s in a]
    return a
def subspace(B,d):
    C={}
    ins(C,U)
    for r in range(1,d+1):
        for w in cb(B,r):ins(C,reduce(int.__and__,w))
    return C

def kernel(B,d):
    C=subspace(B,d)
    if red(C,q):return []
    M={};K=[]
    for i,v in enumerate(B):
        u=ins(M,red(C,q&v),1<<i)
        if u:K.append(u)
    if len(K)<d:return []
    if len(K)==d:
        Xs=sp(B)
        if red(subspace(B,d-1),q^reduce(int.__and__,[Xs[w] for w in K],U)):return []
    return K

assert red(subspace(X,3),q)
K=kernel(X,4)
Z=sp(K)[1:]
planes=[(i,j) for i in Z for j in Z if i<j<i^j]
Xvals=sp(X)
remaining=[]
for i,j in planes:
    if kernel(X+[Xvals[i]&Xvals[j]],3):remaining.append([i,j])
print(json.dumps(dict(sha256=digest,inputs=sym.N,words=len(L),signals=I,
                      kernel_basis=K,planes=len(planes),remaining=remaining),indent=2))
assert len(planes)==2667 and not remaining
