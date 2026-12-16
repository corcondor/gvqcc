"""Reproduce the 17-norm kernel quotient exclusion.
The 17 triples are extracted polar-product coordinates, NOT a full circuit.
Run with --full to exhaust the two-heavy-syndrome case.
"""
from collections import Counter
import sys

G = [
 (1,2,1),(4,8,2),(16,32,4),(64,128,8),(256,512,16),(1024,2048,32),
 (1502,2983,64),(2681,1959,128),(4007,2526,256),(1978,2655,512),
 (2438,3915,1024),(3218,2289,2048),(2856,3644,1466),(1986,3393,3990),
 (3284,2172,2351),(2838,1341,2120),(2537,4030,2867)
]
ODD=0x555
SWAP=sum(3<<(2*i) for i in range(6) if (24>>i)&1)
def J(x):
    return ((x&ODD)<<1)^((x>>1)&ODD)^(x&(ODD<<1))
def orient(x):
    return (x&~SWAP)|((x&SWAP&ODD)<<1)|((x&SWAP&(ODD<<1))>>1)
def wedge(a,b):
    return sum(1<<(i*(i-1)//2+j) for i in range(12) for j in range(i)
               if ((a>>i&1)&(b>>j&1))^((a>>j&1)&(b>>i&1)))
class Basis:
    def __init__(self): self.p={}
    def red(self,x):
        for i,v in sorted(self.p.items(),reverse=True):
            if x>>i&1: x^=v
        return x
    def add(self,x):
        x=self.red(x)
        if x: self.p[x.bit_length()-1]=x
        return x
S=[0]*12
for a,b,c in G:
    w=wedge(a,b)
    for j in range(12):
        if c>>j&1:S[j]^=w
B=Basis()
for s in S:B.add(s)
assert len(B.p)==12
D=Counter()
for a in range(1,4096):
    if a==min(a,J(a),J(J(a))):
        D[B.red(wedge(orient(a),orient(J(a))))]+=1
assert D[0]==0 and sum(D.values())==1365
assert Counter(D.values())==Counter({1:1355,2:5})
V=sorted(D)
H=[x for x in V if D[x]==2]
maxpair=max(sum(x!=h and (x^h) in D for x in V)//2 for h in H)
assert maxpair==4
I=Basis()
for a,b,c in G:I.add(B.red(wedge(a,b)))
assert len(I.p)==5
assert sum(c for z,c in D.items() if I.red(z)==0)==20
print("target rank 12; dictionary 1365; heavy 5; max pairs",maxpair,flush=True)
# For r<=16 with target S contained in the span of r chosen norms,
# quotient dimension d<=4 and the selected norms must contain >=12+d
# independent points. For d<=3 the global heavy count rules this out.
assert all((2**d-1)+min(5,2**d-1)<12+d for d in range(4))
# d=4, <=1 heavy: 16 points requires all 15 nonzero syndromes,
# hence seven disjoint pairs x,x+h; maxpair=4 rules this out.
if "--full" in sys.argv:
    get=D.get
    count=best=0
    for i,a in enumerate(H):
        for b in H[:i]:
            A=(0,a,b,a^b)
            for j,x in enumerate(V):
                if x in A:continue
                T=A+tuple(t^x for t in A)
                k=sum(get(t,0) for t in T)
                for y in V[j+1:]:
                    if y in T:continue
                    n=k+sum(get(t^y,0) for t in T)
                    count+=1
                    if n>best:best=n
    assert (count,best)==(9211247,13),(count,best)
    print("four-dimensional spans tested",count,"maximum occupancy",best)
    print("No <=16-term representation in the GF(4)-norm dictionary.")
else:
    print("Partial certificate; use --full for the exhaustive case.")
