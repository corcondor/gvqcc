"""Exact arithmetic audit on all intervals of #622's 27 extracted public weights.

No physical KMB generation, global tensor-rank lower bound or score claim.
"""
from pathlib import Path
from functools import lru_cache
from itertools import permutations, product
from fractions import Fraction
import random
import re

src = (Path(__file__).resolve().parents[1] / "q36c_paired_continuant" / "Paired.lean").read_text()
triples = re.search(r"def fieldChecks[^\n]*:= \[([^\n]*)\]", src).group(1)
W = [[int(a), int(b), int(a)] for a,b,_ in re.findall(r"\((\d+),(\d+),(\d+)\)",triples)]
assert len(W)==27

def mul0(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z
exp=[1]
for _ in range(4094):exp.append(mul0(exp[-1],2))
assert len(set(exp))==4095
log=[0]*4096
for i,v in enumerate(exp):log[v]=i
exp*=2
def mul(a,b):return exp[log[a]+log[b]] if a and b else 0
def inv(a):
    assert a
    return exp[4095-log[a]]
def prod(xs):
    z=1
    for a in xs:z=mul(z,a)
    return z
def evalp(p,x):
    y=0
    for a in p[::-1]:y=mul(y,x)^a
    return y
def pmul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]^=mul(x,y)
    return z
def pp(xs):
    z=[1]
    for x in xs:z=pmul(z,x)
    return z
def rank(rows):
    piv={}
    for a in rows:
        a=a.copy()
        for j in reversed(range(len(a))):
            if not a[j]:continue
            if j in piv:
                b=piv[j];v=a[j]
                for i in range(j+1):a[i]^=mul(v,b[i])
            else:
                v=inv(a[j]);piv[j]=[mul(x,v) for x in a];break
    return len(piv)
def all_windows():
    norms=[tuple(mul(x,inv(w[0])) for x in w) for w in W]
    assert len(set(norms))==14
    assert all(norms[j]==norms[j+1] for j in range(1,27,2))
    assert all(evalp(w,x) for w in W for x in range(4096))
    hist={}
    for s in range(27):
        for k in range(1,28-s):
            m=k//2
            rows=[]
            for i in range(m):
                B=pp(W[s+2*j+int(j>i)] for j in range(m))
                rows.extend((B+[0],[0]+B))
            r=rank(rows)*12
            expected=0 if not m else (24 if s%2 else 24*m)
            assert r==expected,(s,k,r)
            hist[r]=hist.get(r,0)+1
    assert sum(hist.values())==378
    return hist

def det(M):
    M=[r[:] for r in M];z=1
    for j in range(len(M)):
        i=next((i for i in range(j,len(M)) if M[i][j]),None)
        if i is None:return 0
        M[j],M[i]=M[i],M[j]
        a=M[j][j];z=mul(z,a);iv=inv(a)
        for k in range(j+1,len(M)):
            if M[k][j]:
                s=mul(M[k][j],iv)
                for l in range(j+1,len(M)):M[k][l]^=mul(s,M[j][l])
    return z
def transport(a,w,p=1,q=0):
    for A,W_ in zip(a,w):p,q=mul(A,p)^mul(W_,q),p
    return p,q
def schur(a,w):
    m=len(a)//2;e=[1];o=[1]
    for i in range(m):e.append(mul(e[-1],w[2*i+1]))
    for i in range(1,m):o.append(mul(o[-1],w[2*i]))
    sig=[0]*(m+1)
    for i in reversed(range(m)):
        sig[i]=sig[i+1]^mul(a[2*i+1],mul(o[i],inv(e[i+1])))
    alpha=[mul(a[2*i],mul(e[i],inv(o[i]))) for i in range(m)]
    M=[[int(i==j)^mul(sig[max(i,j)],alpha[j]) for j in range(m)] for i in range(m)]
    return mul(e[-1],det(M))
def aligned_data(a,w):
    m=len(a)//2;sc=[1]
    for x,y in zip(w[::2],w[1::2]):sc.append(mul(sc[-1],mul(y,inv(x))))
    beta=[mul(a[2*i+1],inv(sc[i+1])) for i in range(m)]
    v=[mul(sc[i],a[2*i]) for i in range(m)]
    sig=[0]*(m+1)
    for i in reversed(range(m)):sig[i]=sig[i+1]^beta[i]
    return sc,v,beta,sig
def aligned_half(a,w):
    sc,v,beta,sig=aligned_data(a,w);m=len(v)
    M=[[(w[2*i] if i==j else 0)^mul(sig[max(i,j)],v[j]) for j in range(m)] for i in range(m)]
    return mul(sc[-1],det(M))
def subset_eval(a,w):
    sc,v,beta,sig=aligned_data(a,w);m=len(v);z=0
    for mask in range(1<<m):
        ids=[i for i in range(m) if mask>>i&1]
        q=prod(w[2*i] for i in range(m) if not mask>>i&1)
        if ids:
            q=mul(q,prod(v[i] for i in ids))
            q=mul(q,sig[ids[-1]])
            q=mul(q,prod(sig[i]^sig[j] for i,j in zip(ids,ids[1:])))
        z^=q
    return mul(sc[-1],z)
def normal_state(a,w,p,q):
    sc,v,beta,sig=aligned_data(a,w)
    for i in range(len(v)):
        q=mul(w[2*i],q)^mul(v[i],p)
        p=mul(w[2*i],p)^mul(beta[i],q)
    return mul(sc[-1],p),q
def verify():
    rng=random.Random(20261202)
    counts=[0,0,0,0]
    for s in range(27):
        for k in range(2,28-s,2):
            for trial in range(2):
                A=[[rng.randrange(4096),rng.randrange(4096)] for _ in range(k)]
                if trial:
                    A[0]=[0,0];A[-1]=[0,0]
                    if k>=4:A[k//2]=[0,0]
                for x in range(k+1):
                    a=[evalp(p,x) for p in A];w=[evalp(p,x) for p in W[s:s+k]]
                    v=transport(a,w)[0]
                    assert schur(a,w)==v;counts[0]+=1
                    if s%2:
                        assert aligned_half(a,w)==v;counts[1]+=1
                        if k<=12 or x==0:
                            assert subset_eval(a,w)==v;counts[2]+=1
                        # Arbitrary boundary state, including both standard basis vectors.
                        for p,q in [(1,0),(0,1),(0,0),((13*x+117*trial+1)%4096,(29*x+71*s+1)%4096)]:
                            assert normal_state(a,w,p,q)==transport(a,w,p,q)
                            counts[3]+=1
    assert counts==[4004,2002,994,8008],counts
    return counts

# Degree-aware, forward-only polynomial matrix multiplication model.
# Public W powers can be factored out of each bilinear input.
def mat(k):
    return [[(k,True),(k-1,k>1)],[(k-1,k>1),(k-2,k>2)]]
def combine(*ts):
    z=set()
    for t in ts:z.symmetric_difference_update(t)
    return z
def cost(A,B):
    if not A or not B or not any(x[1] for x in A) or not any(x[1] for x in B):return 0
    def degree(T):
        w=min(x[2] for x in T)
        return max(x[0]+2*(x[2]-w) for x in T)
    return degree(A)+degree(B)+1
def matrices(l,r,side):
    A=[[{(d,v,int(side==0 and j==1),(0,i,j))} if d>=0 else set() for j,(d,v) in enumerate(row)] for i,row in enumerate(mat(r))]
    B=[[{(d,v,int(side==1 and i==1),(1,i,j))} if d>=0 else set() for j,(d,v) in enumerate(row)] for i,row in enumerate(mat(l))]
    return A,B
def strassen(A,B):
    (a,b),(c,d)=A;(e,f),(g,h)=B
    return sum(cost(x,y) for x,y in [(combine(a,d),combine(e,h)),(combine(c,d),e),(a,combine(f,h)),(d,combine(g,e)),(combine(a,b),h),(combine(c,a),combine(e,f)),(combine(b,d),combine(g,h))])
@lru_cache(None)
def merge(l,r):
    opts=[]
    for side in (0,1):
        A,B=matrices(l,r,side)
        opts.append(sum(cost(A[i][k],B[k][j]) for i,j,k in product(range(2),repeat=3)))
        for ps,qs,rs in product(permutations(range(2)),repeat=3):
            a=[[A[i][j] for j in qs] for i in ps];b=[[B[i][j] for j in rs] for i in qs]
            opts.append(strassen(a,b))
    return min(opts)
@lru_cache(None)
def build(k):
    if k==1:return 0
    return min(build(l)+build(k-l)+merge(l,k-l) for l in range(1,k))
def segment(rho,aligned=False):
    dp=[(Fraction(0),[])]
    for e in range(1,28):
        v=(dp[-1][0]+e+7,dp[-1][1]+[(e,1)])
        for k in range(3,e+1):
            s=e-k+1
            if aligned and (s%2 or k%2):continue
            c=dp[e-k][0]+build(k)*(1+rho)+4*(6+e)-2
            if c<v[0]:v=(c,dp[e-k][1]+[(s,k)])
        dp.append(v)
    return (567-dp[-1][0])*42,[x for x in dp[-1][1] if x[1]>1]
if __name__=="__main__":
    print("rank_histogram",all_windows())
    print("Schur, aligned, subset, arbitrary boundary:",verify())
    assert build(26)==558 and build(10)==115 and build(11)==138
    print("terminal (k, baseline, build, apply, pre-cleanup CCX)")
    for k in (6,8,10,11,12,14,16,18,20,22,24,26):
        S=sum(range(35-k,35));print(k,S,build(k),130,(S-build(k)-130)*42)
    for r in map(Fraction,("0","1/8","1/4","3/8","1/2","13/25")):
        print("cleanup",str(r),"all",segment(r),"aligned",segment(r,True))
    assert segment(Fraction(0),True)==(2100,[(18,10)])
    print("PASS; forward arithmetic only; no circuit savings claimed")
