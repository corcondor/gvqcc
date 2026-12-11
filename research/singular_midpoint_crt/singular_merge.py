"""Singular CRT merge, #625 864Q arbitrary dirty-target ABI.
Research only; original DQI builder Syed Asad Ali / Konrad and contributors.
Field tensor masks reproduced from #620/#625, preserve upstream attribution.
No full DQI, native KickMix or official score claim.
"""
from collections import defaultdict
from pathlib import Path
import hashlib,json,random
W=(3772,3676,3772);l=4;r=5
def gf(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z
E=[1]
for _ in range(4094):E.append(gf(E[-1],2))
assert len(set(E))==4095
L=[0]*4096
for i,x in enumerate(E):L[x]=i
E*=2
def m(a,b):return E[L[a]+L[b]] if a and b else 0
def inv(a):assert a;return E[4095-L[a]]
def evalp(a,x):
    y=0
    for c in reversed(a):y=m(y,x)^c
    return y
Q0=m(W[0],inv(W[2]));Q1=m(W[1],inv(W[2]))
assert all(evalp(W,x) for x in range(4096))
def rem(a):
    a0=a1=0
    for c in reversed(a):a0,a1=c^m(Q0,a1),a0^m(Q1,a1)
    return a0,a1
def inverse(A):
    n=len(A);A=[list(row)+[int(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        p=next(i for i in range(j,n) if A[i][j]);A[j],A[p]=A[p],A[j]
        d=inv(A[j][j]);A[j]=[m(x,d) for x in A[j]]
        for i in range(n):
            if i!=j:
                d=A[i][j];A[i]=[x^m(d,y) for x,y in zip(A[i],A[j])]
    assert all(A[i][j]==int(i==j) for i in range(n) for j in range(n))
    return [a[n:] for a in A]
banks={};pos=0
for side,k in ((0,r),(1,l),(2,l+r)):
    for i in range(2):
        for j in range(2):
            banks[side,i,j]=list(range(pos,pos+12*(k+1-i-j),12));pos+=12*(k+1-i-j)
assert pos==864
def combine(*parts):
    z={}
    for d in parts:
        for i,a in d.items():z[i]=z.get(i,0)^a
    return {i:a for i,a in z.items() if a}
def scale(d,c):return {i:m(a,c) for i,a in d.items() if a and c}
def lm(side,i,j,mode,arg=0):
    b=banks[side,i,j];n=len(b)
    if mode=='point':
        c=[1]
        for k in range(1,n):c.append(m(c[-1],arg))
    elif mode=='rem':c=[rem([0]*k+[1])[arg] for k in range(n)]
    elif mode=='top':c=[0]*(n-1)+[1]
    return {p:a for p,a in zip(b,c) if a}
output={}
for i in range(2):
    for j in range(2):
        b=banks[2,i,j];n=len(b)
        modes=[('point',x) for x in range(6 if i+j==2 else 7)]+[('rem',0),('rem',1)]
        if i+j==0:modes+=[('top',0)]
        assert len(modes)==n
        A=[[lm(2,i,j,mode,arg).get(p,0) for p in b] for mode,arg in modes]
        B=inverse(A)
        for k,mode in enumerate(modes):output[i,j,*mode]={p:B[t][k] for t,p in enumerate(b) if B[t][k]}
def dest(ij,mode,arg):return combine(*(output[i,j,mode,arg] for i,j in ij))
terms=[]
def term(a,b,out):
    assert a and b and out
    terms.append((a,b,out))
for x in range(7):
    a,b,c,d=[scale(lm(0,i,j,'point',x),evalp(W,x) if j else 1) for i,j in ((0,0),(0,1),(1,0),(1,1))]
    e,f,g,h=[lm(1,i,j,'point',x) for i,j in ((0,0),(0,1),(1,0),(1,1))]
    if x<6:
        for u,v,ij in [(combine(a,d),combine(e,h),[(0,0),(1,1)]),(combine(c,d),e,[(1,0),(1,1)]),(a,combine(f,h),[(0,1),(1,1)]),(d,combine(g,e),[(0,0),(1,0)]),(combine(a,b),h,[(0,0),(0,1)]),(combine(c,a),combine(e,f),[(1,1)]),(combine(b,d),combine(g,h),[(0,0)])]:
            term(u,v,dest(ij,'point',x))
    else:
        for i,j,u,v,uu,vv in [(0,0,a,e,b,g),(0,1,a,f,b,h),(1,0,c,e,d,g)]:
            term(u,v,dest([(i,j)],'point',x));term(uu,vv,dest([(i,j)],'point',x))
for i in range(2):
    for j in range(2):
        a,b=[lm(0,i,0,'rem',k) for k in range(2)]
        c,d=[lm(1,0,j,'rem',k) for k in range(2)]
        o0=dest([(i,j)],'rem',0);o1=dest([(i,j)],'rem',1)
        term(a,c,combine(o0,o1))
        term(b,d,combine(scale(o0,Q0),scale(o1,Q1^1)))
        term(combine(a,b),combine(c,d),o1)
term(lm(0,0,0,'top'),lm(1,0,0,'top'),dest([(0,0)],'top',0))
term(scale(lm(0,0,1,'top'),W[2]),lm(1,1,0,'top'),dest([(0,0)],'top',0))
assert len(terms)==62
actual=defaultdict(int);expected=defaultdict(int)
for a,b,z in terms:
    for i,x in a.items():
        for j,y in b.items():
            v=m(x,y)
            for k,c in z.items():actual[i,j,k]^=m(v,c)
for i in range(2):
    for j in range(2):
        for t in range(2):
            for p,a in enumerate(banks[0,i,t]):
                for q,b in enumerate(banks[1,t,j]):
                    for k,c in enumerate(W if t else [1]):
                        expected[a,b,banks[2,i,j][p+q+k]]^=c
actual={k:v for k,v in actual.items() if v};expected={k:v for k,v in expected.items() if v}
assert actual==expected
S=[112,135,197,330,332,419,484,668,678,731,831,866,1040,1488,1587,1592,1634,1704,1803,1868,1890,1906,2054,2224,2380,2480,2582,2608,2640,2709,2765,2838,2916,2919,2940,2981,3029,3040,3188,3326,3420,4050]
PAIRS=[(i,j) for i in range(12) for j in range(i,12)]
def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b
def form(a):return sum(((a>>i&1)*(a>>j&1))<<k for k,(i,j) in enumerate(PAIRS))
piv={}
for i,a in enumerate(S):
    x=form(a);c=1<<i
    while x:
        j=x.bit_length()-1
        if j not in piv:piv[j]=(x,c);break
        y,d=piv[j];x^=y;c^=d
    else:raise AssertionError('dependent')
def coord(x):
    c=0
    while x:
        j=x.bit_length()-1;y,d=piv[j];x^=y;c^=d
    return c
cs=[coord(sum(((gf(1<<i,1<<j)>>b)&1)<<k for k,(i,j) in enumerate(PAIRS))) for b in range(12)]
T=[(a,sum(((c>>i)&1)<<b for b,c in enumerate(cs))) for i,a in enumerate(S)]
for i in range(12):
    for j in range(12):
        x=0
        for a,w in T:
            if a>>i&1 and a>>j&1:x^=w
        assert x==gf(1<<i,1<<j)
def inputmask(d,u):
    return sum((1<<(i+j)) for i,c in d.items() for j in range(12) if (m(c,1<<j)&u).bit_count()&1)
def outputmask(d,w):return sum(m(c,w)<<i for i,c in d.items())
products=[]
for a,b,z in terms:
    for u,w in T:
        aa=inputmask(a,u);bb=inputmask(b,u);zz=outputmask(z,w)
        assert aa and bb and zz and not (aa&bb or aa&zz or bb&zz)
        products.append((aa,bb,zz))
assert len(products)==2604
def gates():
    for a,b,z in products:
        u,*aa=bits(a);v,*bb=bits(b);t,*zz=bits(z)
        pre=[(0,i,u) for i in aa]+[(0,i,v) for i in bb]+[(0,t,i) for i in zz]
        yield from pre;yield (1,u,v,t);yield from reversed(pre)
def ref(a):
    o=a.copy()
    for (i,j,k),c in expected.items():o[k//12]^=m(c,m(a[i//12],a[j//12]))
    return o
def main():
    rng=random.Random(20261207);n=1024
    cases=[[rng.randrange(4096) for _ in range(pos//12)] for i in range(n)]
    for i in range(0,n,31):cases[i][:4*r+4*l]=[0]*(4*r+4*l)
    desired=[ref(a) for a in cases]
    q=[sum(((a[i//12]>>(i%12))&1)<<j for j,a in enumerate(cases)) for i in range(pos)]
    want=[sum(((a[i//12]>>(i%12))&1)<<j for j,a in enumerate(desired)) for i in range(pos)]
    old=q.copy();ops=0;paid=0;h=hashlib.sha256()
    for g in gates():
        if g[0]==0:
            _,u,v=g;q[v]^=q[u];line=f'CX q{u} q{v}\n'
        else:
            _,u,v,t=g;q[t]^=q[u]&q[v];paid+=1;line=f'CCX q{u} q{v} q{t}\n'
        h.update(line.encode());ops+=1
    assert q==want
    for g in gates():
        if g[0]==0:_,u,v=g;q[v]^=q[u]
        else:_,u,v,t=g;q[t]^=q[u]&q[v]
    assert q==old
    assert (paid,ops,h.hexdigest())==(2604,707780,'a27dbc179ddb7e9757dfea74a242ec457d819f95848ce8d88013728f173007f5')
    print(json.dumps(dict(CCX=paid,operations=ops,qubits=pos,scalar_products=len(terms),coefficient_checks=len(expected),tensor_basis_checks=144,replay=n,restore=n,errors=0,sha256=h.hexdigest(),scope='local independent gate replay only'),indent=2))
if __name__=='__main__':main()
