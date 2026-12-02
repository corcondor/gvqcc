"""Reproduce the restricted tensor search on normalized #618 GF(4096) products.
Actual 42-mask seed, shared by all 567 extracted physical multipliers.
No global tensor-rank lower bound or new full-circuit claim.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations

S=[112,135,197,330,332,419,484,668,678,731,831,866,1040,1488,1587,1592,1634,1704,1803,1868,1890,1906,2054,2224,2380,2480,2582,2608,2640,2709,2765,2838,2916,2919,2940,2981,3029,3040,3188,3326,3420,4050]
ij=list(combinations(range(12),2))+[(i,i) for i in range(12)]
def f(a):
    return sum(((a>>i)&1)*((a>>j)&1)<<k for k,(i,j) in enumerate(ij))
F=[f(a) for a in range(4096)]
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z
def basis(xs):
    p={}
    for i,x in enumerate(xs):
        c=1<<i
        while x:
            j=x.bit_length()-1
            if j not in p:p[j]=(x,c);break
            a,b=p[j];x^=a;c^=b
        else:raise AssertionError("dependent")
    return p
def red(x,p):
    c=r=0
    while x:
        j=x.bit_length()-1
        if j in p:a,b=p[j];x^=a;c^=b
        else:r^=1<<j;x^=1<<j
    return r,c
T=[sum(((mul(1<<i,1<<j)>>k)&1)<<l for l,(i,j) in enumerate(ij)) for k in range(12)]
p=basis([F[a] for a in S]);tc=[red(x,p) for x in T]
assert all(not r for r,c in tc)
g=[sum((c>>i&1)<<j for j,(r,c) in enumerate(tc)) for i in range(42)]
assert len(set(g))==42 and all(g)
R=[red(x,p) for x in F]
Q=[r for r,c in R];C=[c for r,c in R]
q=defaultdict(list)
for a in range(1,4096):q[Q[a]].append((a,C[a]))
assert Counter(map(len,q.values()))==Counter({1:4035,6:3,42:1})
def max_remove(V):
    rows=[sum((v>>i&1)<<j for j,v in enumerate(V)) for i in range(42)]
    ids=[i for i in range(42) if rows[i]];p={};best=0
    def push(a,b):
        while a:
            k=a.bit_length()-1
            if k not in p:p[k]=(a,b);return k
            x,y=p[k];a^=x;b^=y
        return -1 if b==0 else -2
    def dfs(k,n):
        nonlocal best
        if n+len(ids)-k<=best:return
        if k==len(ids):best=max(best,n);return
        i=ids[k];a=push(rows[i],g[i])
        if a!=-2:
            dfs(k+1,n+1)
            if a>=0:del p[a]
        dfs(k+1,n)
    dfs(0,0);return best
multi={k:v for k,v in q.items() if k and len(v)>1}
supports={k:reduce(int.__or__,[c^v[0][1] for a,c in v[1:]],0) for k,v in multi.items()}
assert all(x.bit_count()==9 for x in supports.values())
assert all(not(a&b) for a,b in combinations(supports.values(),2))
line=Counter()
for k,v in multi.items():
    for n in range(1,len(v)+1):
        for ss in combinations(v,n):
            V=[c^ss[0][1] for a,c in ss[1:]]
            line[42+n-max_remove(V)]+=1
assert line==Counter({42:36,43:153}),line
keys=sorted(k for k in q if k);tri=0
for i,a in enumerate(keys):
    for b in keys[i+1:]:
        c=a^b
        if c>b and c in q:
            assert not any(x in multi for x in (a,b,c))
            assert q[a][0][1]^q[b][0][1]^q[c][0][1]
            tri+=1
assert tri==1740,tri
# Non-symmetric forms in one quotient class must share the alternating part;
# the rank-two alternating part uniquely identifies a binary plane.
planes=0;hist=Counter();certs=Counter()
for a in range(1,4096):
    ra=Q[a];ca=C[a]
    for b in range(a+1,4096):
        c=a^b
        if c<=b:continue
        planes+=1;rb,rc=Q[b],Q[c]
        if ra and rb and rc and ra!=rb and ra!=rc and rb!=rc and (ra^rb)!=rc:continue
        cb,cc=C[b],C[c]
        v=[(0,0),(ra,ca),(rb,cb),(ra^rb^rc,ca^cb^cc),(ra^rc,ca^cc),(rb^rc,cb^cc)]
        z=defaultdict(list)
        for r,d in v:z[r].append(d)
        for w in z.values():
            if len(w)<2:continue
            assert len(set(w))==len(w)
            hist[len(w)]+=1
            certs[tuple(sorted(x^min(w) for x in w))]+=1
assert planes==2794155
assert hist==Counter({2:168615,3:1596,4:27,6:23}),hist
assert len(certs)==1502
out=Counter();memo={}
for w,m in certs.items():
    for k in range(2,len(w)+1):
        for ss in combinations(w,k):
            V=tuple(sorted(x^ss[0] for x in ss[1:]))
            if V not in memo:memo[V]=max_remove(V)
            out[42+k-memo[V]]+=m
assert out==Counter({42:40,43:176310,44:234,45:23}),out
print("actual quotient:",Counter(map(len,q.values())))
print("symmetric line:",line,"all-three-class planes:",tri,"min with three terms:44")
print("non-symmetric lines:",planes,"multi cosets:",sum(hist.values()),"subset trials:",sum(out.values()),"min:",min(out),out)
print("PASS restricted searches; no 41-term candidate")
