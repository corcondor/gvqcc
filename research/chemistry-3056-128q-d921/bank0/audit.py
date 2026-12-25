"""Replay the linear-algebra decisions independently. Python 3.10+."""
import json
from pathlib import Path
from functools import reduce
from operator import xor
D=Path(__file__).resolve().parent
old=json.loads((D/'evidence.json').read_text())
d=json.loads((D/'replay.json').read_text())
F=(1<<128)-1
def ids(v):
    while v:
        t=v&-v
        yield t.bit_length()-1
        v^=t
def X(it): return reduce(xor,it,0)
def apply(columns,mask): return X(columns[k] for k in ids(mask))
def red(B,x,mask=0):
    while x and x.bit_length() in B:
        y,w=B[x.bit_length()]
        x^=y
        mask^=w
    return x,mask
def bs(V):
    B={}
    for k,v in enumerate(V):
        x,u=red(B,v,1<<k)
        if x:B[x.bit_length()]=x,u
    return B
def rank(V): return len(bs(V))
def coords(B,v):
    r,c=red(B,v)
    assert not r
    return c
def tensor(g):
    return [sum(w<<(7*j) for j in ids(t)) for a,b,t in g for w in (b,a)]
def interleave(a,b): return [x for p in zip(a,b) for x in p]
G=d['gates']
P0,P=tensor(old['gates']),tensor(G)
changed=[i for i,(x,y) in enumerate(zip(old['gates'],G)) if x!=y]
assert changed==[13,16,34,57] and rank(P0)==rank(P)==188
B=bs(P)
Y=[coords(B,w)for w in P0]
V0=interleave(old['hu'],old['hv'])
V=[v&F for v in interleave(d['hu_199'],d['hv_199'])]
assert [X(y for x,y in zip(Y,V0) if x>>j&1)for j in range(188)]==V
diff=sum(x!=y for x,y in zip(V0,V))
assert diff==78
ch=old['cH'].copy()
cl=old['cL']
for g,v in [(old['gates'],V0),(G,V)]:
    for i,(a,b,m) in enumerate(g):
        for j in ids(m):
            ch[j]^=v[2*i]&v[2*i+1]
            cl^=(a&b)<<(7*j)
assert ch==[v&F for v in d['coeff_H_199']] and cl==d['coeff_L']
print('tensor rank',len(B),'changed masks',changed,'changed high controls',diff)
U=d['U81_199'].copy()
for k,(a,b,z)in enumerate(d['U144_gates']):
    pre=U[:14+k]
    assert U[14+k]==z==apply(pre,a)&apply(pre,b)
W=[v&F for v in U[:20] if v&F]
assert len(W)==19
K=d['first_gates']
T=W+[v for i in K for v in V[2*i:2*i+2]]+[V[31]]
p,q=[w&F for w in U[20:22]]
assert p==apply(W,29438)&apply(W,209120)
assert q==apply(W,73450)&apply(W,265714)
assert rank(T)==rank(T+[p^q])==84 and rank(T+[p])==85
assert rank(T+[v&F for v in U])==85
print('full-row collision rank',rank(T),'->',rank(T+[p]))
H=d['H_199'][:128]
Z=[apply(H,v)for v in old['Z']]
for k,z in enumerate(Z):
    B=U[:14]+Z[:k]
    coords(bs([x&y for i,x in enumerate(B)for y in B[:i+1]]),z)
    if k>=3: coords(bs(U[:56+k]),z)
assert rank(U+Z)==len(U)+3
print('terminal links external',3,'internal',6)
U+=[d['p2_199'],d['p3_199']]
grp={}
for i,r in enumerate(d['rows'][128:],128):
    grp.setdefault(r['0']&~0x70,[]).append(i)
def delta(x):
    return sum(((x>>a ^ x>>b)&1)<<j for j,(a,b) in enumerate((S[0],u) for S in grp.values() for u in S[1:]))
def kernel_dim(V):return rank(V)-rank([delta(x)for x in V])
assert kernel_dim(U)==64
for a,b in d['stage3']:
    coords(bs(U),a)
    coords(bs(U),b)
    U.append(a&b)
    assert len(U)==rank(U) and kernel_dim(U)==65
assert len(U)==88
print('prefix',len(U),'delta',len(U)-kernel_dim(U),'kernel',kernel_dim(U))
def val(mask,w):return (mask&w).bit_count()&1
def output(mask,low):
    z=sum((val(mask,x) ^ ((cl>>(7*j))>>(low-1)&1 if low else 0))<<j for j,x in enumerate(ch))
    for i,(a,b,t) in enumerate(G):
        x=val(mask,V[i*2])^((a>>(low-1))&1 if low else 0)
        y=val(mask,V[i*2+1])^((b>>(low-1))&1 if low else 0)
        if x&y:z^=t
    return z
pa=old['pa']
for i in range(128,227):
    m=sum((x>>i&1)<<k for k,x in enumerate(H))
    c=pa[str(i)]
    assert len(c)==len(set(c))
    for low in d['rows'][i]:
        tgt=output(m,int(low))
        assert all(output(x,int(low))==tgt for x in c)
    if i>=224:
        h=m^old['before'][i-224]
        assert h and all(not val(v&F,h)for v in U+Z[:3])
    else:assert m in c
print('initial candidates',sum(map(len,pa.values())),'multiple',sum(len(x)>1 for x in pa.values()),'repaired singleton rows 224-226')
fixed=[v&F for v in d['fix14_199'] if v&F]+[1<<128,1<<129,85<<131,(102<<131)^(1<<129),(120<<131)^(1<<130)]
pairs=[[V[i*2+j]^(g[j]<<131) for j in range(2)]for i,g in enumerate(G)]
def controls(perm):return [v for i in perm for v in pairs[i]]
R=d['ord_full'][35:]
assert rank(fixed+controls(R))==135
A=U.copy()
for k,i in enumerate(d['ord_full'][34:56],34):
    N=fixed+controls(d['ord_full'][k:])
    m=len(A)
    for v in (d['hu_199'][i],d['hv_199'][i]):
        if red(bs(A),v)[0]:A.append(v)
    if len(A)-m==1:print('single new direction at mixed step',k+1,'gate',i)
    assert rank(A)+7+rank(N)-138<=95
assert len(A)==130 and rank(fixed+controls(R[-38:]))==94
print('paid',131-9+4+94+1)
