"""Rank-first screen for deterministic erasure of costly measurement branches."""
import hashlib,json,random,sys
from scan import vals,FILE,MOD,depth
from cost import read,sensitivity
from fractions import Fraction
C={r['index']:r for r in sensitivity(read(FILE.read_bytes())[2]) if r['save']>0}
def basis(values):
    b={}
    for key,v in values:
        c=key
        while v and (p:=v.bit_length()) in b:
            y,k=b[p];v^=y;c^=k
        if v:b[v.bit_length()]=(v,c)
    return b
def reduce(v,b):
    c=0
    while v and (p:=v.bit_length()) in b:
        y,k=b[p];v^=y;c^=k
    return v,c
def replay(xs,mode):
    N=len(xs); ONE=(1<<N)-1
    q=[int.from_bytes(bytes(sum(((xs[x]>>k)&1)<<(x-i) for x in range(i,min(i+8,N))) for i in range(0,N,8)),'little') for k in range(22)]+[0]*14
    r=random.Random(90421+mode); b={}; stack=[1]
    for i,(o,w,k,j) in enumerate(vals):
        c=1 if j is None else b.get(j,0)
        if o==1:
            if j is None:stack.pop()
            else:stack.append(stack[-1]&c)
            continue
        if not stack[-1]&c:continue
        if i in C:yield i,q[:],ONE
        if o==80:q[w[0]]=0;b[k]=(mode&1 if mode<=1 else r.getrandbits(1))
        elif o==66:b[k]=1-b.get(k,0)
        elif o in (64,65):b[k]=o-64
        elif o in (17,33,49):
            prod=ONE
            for a in w[:-1]:prod&=q[a]
            q[w[-1]]^=prod
        elif o in (34,50):
            u,v=w[-2:];d=(q[u]^q[v])&(ONE if o==34 else q[w[0]])
            q[u]^=d;q[v]^=d
        else:assert o in (0,16,19,32,48),o
if __name__=='__main__':
    rr=random.Random(190744);xs=list(range(1,4097))+rr.sample(range(4097,MOD+1),4096)
    ans=[]
    for i,q,ONE in replay(xs,0):
        z=C[i]['wire']; live=[j for j in range(36) if j!=z and q[j] not in (0,ONE)];aff=[(1<<36,ONE)]+[(1<<j,q[j]) for j in live];b=basis(aff)
        x=q[z]; rem,code=reduce(x,b)
        if not rem:ans.append(C[i]|dict(type='affine',code=code,branch_depth=depth[i]));continue
        if C[i]['save']<=1:continue
        from itertools import combinations
        pairs=list(combinations(live,2))
        candidates=[(a,j) for a,j in pairs if not reduce(x^(q[a]&q[j]),b)[0]]
        if candidates:ans.append(C[i]|dict(type='one_literal_product',terms=candidates,branch_depth=depth[i]));continue
        full=basis(aff+[(0,q[a]&q[j]) for a,j in pairs])
        ans.append(C[i]|dict(type='nonquadratic' if reduce(x,full)[0] else 'quadratic_unknown',branch_depth=depth[i]))
    print(json.dumps(dict(candidates=len(C),tested_zero_history=sum(1 for _ in replay(xs,0)),findings=ans),indent=2))
