#!/usr/bin/env python3
"""Independent research replay of the exact owner-uploaded C45 3215 archive.
Requires numpy; not the native KickMix or official verifier."""
import hashlib, json, pathlib, struct, sys
from collections import Counter
import numpy as np
N=1219
M=(1<<N)-1
MASK=(1<<(2*N))-1
H=struct.Struct('<16s4I9Q')
P=struct.Struct('<QQ')
C={0:(),1:(7,),2:(5,6),3:(2,3,4)}

def read(p):
    d=p.read_bytes(); h=H.unpack_from(d); off=H.size; cols={}
    assert h[0].hex()=='d750c7d5c329d326e3cc9f6834f2b8bf'
    assert h[1:5]==(2,128,1,6) and not any(h[11:])
    while off<len(d):
        k,n=P.unpack_from(d,off); off+=P.size
        if k: cols[k]=d[off:off+n]
        off+=n
    assert off==len(d) and len(cols[1])==h[5]
    it={k:iter(x[0] for x in struct.iter_unpack('<I',v))
        for k,v in cols.items() if 2<=k<=9}
    ops=[]
    for a in cols[1]:
        q=tuple(next(it[k]) for k in C[(a>>4)&3])
        b=next(it[8]) if a&64 else None
        c=next(it[9]) if a&128 else None
        ops.append((a,q,b,c))
    assert all(next(x,None) is None for x in it.values())
    return ops

def insert(b,v,c=0):
    while v:
        p=v.bit_length()-1
        if p not in b:
            b[p]=(v,c); return
        w,t=b[p]; v^=w; c^=t

def solve(b,v):
    c=0
    while v:
        p=v.bit_length()-1
        if p not in b:return None
        w,t=b[p];v^=w;c^=t
    return c

def bas(s):
    b={};insert(b,MASK,1<<128)
    for i,v in enumerate(s):insert(b,v,1<<i)
    return b

def rem(b,mask,v):
    while v&mask:v^=b[(v&mask).bit_length()-1][0]
    return v

def quotient(a,b):
    c=a.copy()
    for v,_ in b.values():insert(c,v)
    return len(c)-len(a)

def closure(u,goal):
    """Maximal iterative quadratic closure inside span(u), starting at goal."""
    bb=bas(goal); uu=bas(u); mask=sum(1<<p for p in uu)
    assert all(solve(uu,v) is not None for v in goal)
    v=goal.copy(); recipes=[]; kernel={}; terms=[]; products=[]; j=0
    while j<len(v):
        for i in range(j):
            p=v[i]&v[j]; idx=len(terms)
            terms.append((i,j)); products.append(p)
            r=solve(kernel,rem(uu,mask,p))
            if r is None:
                insert(kernel,rem(uu,mask,p),1<<idx); continue
            r^=1<<idx; f=0; recipe=[]
            while r:
                q=(r&-r).bit_length()-1
                f^=products[q]; recipe.append(terms[q]); r&=r-1
            if solve(bb,f) is not None:continue
            insert(bb,f); v.append(f); recipes.append(recipe)
            if len(bb)==len(uu):return v,recipes
        j+=1
    return v,recipes

def main(root):
    ref=json.loads(pathlib.Path(__file__).with_name('baseline.json').read_text())
    assert hashlib.sha256((root/'submission.npz').read_bytes()).hexdigest()==ref['npz']['sha256']
    A=np.load(root/'submission.npz')['angle_words']
    assert A.shape==(N,75) and A.min()>=0 and A.max()<128
    S=[sum(1<<a for a in range(N) if a>>j&1) for j in range(11)]
    W=[[sum(1<<a for a in range(N) if int(A[a,k*5+j])>>b&1)
        for j in range(5) for b in range(7)] for k in range(15)]
    totals=Counter()
    cuts={(1,33782),(1,34126),(5,33174),(7,33820),(7,34082),(11,33797)}
    for row in ref['banks']:
        k=int(row['file'].split('_')[-1].split('.')[0]); p=root/row['file']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
        ops=read(p); prev=[0]*35 if k==0 else W[k-1]; curr=W[k]
        selection=[x|(x<<N) for x in S]
        s=selection+[x|(y<<N) for x,y in zip(prev,curr)]+[0]*82
        goal=selection+[x|(y<<N) for x,y in zip(curr,prev)]
        phase=0; hist=[]; deficits=0; affine=0; hmr=0; ccx=0
        for i,(a,q,b,c) in enumerate(ops):
            if a==49:
                x,y,z=q; p=s[x]&s[y]; ccx+=1
                if (k,i) in cuts:
                    assert phase==0 and len(bas(s))==128 and len(bas(goal))==47
                    assert len(bas(s+goal))==129
                    v,rec=closure(s+goal,goal)
                    assert len(v)==128 and len(rec)==82
                    print('closure',k,i,'rank=129, 82 quadratic erasures')
                bb=bas(s[:z]+[0]+s[z+1:])
                if solve(bb,p) is not None:affine+=1
                hist.append(bas(s));hist=hist[-6:]
                s[z]^=p; ab=bas(s)
                for j,old in enumerate(reversed(hist[:-1]),start=2):
                    if quotient(old,ab)<j:deficits+=1
            elif a==33:s[q[1]]^=s[q[0]]
            elif a==17:s[q[0]]^=MASK
            elif a==80:
                assert b==0 and phase==0
                hmr+=1; phase=s[q[0]];s[q[0]]=0;hist=[]
            elif a in (160,144,128):
                assert c==0 and hmr
                phase^=s[q[0]]&s[q[1]] if a==160 else s[q[0]] if a==144 else MASK
            else:raise ValueError(a)
        assert s==goal+[0]*82 and phase==0
        assert (ccx,hmr,len(ops))==(row['ccx'],row['hmr'],row['instructions'])
        print(k,ccx,hmr,len(ops),'affine replacements',affine,'deficit windows',deficits)
        totals.update(ccx=ccx,hmr=hmr,ops=len(ops),affine=affine,deficits=deficits)
    assert totals['ccx']==3215 and totals['hmr']==1536 and totals['ops']==636241
    assert totals['affine']==0 and totals['deficits']==116
    print(dict(totals),'transitions',15*2*N,'phase address checks',totals['hmr']*2*N)

if __name__=='__main__':
    main(pathlib.Path(sys.argv[1]))
