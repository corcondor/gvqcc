#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Exact upstream #466 replay adapter; retain inherited NOTICE and LICENSE.
import collections, inspect, sys, json
from pathlib import Path
from bisect import bisect_right
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'mizero_joint_phase_functional_rank'))
from reproduce import *
S='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
src=inspect.getsource(run).replace('def run(rows,xs,seed,nb):','def trace(rows,xs,seed,nb,hook):').replace('for raw,w,m,c,ang in rows:','for idx,(raw,w,m,c,ang) in enumerate(rows):').replace('if k in (48,49,50):paid+=g.bit_count()', 'hook(idx,(raw,w,m,c,ang),q,b,g,F)\n        if k in (48,49,50):paid+=g.bit_count()')
exec(src)
def red(v,B):
    while v:
        p=v.bit_length()-1
        if p not in B:return v
        v^=B[p]
    return 0
def addrank(v,B):
    v=red(v,B)
    if v:B[v.bit_length()-1]=v;return 1
    return 0
def rankbasis(vs):
    B={}
    for v in vs:addrank(v,B)
    return B
def screen(rows,nb,N,seed):
    rng=np.random.default_rng(seed)
    xs=np.concatenate([rng.integers(1,3133453,size=N//2,dtype=np.uint32),rng.integers(1,65537,size=N//4,dtype=np.uint32),rng.integers(1,1025,size=N//4,dtype=np.uint32)])
    F=(1<<len(xs))-1
    cuts=[i for i,z in enumerate(rows) if z[0]&127 in (80,19)]
    paid=[i for i,z in enumerate(rows) if z[0]&127 in (48,49,50)]
    starts=set(paid)|{i+1 for i in cuts if rows[i][0]&127==80}
    ends={i+1 for i in paid}|set(cuts)|{i+1 for i in cuts if rows[i][0]&127==80}
    snap={};stats=collections.Counter();fits=[];prods={}
    def hook(i,row,q,b,g,F):
        if i in starts or i in ends:snap[i]=tuple(q)
        if row[0]&127 in (48,49,50):
            w=row[1];k=row[0]&127
            prods[i]=g&(q[w[0]]&q[w[1]] if k!=50 else q[w[0]]&(q[w[1]]^q[w[2]]))
    trace(rows,xs,seed,nb,hook)
    seen=set()
    for l in sorted(starts):
        if l not in snap:continue
        B=rankbasis((F,*snap[l]));pi=bisect_right(paid,l-1)
        for j in paid[pi+1:pi+6]:
            if j-l>180:break
            rr=bisect_right(cuts,j);end=cuts[rr] if rr<len(cuts) else len(rows)
            for u in {j+1,end,end+1}:
                if u-l>180 or u not in snap or u<j+1 or (l,u) in seen:continue
                seen.add((l,u))
                if any(rows[k][0]&127==19 for k in cuts[bisect_right(cuts,l-1):bisect_right(cuts,u-1)]):continue
                block=paid[pi:bisect_right(paid,u-1)]
                if any(rows[k][0]&127==48 for k in block):continue
                BB=B.copy();gain=sum(addrank(v,BB) for v in snap[u]);stats['windows']+=1
                if gain>=len(block):continue
                stats['rank_deficit']+=1
                C=B.copy();selected=[]
                for k in block:
                    if all(red(v,C)==0 for v in snap[u]):break
                    if addrank(prods[k],C):selected.append(k)
                if len(selected)<len(block) and all(red(v,C)==0 for v in snap[u]):
                    stats['prefix_basis_fit']+=1
                    fits.append((l,u,tuple(selected)))
    return set(fits),dict(stats)
if __name__=='__main__':
    raw=fuse(reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True))))
    assert sha(raw)==S
    h,regs,rows=read(raw)
    p,s=screen(rows,h[3],4096,81031)
    q,t=screen(rows,h[3],8192,90137)
    report={'source':S,'first':s,'second':t,'common':len(p&q),'phase_proof':False,'official':False}
    print(json.dumps(report,indent=2))
    assert s=={'windows':33645,'rank_deficit':7173,'prefix_basis_fit':345}
    assert t=={'windows':33645,'rank_deficit':7158,'prefix_basis_fit':330}
    assert len(p&q)==330
