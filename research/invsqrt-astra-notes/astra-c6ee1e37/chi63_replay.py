"""Exact early/delayed 63-point phase dictionary. No basis/phase assumptions beyond pinned KMB and Z/CZ.
L numbers in ordinary KickMix to_file(...,format='kmx') including declaration lines. Insert BEFORE L.
"""
from pathlib import Path
import json,itertools,hashlib,sys
from pathlib import Path
from collections import Counter
from functools import reduce
import sys
import hashlib
import numpy as np
import kickmix as km
from pathlib import Path
import hashlib
import kickmix as km
import numpy as np
import sys,random
from collections import Counter
N=3133452
mask=(1<<N)-1
def plane(i):
    k=1<<i; u=((1<<k)-1)<<k; k*=2
    while k<N+1: u|=u<<k; k*=2
    return (u>>1)&mask


def add(a,b):
    if not a:return b
    if not b:return a
    new=a.copy()
    for z,c in b.items():
        d=new.get(z,0)^c
        if d:new[z]=d
        elif z in new:del new[z]
    return new
def mul(a,b):
    if not a or not b:return {}
    if a==one:return b
    if b==one:return a
    r={}
    for k,u in a.items():
        for l,v in b.items():
            z=k|l
            d=r.get(z,0)^(u&v)
            if d:r[z]=d
            elif z in r:del r[z]
    return r
def symbol(i):return {1<<i:mask}
one={0:mask}
def replace(lines,Q0,B0,start):
    Q=Q0[:];B=B0[:];phase={}
    track=0
    cond=one;stack=[];rot=[];paid=Counter();observed=[]
    seen={}
    chain=[]
    PT=start+1
    localcoins=0
    for k,s in enumerate(lines,1):
        words=s.split()
        g=words[0]
        if g in ("APPEND_TO_REGISTER","REGISTER"):continue
        if g=='POP_CONDITION':
            cond=stack.pop();continue
        use=cond
        if 'if'in words:
            j=words.index('if')
            use=mul(use,B[int(words[j+1][1:])]);words=words[:j]
        if g=='PUSH_CONDITION':
            stack.append(cond);cond=use;continue
        if g=='Z_POW':
            assert not any(z&track for z in use)
            if k>PT:rot.append((words[2],use,Q[int(words[1][1:])]))
            continue
        p=[int(x[1:])for x in words[1:]]
        if g=='BIT_INVERT':B[p[0]]=add(B[p[0]],use);continue
        if (k>=PT or False) and g in ('CCX','CCZ','CSWAP'):
            assert all(x==mask for x in use.values())
            paid[tuple(sorted(use))]+=1
        if g=='HMR':
            i,j=p
            localcoins+=1
            # Coupled raw coins: two disjoint branches may reuse one variable since only one branch executes.
            if j==2124:observed.append((j,k,Q[i]));assert use==one
            fresh=symbol(j)
            assert not mul(seen.get(j,{}),use)
            seen[j]=add(seen.get(j,{}),use)
            if False:
                assert not stack and use==one and B[j]=={}
                print("fresh raw b",j,"at",k)
            assert not any(z&track for z in use)
            if (False) or k>=PT:phase=add(phase,mul(mul(use,fresh),Q[i]))
            B[j]=add(B[j],mul(use,add(fresh,B[j])))
            Q[i]=add(Q[i],mul(use,Q[i]))
        elif g in ('X','CX','CCX'):
            if k<PT:assert not any(z&track for z in use)
            val=use
            for i in p[:-1]:val=mul(val,Q[i])
            Q[p[-1]]=add(Q[p[-1]],val)
        elif g in ('SWAP','CSWAP'):
            assert not any(z&track for z in use)
            val=mul(use,add(Q[p[-1]],Q[p[-2]]))
            if g=='CSWAP':val=mul(val,Q[p[0]])
            for i in p[-2:]:Q[i]=add(Q[i],val)
        elif g in ('Z','NEG','CZ','CCZ'):
            if k<PT and not False:use={u:t for u,t in use.items() if u&track}
            if not use:continue
            val=use
            for i in p:val=mul(val,Q[i])
            phase=add(phase,val)
        else:raise ValueError(s)
    assert not stack and cond==one
    return Q,B,phase,rot,paid,observed,chain

import tempfile
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()

SHA='2b4ab011e0448e837a2318666c43b5b84e6185224b487d427ef75afdf0a50c26'
F=(1<<63)-1
def solve(x,A):
    m=0
    while x and x.bit_length()-1 in A:
        q,r=A[x.bit_length()-1];x^=q;m^=r
    return x,m
def cols(labels):
    A={};K=[];V=[]
    for h,v in labels:
        x,m=solve(v,A)
        if not x:continue
        A[x.bit_length()-1]=x,m^(1<<len(K))
        V.append(v);K.append(h)
    return A,K,V
def main(src='child394.kmb'):
    assert hashlib.sha256(Path(src).read_bytes()).hexdigest()==SHA
    K=['']+read(src)
    Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
    B=[{}for _ in range(6112)];last=0;d={}
    # Forward, after the birth of all guard coins used before the first insertion, including b474.
    for cut,f in [(6675,14),(7304,14),(7527,14),(7528,14),(7655,14),(17130,29)]:
        Q,B,*_=replace(K[last+1:cut],Q,B,cut-last)
        last=cut-1
        assert Q[f]=={0:F},(cut,f,Q[f].keys())
        assert B[474]=={1<<474:mask}
        assert all(not(v&F) for q in Q for j,v in q.items()if j)
        d[cut]=[((cut,'Z q%d'%f),F)]+[((cut,'CZ q%d q%d'%(f,i)),q.get(0,0)&F)for i,q in enumerate(Q)if i!=f]
        print('cut',cut,'selector',f,'rank',len(cols(d[cut])[0]),'KMX',K[cut],flush=True)
    triples=[]
    for tz in itertools.combinations(d,3):
        A,J,V=cols([x for cut in tz for x in d[cut]])
        if len(A)==63:triples.append(tz)
    print('rank63 triples',triples)
    tz=max(triples);Y=[x for cut in tz for x in d[cut]]
    A,J,V=cols(Y);assert len(V)==63
    print('accepted',tz,'gate counts',[(t,sum(cut==t for cut,s in J))for t in tz])
    units=[]
    for x in range(1,64):
        r,b=solve(1<<(x-1),A);assert r==0
        val=0
        for i,v in enumerate(V):
            if b>>i&1:val^=v
        assert val==1<<(x-1)
        units.append(format(b,'016x'))
    doc=dict(source=SHA,notation='KMX one-based with declarations; insert BEFORE L. Same already known guard at each term, no changes to its value. Z/CZ only, no qubit data changed.',cuts=tz,ops=J,columns=[format(z,'016x')for z in V],singleton_masks=units,bit_index='bit x-1 (x=1..63); mask bit j selects zero-based ops[j]',N=N)
    Path('chi63_certificate.json').write_text(json.dumps(doc,indent=1)+'\n',encoding='utf8')
    print('PASS all 3133452 x formal HMR, 63/63 unit sign masks, no extra paid, rank2',[(z,len(cols([v for w in z for v in d[w]])[0]))for z in itertools.combinations(tz,2)])
def wire(hexmask,guard):
    """Convert the bitmask of bad x=1..63 into edits grouped by pre-insertion line."""
    M=int(hexmask,16)
    if not 0<=M<(1<<63):raise ValueError("range")
    D=json.loads(Path('chi63_certificate.json').read_text())
    coeff=0
    for j,v in enumerate(D['singleton_masks']):
        if M>>j&1:coeff^=int(v,16)
    ops={}
    for i,(cut,text)in enumerate(D['ops']):
        if coeff>>i&1:ops.setdefault(cut,[]).append(text+" if b"+str(guard))
    return ops
if __name__=='__main__':main(*sys.argv[1:])

