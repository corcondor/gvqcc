"""Direct all-input/coin equivalence for W-pulse.  Sparse ANF in formal HMR coins, with coefficients as input bitsets."""
from pathlib import Path
from collections import Counter
from functools import reduce
import sys
import hashlib
import numpy as np
import kickmix as km
from replay import plane,mask,N,word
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
    F=-2
    TR=-1
    PT=start+1
    localcoins=0
    for k,s in enumerate(lines,1):
        if k in (F+1,TR):chain.append((Q[:],B[:]))
        if k==TR:
            assert not any(z for u in Q for z in u)
            q=[u.get(0,0)for u in Q]
            rows=word(q,[33,12,20,8,24,0])+((word(q,[3,4,19,2])^15)<<6)
            print("rows",len(np.unique(rows)),"special",np.count_nonzero(np.isin(rows,[704,968])))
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
def indices(n):
    r=[]
    while n:
        b=n&-n;r.append(b.bit_length()-1);n^=b
    return tuple(r)
def cost(hist):
    from fractions import Fraction
    args=sorted({i for cond in hist for term in cond for i in indices(term)})
    weights=Counter()
    for m in range(1<<len(args)):
        bits=sum(1<<k for i,k in enumerate(args)if m>>i&1)
        weights[sum(n*(sum((bits&t)==t for t in cond)%2)for cond,n in hist.items())]+=1
    return args,weights,Fraction(sum(n*t for t,n in weights.items()),sum(weights.values()))
def read(file):
    import tempfile
    with tempfile.TemporaryDirectory()as t:
        f=Path(t)/'direct.kmx';km.Circuit.from_file(str(file)).to_file(str(f),format='kmx')
        return f.read_text().splitlines()

from kq394Build import PARENT,sha
import json
def proof(p,n):
    h=sha(p); assert h==PARENT
    i=140
    L,D=12927,13806
    l=read(p);a=read(n);U=D+len(a)-len(l)
    assert l[:L]==a[:L] and l[D:]==a[U:]
    assert [t.split()[2:] for t in l[L:D]if t.startswith('Z_POW')]==[t.split()[2:] for t in a[L:U]if t.startswith('Z_POW')]
    Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
    B=[{}for _ in range(6112)]
    Q,B,*_=replace(l[:L],Q,B,L)
    q,b,f,r,v,_,_=replace(l[L:D],Q,B,0)
    q1,b1,f1,r1,v1,_,_=replace(a[L:U],Q,B,0)
    print('PARENT',h,'CANDIDATE',sha(n),flush=True)
    print('different data',[(i,sum(m.bit_count()for m in add(q[i],q1[i]).values()))for i in range(36)if q[i]!=q1[i]])
    diff=[i for i in range(6112)if b[i]!=b1[i]]
    print('different register bits',diff)
    print('old phase ANF',len(f),'new',len(f1),'nonzero phase differences',[(indices(k),m.bit_count())for k,m in add(f,f1).items()])
    print('deleted paid clock, distribution, expectation',cost(v-v1))
    print('inserted paid clock, distribution, expectation',cost(v1-v))
    assert q==q1 and f==f1 and r==r1
    assert cost(v-v1)[2]-cost(v1-v)[2]==0.0625
    for i in diff:assert not any(f'b{i}'in s.split()for s in l[D:])
    print('PASS all',N,'inputs x all formal raw HMR histories. Old - new expected paid',cost(v-v1)[2]-cost(v1-v)[2])
    info={'status':'PASS','parent':h,'candidate':sha(n),'inputs':N,'all_formal_hmr':True,'phase_difference':0,'quantum_data_difference':0,'dead_coins':diff,'paid_delta':-0.0625,'parent_scope':[L+1,D],'child_scope':[L+1,U]}
    Path(n).with_suffix('.symbolic.json').write_text(json.dumps(info))
if __name__=='__main__':proof(sys.argv[1],sys.argv[2])




















