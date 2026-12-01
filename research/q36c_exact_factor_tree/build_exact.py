# SPDX-License-Identifier: Apache-2.0
"""Exact product-zero factor forest, no probabilistic predicate.
The full-tape audit must prove the affine base of every output line is zero.
"""
import sys,struct
from pathlib import Path
from fractions import Fraction
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_temporal_field_projection'))
from build import Tape,sha,PARENT,inds,xor,basis,express,independent,mv,inv,trans,cx,bi,push,POP,linear,par,verify_phase
BASE=691866
SITES=[
 (117278019,117282297,[5,15,30,44,48,67,98,103,121,123,131,146,156,162,163,190,210,255,261,276,307,328,379,837],[63,112,115,179,189,243],3),
 (123187327,123191580,[1,9,26,30,54,72,81,85,97,146,151,162,179,188,189,219,232,243,277,280,287,347,359,379],[44,78,131,163,168,328],2)]
def op(k,a=0,b=0,t=0,bit=0,g=0):return (k,a,b,t,bit,g)
def ccx(a,b,t):return op(49,a,b,t)
def phase_forest(L,R,work):
    # Forest of 16 triple products and 14 upper nodes. Each triple's
    # temporary pair is released coherently before the next group.
    # All 30 retained products are then retired in reverse dependency order.
    assert len(L)==len(R)==24 and len(work)==30
    assert len(set(L+R+work))==78
    rr=[];live=set();nodes=[];tops=[]
    free=sorted(work)
    def alloc():
        t=free.pop(0);assert t not in live;live.add(t);return t
    def release(t):
        assert t in live;live.remove(t);free.append(t);free.sort()
    for w in L+R:rr.append(op(17,w))
    roots=[]
    for W in [L,R]:
        group=[]
        for i in range(0,24,3):
            a,b,c=W[i:i+3];tmp=alloc();root=alloc()
            rr.extend([ccx(a,b,tmp),ccx(tmp,c,root),ccx(a,b,tmp)])
            release(tmp);group.append(root);nodes.append((root,[a,b,c]))
        roots.append(group)
    for group in roots:
        while len(group)>1:
            new=[]
            for i in range(0,len(group),2):
                if i+1==len(group):new.append(group[i]);continue
                a,b=group[i:i+2];t=alloc()
                rr.append(ccx(a,b,t));nodes.append((t,[a,b]));new.append(t)
            group=new
        tops.append(group[0])
    assert len(live)==30
    a,b=tops
    rr.extend([op(16,a),op(16,b),op(32,a,b)])
    for t,children in reversed(nodes):
        rr.append(op(80,t,bit=BASE))
        rr.append(op(160 if len(children)==2 else 176,*children,g=BASE))
        release(t)
    for w in reversed(L+R):rr.append(op(17,w))
    assert not live and len(free)==30
    assert sum((r[0]&127)==49 for r in rr)==62
    assert sum((r[0]&127)==80 for r in rr)==30
    assert sum((r[0]&127)==48 for r in rr)==16
    return rr
def verify_forest(rr,L,R,W):
    # Signed conjunction identities on arbitrary 48 input bits. HMR coins
    # are independent formal symbols. Exact polynomial XOR cancellation.
    q={w:frozenset({w+1}) for w in L+R};q.update({w:None for w in W})
    init=q.copy();pol=set();coin=0
    def prod(*v):
        if any(x is None for x in v):return None
        z=frozenset.union(frozenset(),*v)
        return None if any(-x in z for x in z) else z
    def add(x):
        if x is not None:pol.symmetric_difference_update({x})
    for k,a,b,t,bit,g in rr:
        base=k&127
        if base==17:
            assert len(q[a])==1
            q[a]=frozenset({-next(iter(q[a]))})
        elif base==49:
            assert q[t] is None;q[t]=prod(q[a],q[b])
        elif base==80:
            coin+=1;add(prod(q[a],frozenset({1000+coin})));q[a]=None
        elif base in (16,32,48):
            w=[a,b,t][:{16:1,32:2,48:3}[base]]
            terms=[q[x] for x in w]
            if k&128:terms.append(frozenset({1000+coin}))
            add(prod(*terms))
        else:raise ValueError(k)
    assert q==init
    A=frozenset(-w-1 for w in L);B=frozenset(-w-1 for w in R)
    assert pol=={A,B,A|B}
    return Fraction(70),30
def compile_site(tape,start,cut,W,C,g):
    end=cut+250
    old=tape.read(cut,end);oldcost,oldhmr=verify_phase(old,W,C)
    assert (oldcost,oldhmr)==(Fraction(59,2),31)
    rows=tape.read(start,cut)
    q=[1<<(w+1) for w in range(900)];prods=[]
    for k,a,b,t,bit,c in rows:
        assert k in (17,33,34,49)
        if k==17:q[a]^=1
        elif k==33:q[b]^=q[a]
        elif k==34:q[a],q[b]=q[b],q[a]
        else:
            assert q[a].bit_length()<=901 and q[b].bit_length()<=901
            prods.append((q[a],q[b]));q[t]^=1<<(901+len(prods)-1)
    assert len(prods)==99
    A=[x&((1<<901)-1) for x in q];bb=basis(A+[1]);assert len(bb)==901
    aa=[express(a,bb) for a,b in prods];ab=[express(b,bb) for a,b in prods]
    D=[sum(((q[w]>>(901+j))&1)<<i for i,w in enumerate(W)) for j in range(99)]
    assert all(q[w]>>901==0 for w in range(900) if w not in W)
    assert all(x>>900==0 and not any(x>>w&1 for w in W) for x in aa+ab)
    LF=independent(aa);RF=independent(ab);assert len(LF)==len(RF)==24
    a=[express(x,basis(LF)) for x in aa];b=[express(x,basis(RF)) for x in ab]
    T=[[xor(z for x,y,z in zip(a,b,D) if x>>i&1 and y>>j&1) for j in range(24)] for i in range(24)]
    def mul(x,y):return xor(T[i][j] for i in inds(x) for j in inds(y))
    AA=[T[i][0] for i in range(24)];BB=T[0];ia=inv(AA);ib=inv(BB)
    U=[[mul(ia[i],ib[j]) for j in range(24)] for i in range(24)]
    def m(x,y):return xor(U[i][j] for i in inds(x) for j in inds(y))
    e=T[0][0];N=2**24-1
    assert all(m(e,1<<i)==1<<i==m(1<<i,e) for i in range(24))
    assert all(U[i][j]==U[j][i] for i in range(24) for j in range(24))
    assert all(m(U[i][j],1<<k)==m(1<<i,U[j][k]) for i in range(24) for j in range(24) for k in range(24))
    def pow_(x,n):
        z=e
        while n:
            if n&1:z=m(z,x)
            x=m(x,x);n//=2
        return z
    # This primitive element has all 2^24-1 distinct nonzero powers.
    # Thus every nonzero is a unit; the residual vanishes iff either factor does.
    assert pow_(g,N)==e and all(pow_(g,N//p)!=e for p in [3,5,7,13,17,241])
    forms=[x&~xor(1<<w for w in C) for x in LF+RF]
    cols=trans(forms,900);B=[];pv=[];bb={}
    for w,c in enumerate(cols):
        if w in W or w in C:continue
        if express(c,bb) is None:pv.append(w);B.append(c);bb=basis(B)
        if len(B)==48:break
    assert len(pv)==48
    chart=linear(B,pv)
    for w,c in enumerate(cols):
        if w not in pv:
            for i in inds(c):chart.append(cx(w,pv[i]))
    L,R=pv[:24],pv[24:]
    phase=phase_forest(L,R,W+C);cost,nh=verify_forest(phase,L,R,W+C)
    # Remove product materialization; preserve the affine base and chart.
    # The original 24 HMRs on zero W are retained at original coin addresses.
    ids={}
    for k,a0,b0,t,bit,c in tape.read(end,end+24):
        assert k==80;ids[a0]=bit
    assert set(ids)==set(W) and len(set(ids.values()))==24
    corr=[]
    # Pull every measured output functional back through the original 99
    # rank-one terms. All parity masks are classical, so phase uses only CZ.
    for x,y,z in zip(a,b,D):
        if not z:continue
        u,pa=par(x,L);v,pb=par(y,R)
        corr.append(op(64,bit=BASE+1))
        for j in inds(z):corr.append(bi(BASE+1,ids[W[j]]))
        corr+=pa+pb+[op(160,u,v,g=BASE+1)]+pb[::-1]+pa[::-1]
    corr+=chart[::-1]
    region=[r for r in rows if r[0]!=49]+chart+phase
    print('FACTOR_PATCH',start,'old_conditional_Epaid',99+oldcost,'new_conditional_Epaid',cost,
          'local_HMR',oldhmr,'->',nh,'static_CCX',sum((r[0]&127)==49 for r in rows+old),'->',62,
          'field_certificate',576,13824,'observer_terms',len(D),flush=True)
    assert cost<99+oldcost and nh<oldhmr
    return [(start,end,region),(end+24,end+24,corr)],99+oldcost-cost
def main():
    src,dst,audit,mp=sys.argv[1:];assert sha(src)==PARENT
    t=Tape(src)
    safe={int(x.split()[1]) for x in open(audit) if x.startswith('FACTOR_SAFE ')}
    patches=[];saving=Fraction(0)
    for s in SITES:
        if s[0] not in safe:print('FACTOR_UNAPPROVED',s[0]);continue
        p,d=compile_site(t,*s);patches+=p;saving+=d
    if not patches:
        print('NO_CERTIFIED_FACTOR_SEAM')
        import shutil
        shutil.copyfile(src,dst)
        np.flatnonzero((t.ops&127)==80).astype('<u8').tofile(mp)
        return
    t.write(dst,patches)
    with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',BASE+2))
    orig=np.flatnonzero((t.ops&127)==80).astype('<u8');keys=[];cur=0;nextkey=1<<60
    for lo,hi,rr in sorted(patches):
        a=np.searchsorted(orig,lo);b=np.searchsorted(orig,hi)
        keys.extend(orig[cur:a].tolist())
        for r in rr:
            if (r[0]&127)==80:keys.append(nextkey);nextkey+=1
        cur=b
    keys.extend(orig[cur:].tolist())
    np.asarray(keys,dtype='<u8').tofile(mp)
    print('FACTOR_CANDIDATE',sha(dst),'HMR',len(orig),'->',len(keys),'conditional_saving_sum',saving,flush=True)
if __name__=='__main__':main()
