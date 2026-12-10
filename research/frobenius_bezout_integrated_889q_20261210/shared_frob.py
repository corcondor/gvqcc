"""889Q shared live inverse frame. Derived from #655/#672, not raw-S DQI."""
import json, collections, sys
from pathlib import Path
import solve, deferred, packed_return as pr
import forney as f
from trace_log import erase_inverse_trace

def frame(c,a,z,work,erase=False):
    assert len(a)==len(z)==12 and len(work)==21 and len(set(a+z+work))==45
    c.tmp=work[:3]; n64=work[3:9]; n8=work[9:12]; i8=work[12:15]; i64=work[15:21]
    D=[f.dot([1<<q for q in a],r) for r in f.rows_for([1<<i for i in range(12)],lambda a:f.C12[a],12)]
    A,B=D[:6],D[6:]
    l=f.rows_for(f.B64,lambda a:f.C64[f.mul(a,a)],6)
    r=f.rows_for(f.B64,lambda a:f.C64[f.mul(f.DEL,f.mul(a,a))],6)
    lin=[f.dot(A,u)^f.dot(B,v) for u,v in zip(l,r)]
    def repay(X,Y,terms,out,linear=None,coins=None):
        if coins is None:coins=[c.hmr(q) for q in out]
        if linear:
            for l,coin in zip(linear,coins):
                for u in f.bits(l):c.emit(144,u,k=coin)
        t1,t2,_=c.tmp
        for l,r,v in terms:
            if not v:continue
            L,R=f.dot(X,l),f.dot(Y,r)
            c.form(L,t1);c.form(R,t2)
            for j in f.bits(v):c.cz(t1,t2,coins[j])
            c.form(R,t2);c.form(L,t1)
    if not erase:
        c.product(A,B,f.T64,n64,lin)
    else:
        coins=[c.hmr(q) for q in z]
    U,V=[1<<q for q in n64[:3]],[1<<q for q in n64[3:]]
    l8=f.rows_for(f.B8,lambda a:f.C8[f.mul(a,a)],3)
    r8=f.rows_for(f.B8,lambda a:f.C8[f.mul(f.EPS,f.mul(a,a))],3)
    def small():
        clean8=c.product(U,V,f.T8,n8,[f.dot(U,u)^f.dot(V,v) for u,v in zip(l8,r8)])
        G=[1<<q for q in n8]
        linear=[f.dot(G,l) for l in f.rows_for(f.B8,lambda a:f.C8[f.powf(a,6)],3)]
        terms=[]
        for i in range(3):
            for j in range(i+1,3):
                u,v=f.B8[i],f.B8[j]
                terms.append((1<<i,1<<j,f.C8[f.powf(u^v,6)^f.powf(u,6)^f.powf(v,6)]))
        clean=c.product(G,G,terms,i8,linear)
        return clean8,clean,[1<<q for q in i8]
    J=[1<<q for q in i64]
    if not erase:
        c8,ci,I=small()
        c.product([u^v for u,v in zip(U,V)],I,f.T8,i64[:3])
        c.product(V,I,f.T8,i64[3:])
    for X,k in (([u^v for u,v in zip(A,B)],0),(B,6)):
        ts=[(l,r,f.xor(f.B12[k+i] for i in f.bits(v))) for l,r,v in f.T64]
        if erase:repay(X,J,ts,z,coins=coins)
        else:c.product(X,J,ts,z)
    if erase:
        jcoins=[c.hmr(q) for q in i64]
        erase_inverse_trace(c,n64,jcoins,i64,f)
    else:
        ci();c8()
    if erase:repay(A,B,f.T64,n64,lin)

def emit(ops,work):
    c=f.Circuit();c.q=889;c.c=0
    invwork=list(work[1])+list(work[2])[:9]
    # q855..860 and q867..872 remain live, all others are shared with scale.
    held=set(invwork[3:9]+invwork[15:21])
    temp=tuple(q for q in list(work[1])+list(work[2]) if q not in held)
    assert len(temp)==12 and max(temp)<889
    assert held.isdisjoint(temp) and set(work[3]).isdisjoint(held|set(temp))
    cache={};live={};pairs=collections.Counter()
    def plain(g):
        if g[0]==0:c.cx(g[1],g[2])
        elif g[0]==1:c.ccx(g[1],g[2],g[3])
        else:raise ValueError(g)
    def madd(a,b,t):
        buf=pr.Tape();buf.madd(a,b,t)
        for g in buf.ops:plain(g)
    def clear(s):
        for i in range(s,c.c):c.emit(64,m=i)
    phase_terms=[(i,j,k) for i in range(12) for j in range(12) for k in f.bits(f.mul(1<<i,1<<j))]
    for g in ops:
        if g[0]=='I':
            a,z=g[1:];key=tuple(z);erase=key in live
            if erase:assert live.pop(key)==tuple(a)
            else:assert not live;live[key]=tuple(a)
            if erase not in cache:
                x=f.Circuit();x.c=0;x.q=45
                frame(x,list(range(12)),list(range(12,24)),list(range(24,45)),erase)
                cache[erase]=(x.g,x.c)
            tape,ncoins=cache[erase];mp=list(a)+list(z)+invwork;off=c.c
            for t,u,v,w,m,k in tape:
                c.emit(t,mp[u] if u>=0 else -1,mp[v] if v>=0 else -1,mp[w] if w>=0 else -1,m+off if t&64 else 0,k+off if t&128 else 0)
            c.c+=ncoins;clear(off);pairs[str(erase)]+=1
        elif g[0]=='S':
            _,a,d,di=g
            if live:assert all(set(a).isdisjoint(s) and set(a).isdisjoint(t) for t,s in live.items()),g
            off=c.c;madd(a,d,temp)
            for u,v in zip(a,temp):c.emit(34,u,v)
            coins=[c.hmr(v) for v in temp]
            for i,j,k in phase_terms:c.cz(a[i],di[j],coins[k])
            clear(off)
        else:
            if live:
                target=g[-1]
                assert all(target not in s and target not in t for t,s in live.items()),g
            plain(g)
    assert not live
    print("inverse_pairs",dict(pairs),"macro_paid",{k:sum(g[0]==49 for g in v[0]) for k,v in cache.items()},flush=True)
    return c

def main():
    pr.check_rank42()
    solve.Fusion=deferred.Deferred
    tape,work=solve.construct(list(range(16,-1,-1)))
    assert tape.reciprocals==98 and tape.scales==354
    for name,ops in [('forward',iter(tape.ops)),('reverse',solve.reverse_ops(tape.ops))]:
        c=emit(ops,work)
        assert all(max(g[1:4])<889 for g in c.g)
        rec=solve.serialize(c,name+'.kmb')
        print(json.dumps(rec),flush=True);Path(name+'.json').write_text(json.dumps(rec,indent=2)+'\n')
        del c
    p=Path('integrated.cpp');s=p.read_text()
    s=s.replace('int Q=900,B','int Q=889,B').replace('h[1]==900','h[1]==889')
    s=s.replace('case 80:{','case 64:cl[g.m]=0;break;case 144:phase^=a&q[g.a];break;case 80:{')
    s=s.replace('for(int i=840;i<Q;i++)assert(!w.q[i]);','for(int i=840;i<Q;i++)if(i<876||i>=888)assert(!w.q[i]);')
    s=s.replace('W w(fixture,save);','W w(fixture,save);if(argc>=6)w.seed=stoull(argv[5]);')
    # Clear the scan's fresh HMR coins immediately after compensation.
    s=s.replace('w.add({160,838+i,i,-1,0,coin});','w.add({160,838+i,i,-1,0,coin});w.add({64,-1,-1,-1,coin});')
    s=s.replace('w.add({160,0,1,-1,0,49140});','w.add({160,0,1,-1,0,49140});w.add({64,-1,-1,-1,49140});')
    s=s.replace('assert(w.phase==fixture.expected);assert(w.paid==pf+pr+11ULL*M);','assert(w.phase==fixture.expected);assert(w.paid==pf+pr+11ULL*M);for(int i=49140;i<B;i++)assert(!w.cl[i]);')
    Path('integrated_shared.cpp').write_text(s)
if __name__=='__main__':main()
