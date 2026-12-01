"""Unequal low ANF split + public coefficient liveness guards. Derived from PR448.
The full packed-factor phase ABI is unchanged; external history is exactly 50 bits.
This is a donor generator, not a raw syndrome decoder.
"""
from itertools import product
from root_qrom import Writer, ebit

def parents(mask):
    low=mask&-mask
    return mask^low,low

def cache_order(v):
    return sorted((i for i in range(1,1<<v) if i.bit_count()>=2),key=lambda x:(x.bit_count(),x))

def depthB(v,held):
    def walk(m,i,d):
        return max([d]+[walk(m|(1<<j),j+1,d+(m|(1<<j) not in held)) for j in range(i,v)])
    return max(walk(1<<i,i+1,0) for i in range(v))

def plan(n):
    candidates=[]
    for u in (2,3,4):
        v=8-u; A=(1<<u)-1-u
        for c in range((1<<v)-v):
            held=set(cache_order(v)[:c]); scratch=max(4,depthB(v,held))
            if A+c+scratch>n: continue
            maxcross=((1<<u)-1)*(v+c)
            extra=min(n-(A+c+scratch),maxcross)
            cost=494-(A+c+extra)+360
            candidates.append((cost,-extra,-c,u,v,scratch,held,extra))
    assert candidates, n
    cost,_,__,u,v,scratch,held,extra=min(candidates,key=lambda t:t[:6])
    return u,v,scratch,held,extra,cost

def guard_layout(c,dirty,plain,base):
    low={m:base+m for m in range(1,256)}
    allg={(h,j):base+256+12*h+j for h in range(16) for j in range(12)}
    dirt={(h,j):base+448+12*h+j for h in range(16) for j in range(12)}
    def orinto(src,dst): c.g(193,m=dst,c=src)
    for m,d in low.items():
        c.clear(d)
        for h,j in product(range(16),range(12)):orinto(ebit((h<<8)|m,j),d)
    for hs,terms in ((allg,range(256)),(dirt,sorted(dirty))):
        for (h,j),d in hs.items():
            c.clear(d)
            for m in terms: orinto(ebit((h<<8)|m,j),d)
        for h in sorted(range(1,16),key=int.bit_count,reverse=True):
            p=h^(1<<(h.bit_length()-1))
            for j in range(12):orinto(hs[h,j],hs[p,j])
    return low,allg,dirt

def make_joint(n,guardbase=None):
    u,v,dep,held,extra,cost=plan(n)
    c=Writer();r=list(range(12));amp=list(range(12,24));p=840
    A={1<<i:r[i] for i in range(u)};clean=[]
    for m in cache_order(u):
        x,y=parents(m);A[m]=p;c.ccx(A[x],A[y],p);clean.append((p,A[x],A[y]));p+=1
    B={1<<i:r[u+i] for i in range(v)}
    for m in cache_order(v):
        if m not in held:continue
        x,y=parents(m);assert x in B and y in B
        B[m]=p;c.ccx(B[x],B[y],p);clean.append((p,B[x],B[y]));p+=1
    keep={}
    for a,b in product(sorted(A),sorted(B)):
        if len(keep)==extra:break
        keep[a,b]=p;c.ccx(A[a],B[b],p);clean.append((p,A[a],B[b]));p+=1
    assert len(keep)==extra
    d=iter(range(24,840));bm={m:next(d) for m in range(1,1<<v) if m.bit_count()>1 and m not in B}
    cross={(a,b):next(d) for b in range(1,1<<v) for a in sorted(A) if (a,b) not in keep}
    plain=dict(A);plain.update({m<<u:q for m,q in B.items()});plain.update({a|(b<<u):q for (a,b),q in keep.items()})
    dirty={m<<u:q for m,q in bm.items()};dirty.update({a|(b<<u):q for (a,b),q in cross.items()})
    assert len(plain)+len(dirty)==255 and set(plain).isdisjoint(dirty)
    scratch=list(range(p,p+dep));assert p+dep<=840+n
    low={} if guardbase is None else {m:guardbase+m for m in range(1,256)}
    allg={} if guardbase is None else {(h,j):guardbase+256+12*h+j for h in range(16) for j in range(12)}
    dirt={} if guardbase is None else {(h,j):guardbase+448+12*h+j for h in range(16) for j in range(12)}
    def echo(after):
        gs=allg if after else dirt
        def visit(h,j,f,first,depth):
            off=h<<8
            for m,w in dirty.items():c.cz(f,w,ebit(off|m,j))
            if after:
                c.g(144,f,c=ebit(off,j))
                for m,w in plain.items():c.cz(f,w,ebit(off|m,j))
            for i in range(first,4):
                hh=h|(1<<i);t=scratch[depth];g=gs.get((hh,j))
                c.ccx(f,r[8+i],t,c=g)
                visit(hh,j,t,i+1,depth+1);c.debt(t,f,r[8+i],g)
        for j in range(12):visit(0,j,amp[j],0,0)
    def toggle():
        def visit(m,f,first,depth):
            if m in bm:c.cx(f,bm[m])
            for a,w in A.items():
                if (a,m) in cross:c.ccx(w,f,cross[a,m],c=low.get(a|(m<<u)))
            for i in range(first,v):
                mm=m|(1<<i)
                if mm in B:visit(mm,B[mm],i+1,depth);continue
                t=scratch[depth];c.ccx(f,r[u+i],t)
                visit(mm,t,i+1,depth+1);c.debt(t,f,r[u+i])
        for i in range(v):visit(1<<i,r[u+i],i+1,0)
    echo(False);toggle();echo(True);toggle()
    for t,a,b in reversed(clean):c.debt(t,a,b)
    paid=c.stats[49]+c.stats[177]+c.stats[48]+c.stats[176]
    assert paid==cost,(n,paid,cost)
    return c,dict(k=8,u=u,v=v,held=sorted(held),clean_cross=extra,clean_low=len(clean),dirty_cross=len(dirty),scratch=dep,paid=paid),dirty,plain
