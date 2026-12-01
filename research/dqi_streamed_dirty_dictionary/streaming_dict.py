"""4+4 low ANF dictionary: hold one basis, stream the other into dirty storage.
Uses 15 clean lines (11+4), never measures dirty storage. Phase echo restores it.
"""
from root_qrom import Writer,ebit

def make_stream(n,k=8):
    assert n>=15 and k==8
    c=Writer();r=list(range(12));a=list(range(12,24));p=840
    A={1<<i:r[i] for i in range(4)};clean=[]
    for m in sorted(range(1,16),key=lambda x:(x.bit_count(),x)):
        if m.bit_count()==1:continue
        l=m&-m;u,v=A[m^l],A[l];c.ccx(u,v,p);A[m]=p;clean.append((p,u,v));p+=1
    assert p==851
    d=iter(range(24,840));bm={m:next(d) for m in range(1,16) if m.bit_count()>1}
    cross={(u,v):next(d) for v in range(1,16) for u in range(1,16)}
    plain=dict(A);plain.update({(1<<i)<<4:r[4+i] for i in range(4)})
    dirty={m<<4:q for m,q in bm.items()};dirty.update({u|(v<<4):q for (u,v),q in cross.items()})
    assert len(plain)+len(dirty)==255
    scratch=list(range(p,p+4));assert scratch[-1]<840+n
    def echo(after):
        def visit(h,j,f,first,depth):
            off=h<<8
            for m,w in dirty.items():c.cz(f,w,ebit(off|m,j))
            if after:
                c.g(144,f,c=ebit(off,j))
                for m,w in plain.items():c.cz(f,w,ebit(off|m,j))
            for i in range(first,4):
                t=scratch[depth];c.ccx(f,r[8+i],t)
                visit(h|(1<<i),j,t,i+1,depth+1);c.debt(t,f,r[8+i])
        for j in range(12):visit(0,j,a[j],0,0)
    def toggle():
        def visit(m,f,first,depth):
            if m in bm:c.cx(f,bm[m])
            for u,w in A.items():c.ccx(w,f,cross[u,m])
            for i in range(first,4):
                t=scratch[depth];c.ccx(f,r[4+i],t)
                visit(m|(1<<i),t,i+1,depth+1);c.debt(t,f,r[4+i])
        for i in range(4):visit(1<<i,r[4+i],i+1,0)
    echo(False);toggle();echo(True);toggle()
    for t,u,v in reversed(clean):c.debt(t,u,v)
    return c,dict(k=8,base=11,clean_cross=0,dirty_cross=len(dirty),streamed=True)
