"""Phase-leaf contraction: affine pivot extraction into borrowed data, no fourth DFS line.
Derived from PR448. A 12th low monomial is retained in the freed clean line.
Classical pivot selection uses public ANF coefficients only, not quantum values.
"""
from root_qrom import Writer, ebit
from transport_leaf import B as BASE
STRIDE=512
EXTRA=24*STRIDE+256
USE=BASE+24*STRIDE

def make_pivot(n):
    assert n>=15
    c=Writer();prep=Writer();r=list(range(12));a=list(range(12,24));p=840
    A={1<<i:r[i] for i in range(4)};clean=[]
    for m in sorted(range(1,16),key=lambda x:(x.bit_count(),x)):
        if m.bit_count()==1:continue
        l=m&-m;u,v=A[m^l],A[l];c.ccx(u,v,p);A[m]=p;clean.append((p,u,v));p+=1
    held=3;hp=p;p+=1;c.ccx(r[4],r[5],hp);clean.append((hp,r[4],r[5]))
    d=iter(range(24,840));bm={m:next(d) for m in range(1,16) if m.bit_count()>1 and m!=held}
    cross={(u,v):next(d) for v in range(1,16) for u in range(1,16)}
    plain=dict(A);plain.update({(1<<i)<<4:r[4+i] for i in range(4)});plain[held<<4]=hp
    dirty={m<<4:q for m,q in bm.items()};dirty.update({u|(v<<4):q for (u,v),q in cross.items()})
    assert len(plain)+len(dirty)==255 and p==852
    scratch=list(range(p,p+3));assert scratch[-1]<840+n
    # OR all public coefficients for each low monomial.  These flags are
    # only used to guard dirty dictionary writes; all quantum input remains arbitrary.
    for m in dirty:
        prep.clear(USE+m)
        for h in range(16):
            for j in range(12):prep.g(193,m=USE+m,c=ebit((h<<8)|m,j))
    plans={}
    for after in [False,True]:
        for j in range(12):
            terms=list(dirty.items())+(list(plain.items()) if after else [])
            off=15<<8;cs=[ebit(off|m,j) for m,_ in terms];qs=[q for _,q in terms]
            st=BASE+(12*int(after)+j)*STRIDE;seen=st
            prep.clear(seen);prep.xor_classical(cs[0],seen)
            for i in range(1,len(qs)):
                flag=st+i;effective=st+255+i
                prep.clear(flag);prep.g(129,c=cs[i]);prep.g(193,m=flag,c=0x80000000|seen);prep.g(65,m=seen);prep.g(1)
                prep.clear(effective);prep.xor_classical(cs[i],effective);prep.xor_classical(flag,effective)
            plans[after,j]=(st,qs)
    def leaf(f,g,j,after):
        st,qs=plans[after,j];seen=st;off=15<<8
        for i in range(1,len(qs)):c.g(162,qs[0],qs[i],c=st+i)
        for i in range(1,len(qs)):c.cx(qs[i],qs[0],st+255+i)
        c.g(176,f,g,qs[0],c=seen)
        if after:c.cz(f,g,ebit(off,j))
        for i in reversed(range(1,len(qs))):c.cx(qs[i],qs[0],st+255+i)
        for i in reversed(range(1,len(qs))):c.g(162,qs[0],qs[i],c=st+i)
    def echo(after):
        def visit(h,j,f,first,depth):
            off=h<<8
            for m,w in dirty.items():c.cz(f,w,ebit(off|m,j))
            if after:
                c.g(144,f,c=ebit(off,j))
                for m,w in plain.items():c.cz(f,w,ebit(off|m,j))
            for i in range(first,4):
                if depth==3:
                    assert h|(1<<i)==15;leaf(f,r[8+i],j,after);continue
                t=scratch[depth];c.ccx(f,r[8+i],t)
                visit(h|(1<<i),j,t,i+1,depth+1);c.debt(t,f,r[8+i])
        for j in range(12):visit(0,j,a[j],0,0)
    def toggle():
        def visit(m,f,first,depth):
            if m in bm:c.cx(f,bm[m],USE+(m<<4))
            for u,w in A.items():c.ccx(w,f,cross[u,m],USE+(u|(m<<4)))
            for i in range(first,4):
                mm=m|(1<<i)
                if mm==held:visit(mm,hp,i+1,depth);continue
                t=scratch[depth];c.ccx(f,r[4+i],t)
                visit(mm,t,i+1,depth+1);c.debt(t,f,r[4+i])
        for i in range(4):visit(1<<i,r[4+i],i+1,0)
    echo(False);toggle();echo(True);toggle()
    for t,u,v in reversed(clean):c.debt(t,u,v)
    return c,dict(k=8,base=12,clean_cross=0,dirty_cross=len(dirty),streamed=True,pivot=True,adaptive=True),prep
