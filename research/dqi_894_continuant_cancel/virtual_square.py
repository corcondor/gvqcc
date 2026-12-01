"""Virtualize word swaps, then fuse repeated scalar divisions/multiplications
via characteristic-two Frobenius. Exact #508 converter; fixed profile only."""
from collections import Counter
import cancel_continuant as ca
up=ca.up;mc=ca.mc

def virtual(ops,n):
    perm=list(range(n));out=[]
    for k,*a in ops:
        if k=='sw':x,y=a;perm[x],perm[y]=perm[y],perm[x];continue
        if k=='conv':out.append((k,*[tuple(perm[x] for x in q) for q in a[:3]],a[3]))
        elif k=='frob':out.append((k,perm[a[0]],a[1]))
        else:out.append((k,*[perm[x] for x in a]))
    inv=[perm.index(i) for i in range(n)]
    for i in range(n):
        j=inv.index(i)
        if i!=j:out.append(('sw',i,j));inv[i],inv[j]=inv[j],inv[i]
    assert inv==list(range(n));return out

def square_fuse(ops):
    out=[];matches=[]
    for i,o in enumerate(ops):
        for j in range(len(out)-1,-1,-1):
            p,k=out[j]
            if o==p and o[0] in ('ix','sx'):
                matches.append((k,i,o));out.pop(j);a,b=o[1:]
                out.extend([(('frob',a,1),i),(o,i),(('frob',a,11),i)]);break
            if not ca.commute(o,p):out.append((o,i));break
        else:out.append((o,i))
    return [o for o,i in out],matches

def conversion(m=17):
    src=up.conversion(m);v=virtual(src,4*m+3);v,pairs=ca.optimize(v)
    v,matches=square_fuse(v);return v

if __name__=='__main__':
    import random,packed_shared as ps
    for m in (1,2,3,5,8,17):
        ops=up.conversion(m);v=virtual(ops,4*m+3);n,pairs=ca.optimize(v);new,matches=square_fuse(n)
        print('FUSION',m,len(ops),len(v),len(n),len(new),'matches',matches,flush=True)
        rng=random.Random(20261211+m);d=2*m+1;checks=0
        for _ in range(128):
            P=[1]
            for x in rng.sample(range(1,4096),d):P=ps.mul(P,[x,1])
            if not mc.profile(P):continue
            x=P[:-1]+[rng.randrange(4096) for _ in range(d)]+[0]
            y=mc.ct.apply(x,ops);z=mc.ct.apply(x,new)
            assert y==z and mc.ct.apply(z,new,True)==x
            checks+=1
        print('word checks',checks,flush=True)
