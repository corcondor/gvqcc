"""Exact #508 converter cancellation; fixed profile only, not official DQI.
Requires the original #508 reproduction tree and the missing Frobenius/donor
files from the Coset-Frobenius and #501 research archives. Preserve LICENSE/NOTICE.
Run from the #508 reproduction directory with PYTHONPATH=.:base:base/parent:qv2.
"""
from collections import Counter
import upper_parity as up
import joint_restricted as jr
mc=jr.rf.mc

def inverse(op):
    k,*a=op
    if k=='ix':return ('sx',*a)
    if k=='sx':return ('ix',*a)
    if k=='frob':return ('frob',a[0],(-a[1])%12)
    return op

def footprint(op):
    k,*a=op
    if k in ('mx','recipmx'):return set(a[:2]),{a[2]}
    if k in ('ix','sx','xor'):return {a[0],a[1]},{a[1]}
    if k=='conv':return set(a[0])|set(a[1])|set(a[2]),set(a[2])
    if k in ('one','frob'):return {a[0]},{a[0]}
    if k=='sw':return set(a),set(a)
    raise ValueError(op)

def commute(a,b):
    ra,wa=footprint(a);rb,wb=footprint(b)
    return not (wa&(rb|wb) or wb&(ra|wa))

def optimize(ops):
    out=[];removed=[]
    for i,o in enumerate(ops):
        for j in range(len(out)-1,-1,-1):
            p,k=out[j]
            if inverse(o)==p:
                removed.append((k,i,p,o));out.pop(j);break
            if not commute(o,p):
                out.append((o,i));break
        else:out.append((o,i))
    return [o for o,i in out],removed

def conversion(m=17):return optimize(up.conversion(m))[0]

if __name__=='__main__':
    import random,packed_shared as ps
    for m in (1,2,3,5,8,17):
        ops=up.conversion(m);new,removed=optimize(ops)
        print('CANCEL',m,len(ops),len(new),dict(Counter(p[0] for _,_,p,_ in removed)),flush=True)
        if m==17:print('PAIRS',[(i,j,p) for i,j,p,o in removed],flush=True)
        rng=random.Random(20261201+m);n=2*m+1;checks=0
        for _ in range(64):
            P=[1]
            for x in rng.sample(range(1,4096),n):P=ps.mul(P,[x,1])
            if not mc.profile(P):continue
            x=P[:-1]+[rng.randrange(4096) for _ in range(n)]+[0]
            y=mc.ct.apply(x,ops);z=mc.ct.apply(x,new)
            assert y==z and mc.ct.apply(z,new,True)==x
            checks+=1
        print('word checks',checks,flush=True)
