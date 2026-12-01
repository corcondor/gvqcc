"""Seven-mode exact local inverse lifetime. Inherited QV2 Apache-2.0 attribution."""
from retained_core import field_maps,linear,execute,make_plan
NORM=([(1,8,7),(2,16,5),(4,32,1),(3,24,2),(5,40,4),(6,48,3)],[41,52,14])
RECIP=([(1,2,2),(1,4,4),(2,4,1)],[7,4,6])
PAID=[28,27,25,22,21,20,19]
def complete(a,b,n):
    out=[a,b];span={0,a,b,a^b}
    for k in range(n):
        x=1<<k
        if x not in span:out.append(x);span|={y^x for y in span}
    assert len(out)==n;return out
def inverse(rows):
    n=len(rows);a=[v|(1<<(n+i)) for i,v in enumerate(rows)]
    for i in range(n):
        j=next(j for j in range(i,n) if a[j]>>i&1);a[i],a[j]=a[j],a[i]
        for j in range(n):
            if i!=j and a[j]>>i&1:a[j]^=a[i]
    return [v>>n for v in a]
def poly(b,src,dst,first,terms,masks=None):
    ts,lin=terms
    for j in range(first,3):
        for i,a in enumerate(src):
            if lin[j]>>i&1:
                if masks is None:b.cx(a,dst[j])
                else:
                    b.push_condition(masks[j][0]);b.z(a);b.pop_condition()
    for l,r,v in ts:
        targets=[j for j in range(first,3) if v>>j&1]
        if not targets:continue
        rows=complete(l,r,len(src));linear(b,src,rows)
        if masks is None:
            t=dst[targets[0]]
            for j in targets[1:]:b.cx(t,dst[j])
            b.ccx(src[0],src[1],t)
            for j in reversed(targets[1:]):b.cx(t,dst[j])
        else:
            for j in targets:
                b.push_condition(masks[j][0]);b.cz(src[0],src[1]);b.pop_condition()
        linear(b,src,inverse(rows))
def retire(b,km,src,dst,first,terms):
    masks={}
    for j in range(first,3):
        masks[j]=b.alloc_bits(1);b.hmr(km.array([dst[j]]),masks[j])
    poly(b,src,dst,first,terms,masks)
    for m in masks.values():b.free(m)
def choose(live_after_norm,cap=889):
    return min(6,cap-live_after_norm-12) if live_after_norm+12<=cap else -1
def open_cache(b,km,n,k):
    assert 0<=k<=6
    to,fr=field_maps(km);linear(b,n,to)
    iv=b.alloc_qubits(6);work=list(b.alloc_qubits(6));ka=min(k,3);kb=max(0,k-3)
    execute(b,km,make_plan('full'),list(n)+list(iv)+[None]+work)
    retire(b,km,work[:3],work[3:],kb,RECIP)
    retire(b,km,list(n),work[:3],ka,NORM)
    if k<6:b.free(km.array(work[k:]))
    linear(b,iv,fr)
    return iv,(k,work[:k],to,fr)
def close_cache(b,km,n,iv,ticket):
    k,keep,to,fr=ticket
    linear(b,iv,to)
    work=keep+list(b.alloc_qubits(6-k)) if k<6 else keep
    poly(b,list(n),work[:3],min(k,3),NORM)
    poly(b,work[:3],work[3:],max(0,k-3),RECIP)
    execute(b,km,make_plan('full',True),list(n)+list(iv)+[None]+work)
    b.free(iv);b.free(km.array(work));linear(b,n,fr)
