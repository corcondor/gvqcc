import sys,numpy as np,pickle; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
rng=np.random.default_rng(9); N=3133452
xs=np.unique(np.concatenate([np.arange(1,4097),rng.integers(1,N+1,12000)])).astype(np.uint32)
n=len(xs); a=(1<<n)-1; one={0:a}; B,gs,coins,paid=av.meta(ops); mul,add=av.mul,av.add
q=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
q=[{m:v for m,v in f.items() if v} for f in q]
monidx={0:0}
def flat(f):
    r=0
    for m,v in f.items():
        if m not in monidx: monidx[m]=len(monidx)
        r|=v<<(monidx[m]*n)
    return r
def inspan(vs,t):
    piv={}
    for v in vs:
        while v:
            lb=(v&-v).bit_length()
            if lb in piv: v^=piv[lb]
            else: piv[lb]=v; break
    while t:
        lb=(t&-t).bit_length()
        if lb in piv: t^=piv[lb]
        else: return False
    return True
for i,(v,w,mm,c) in enumerate(ops):
    v&=127; g={m:a for m in B.anf(gs[i])}
    if v==48:
        f=flat(mul(mul(mul(q[w[0]],q[w[1]]),q[w[2]]),g))
        live=[k for k in range(36) if q[k]]
        vs=[a]+[flat(q[k]) for k in live]+[flat(mul(q[k],q[l])) for x,k in enumerate(live) for l in live[x+1:]]
        r=inspan(vs,f)
        # also degree-2 test with coins multiplied by g (phase conditioned): include g*quadratics
        print(i,ops[i][0],w,'quadratic' if r else 'cubic',flush=True)
    if v==50:
        z=flat(mul(mul(add(q[w[1]],q[w[2]]),q[w[0]]),g))
        live=[k for k in range(36) if q[k]]
        print(i,'CSWAP',w,'affine' if inspan([a]+[flat(q[k]) for k in live],z) else '-',flush=True)
    if v in (0,16,32,48,19,1,64,65,66): pass
    elif v==80: q[w[0]]=mul(q[w[0]],add(one,g))
    elif v==17: q[w[0]]=add(q[w[0]],g)
    elif v==33: q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
    elif v==49: q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
    elif v in (34,50):
        u,t=w[-2:];z=mul(add(q[u],q[t]),g)
        if v==50:z=mul(z,q[w[0]])
        q[u]=add(q[u],z);q[t]=add(q[t],z)
