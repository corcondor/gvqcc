# For each coin-free CCX: is product a*b (on all reachable inputs) an affine combo of the current 36 wire values? If so CCX -> CX copies.
import sys,numpy as np; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
N=3133452; xs=np.arange(1,N+1,dtype=np.uint32)
a=(1<<N)-1; one={0:a}; B,gs,coins,paid=av.meta(ops)
mul,add=av.mul,av.add
q=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
q=[{m:v for m,v in f.items() if v} for f in q]
def span_test(vecs,t):
    # gaussian elim keyed by lowest set bit; returns combo indices or None
    piv={}  # lowbit -> (vec, mask)
    for k,v in enumerate(vecs):
        m=1<<k
        while v:
            lb=(v&-v).bit_length()
            if lb in piv: pv,pm=piv[lb]; v^=pv; m^=pm
            else: piv[lb]=(v,m); break
    m=0
    while t:
        lb=(t&-t).bit_length()
        if lb in piv: pv,pm=piv[lb]; t^=pv; m^=pm
        else: return None
    return m
P={}
out=open('avail2.txt','w'); nfree=0;ncoin=0
for i,(v,w,mm,c) in enumerate(ops):
    v&=127; g={m:a for m in B.anf(gs[i])}
    if v==49:
        x0,x1=q[w[0]],q[w[1]]
        if set(x0)<= {0} and set(x1)<={0} and set(g)=={0}:
            p=x0.get(0,0)&x1.get(0,0)
            wl=[k for k in range(36) if set(q[k])<={0} and q[k].get(0,0)]
            T=dict(P)
            def red(v):
                while v:
                    lb=(v&-v).bit_length()
                    if lb in T: v^=T[lb]
                    else: return v
                return 0
            for vv in [q[k].get(0,0) for k in wl]+[a]:
                r=red(vv)
                if r: T[(r&-r).bit_length()]=r
            if red(p)==0:
                nfree+=1; print('INSPAN',i,w,flush=True); out.write(f'INSPAN {i} {w}\n'); out.flush()
            r=red2=None
            v=p
            while v:
                lb=(v&-v).bit_length()
                if lb in P: v^=P[lb]
                else: P[lb]=v; break
        else: ncoin+=1
    if v in (0,16,32,48,19,1,64,65,66): pass
    elif v==80: q[w[0]]=mul(q[w[0]],add(one,g))
    elif v==17: q[w[0]]=add(q[w[0]],g)
    elif v==33: q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
    elif v==49: q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
    elif v in (34,50):
        u,t=w[-2:];z=mul(add(q[u],q[t]),g)
        if v==50:z=mul(z,q[w[0]])
        q[u]=add(q[u],z);q[t]=add(q[t],z)
    if i%2000==0: print('at',i,flush=True)
print('done nfree',nfree,'coinCCX',ncoin,flush=True); out.write(f'done {nfree} {ncoin}\n')
