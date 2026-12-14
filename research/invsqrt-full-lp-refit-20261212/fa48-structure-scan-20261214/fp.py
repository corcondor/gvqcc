# sample-based: for each coin-free CCX i, find earlier CCX j (and pairs j,k) with p_i = p_j (+p_k) + affine(current wires).
import sys,numpy as np,pickle; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
rng=np.random.default_rng(5); N=3133452
xs=np.unique(np.concatenate([np.arange(1,4097),rng.integers(1,N+1,16000)])).astype(np.uint32)
n=len(xs); a=(1<<n)-1; one={0:a}; B,gs,coins,paid=av.meta(ops); mul,add=av.mul,av.add
q=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
q=[{m:v for m,v in f.items() if v} for f in q]
prods=[]  # (i, p)
zero=[]   # per op: frozenset of zero wires (on sample, all keys)
res=[]
for i,(v,w,mm,c) in enumerate(ops):
    v&=127; g={m:a for m in B.anf(gs[i])}
    zero.append(frozenset(k for k in range(36) if not q[k]))
    if v==49 and set(q[w[0]])<={0} and set(q[w[1]])<={0} and set(g)=={0}:
        p=q[w[0]].get(0,0)&q[w[1]].get(0,0)
        # RREF of current coin-free wires + ONE
        piv={}
        for k in range(36):
            if set(q[k])<={0} and q[k].get(0,0):
                vv=q[k][0]
                for pb,bv in piv.items():
                    if vv>>pb&1: vv^=bv
                if vv:
                    pb=(vv&-vv).bit_length()-1
                    for pb2 in list(piv):
                        if piv[pb2]>>pb&1: piv[pb2]^=vv
                    piv[pb]=vv
        vv=a
        for pb,bv in piv.items():
            if vv>>pb&1: vv^=bv
        if vv:
            pb=(vv&-vv).bit_length()-1
            for pb2 in list(piv):
                if piv[pb2]>>pb&1: piv[pb2]^=vv
            piv[pb]=vv
        def R(x):
            for pb,bv in piv.items():
                if x>>pb&1: x^=bv
            return x
        ri=R(p)
        if ri==0: res.append((i,'AVAIL',None))
        else:
            d={}
            for (j,pj) in prods:
                rj=R(pj)
                if rj==ri: res.append((i,'ONE',j))
                if (rj^ri) in d: res.append((i,'TWO',(d[rj^ri],j)))
                d.setdefault(rj,j)
        prods.append((i,p))
    if v in (0,16,32,48,19,1,64,65,66): pass
    elif v==80: q[w[0]]=mul(q[w[0]],add(one,g))
    elif v==17: q[w[0]]=add(q[w[0]],g)
    elif v==33: q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
    elif v==49: q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
    elif v in (34,50):
        u,t=w[-2:];z=mul(add(q[u],q[t]),g)
        if v==50:z=mul(z,q[w[0]])
        q[u]=add(q[u],z);q[t]=add(q[t],z)
pickle.dump((res,zero),open('fp.pkl','wb'))
from collections import Counter
print(Counter(r[1] for r in res)); print(len(set(r[0] for r in res)),'distinct CCX')
for r in res[:60]: print(r)
