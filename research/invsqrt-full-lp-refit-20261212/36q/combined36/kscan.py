"""Keep-one scan (generalised region 2). For paid coin-independent site k with value h_k,
and cut t>k: is h_k in span{1,w,ww} + span{g, g*w} for some value g that sat on a wire
earlier and was erased by HMR at time j (j<t, t-j<=W)? Then keeping g (instead of
erasing at j) makes k's repair free at t. Report hits; width/erasure of g checked later."""
import sys, json
sys.path.insert(0,'/home/claude/comb/br/research/invsqrt36-hyperplane-carry-20261212')
import numpy as np, kickmix, sym
from itertools import combinations
_c=sym.check; sym.check=lambda ok,why: None if why=='unclosed condition' else _c(ok,why)
path,sensf,outf=sys.argv[1:4]; W=int(sys.argv[4]); STEP=int(sys.argv[5])
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
sens=json.load(open(sensf)); cand={d['index']:d for d in sens}
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(515).integers(1,3133453,size=8192)]).astype(np.uint32)
sym.N=len(xs); sym.ALL=(1<<len(xs))-1; sym.ONE=sym.scalar(sym.ALL)
st=sym.State()
st.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for _ in range(14)]
H={}; POOL={}; hits={}
for i,row in enumerate(rows):
    if row.startswith('HMR'):
        w=int(row.split()[1][1:]); qq=st.q[w]
        if all(not m for m in qq) and qq.get(frozenset(),0):
            v=qq.get(frozenset(),0)
            POOL[i]=v
            if i in cand: H[i]=v
    if i%STEP==0 and len(st.stack)==1:
        live=[k for k in H if k<i and i-k<=W]
        if live and all(all(not m for m in x) for x in st.q):
            q=[x.get(frozenset(),0) for x in st.q]; act=[j for j,v in enumerate(q) if v]
            B={}
            for c in [sym.ALL]+[q[j] for j in act]+[q[a]&q[b] for a,b in combinations(act,2)]:
                v=c
                while v:
                    b=v.bit_length()
                    if b in B: v^=B[b]
                    else: B[b]=v; break
            def red(v):
                while v and v.bit_length() in B: v^=B[v.bit_length()]
                return v
            RH={k:red(H[k]) for k in live}
            for j,g in POOL.items():
                if not(j<i and i-j<=W): continue
                C={}
                for c in [g]+[g&q[a] for a in act]:
                    v=red(c)
                    while v:
                        b=v.bit_length()
                        if b in C: v^=C[b]; v=red(v)
                        else: C[b]=v; break
                for k,v in RH.items():
                    if k==j: continue
                    while v and v.bit_length() in C: v^=C[v.bit_length()]; v=red(v)
                    if v==0 and (k,j) not in hits:
                        hits[(k,j)]=i; print('hit site',k,'save',cand[k]['save'],'keep g from HMR',j,rows[j],'at cut',i,flush=True)
    st.apply([row])
    if i%2000==0: print('at',i,file=sys.stderr,flush=True)
json.dump([dict(site=k,keep=j,cut=c) for (k,j),c in hits.items()],open(outf,'w'),indent=0)
