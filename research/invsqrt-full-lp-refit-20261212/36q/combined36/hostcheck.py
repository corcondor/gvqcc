"""For each keep hit (site k, keep value from HMR j, free at t2), look for a host wire r
idle on [j,t2] whose value is free-releasable at j (in span{1,w,ww} of others) and
restorable at t2 (affine in others -> CX only; else count products needed)."""
import sys, json, re
sys.path.insert(0,'/home/claude/comb/br/research/invsqrt36-hyperplane-carry-20261212')
import numpy as np, kickmix, sym
from itertools import combinations
_c=sym.check; sym.check=lambda ok,why: None if why=='unclosed condition' else _c(ok,why)
path=sys.argv[1]; hits=json.load(open(sys.argv[2]))
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
touch=[set(int(t[1:]) for t in re.findall(r'q\d+',r)) for r in rows]
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(515).integers(1,3133453,size=8192)]).astype(np.uint32)
sym.N=len(xs); sym.ALL=(1<<len(xs))-1; sym.ONE=sym.scalar(sym.ALL)
st=sym.State()
st.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for _ in range(14)]
want={}
for h in hits:
    j,t2=h['keep'],h['cut']
    idle=[r for r in range(36) if not any(r in touch[i] for i in range(j,t2+1))]
    want.setdefault(j,[]).append((h,idle,'rel')); want.setdefault(t2,[]).append((h,idle,'res'))
    h['idle']=idle; h['rel']={}; h['res']={}
def spans(q,r):
    act=[x for x,v in enumerate(q) if v and x!=r]
    L={}
    for c in [sym.ALL]+[q[x] for x in act]:
        v=c
        while v:
            b=v.bit_length()
            if b in L: v^=L[b]
            else: L[b]=v; break
    Q=dict(L)
    for a,b2 in combinations(act,2):
        v=q[a]&q[b2]
        while v:
            b=v.bit_length()
            if b in Q: v^=Q[b]
            else: Q[b]=v; break
    def ins(B,v):
        while v and v.bit_length() in B: v^=B[v.bit_length()]
        return v==0
    return ins(L,q[r]),ins(Q,q[r])
for i,row in enumerate(rows):
    if i in want:
        q=[x.get(frozenset(),0) for x in st.q]
        for h,idle,kind in want[i]:
            for r in idle:
                if not q[r]: h[kind][r]='zero'; continue
                aff,quad=spans(q,r)
                h[kind][r]='aff' if aff else ('quad' if quad else 'no')
    st.apply([row])
for h in hits:
    good=[(r,h['rel'][r],h['res'][r]) for r in h['idle'] if h['rel'][r]!='no']
    print(h['site'],'keep',h['keep'],'cut',h['cut'],'idle',len(h['idle']),'hosts',good)
