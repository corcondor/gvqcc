"""Delayed free-repair scan. For every HMR whose coin guards paid gates,
test at each later clean cut whether the measured value h lies in
span{1, w_i, w_i w_j} (free) or span{.., w_i w_j w_k} (one-CCZ candidate)
of the wires live at that cut. Sample panel only; candidates need a full check.
"""
import sys, json, itertools
sys.path.insert(0,'/home/claude/comb/br/research/invsqrt36-hyperplane-carry-20261212')
import numpy as np, kickmix, sym
_c=sym.check
sym.check=lambda ok,why: None if why=='unclosed condition' else _c(ok,why)
from itertools import combinations
path=sys.argv[1]; K=int(sys.argv[2]) if len(sys.argv)>2 else 2500
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
sens=json.load(open(sys.argv[3]))
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(515).integers(1,3133453,size=16384)]).astype(np.uint32)
sym.N=len(xs); sym.ALL=(1<<len(xs))-1; sym.ONE=sym.scalar(sym.ALL)
st=sym.State()
st.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for _ in range(14)]
cand={d['index']:d for d in sens}
pending={}   # index -> (h, wire, best)
def basis(cols):
    B={}
    for c in cols:
        v=c
        while v:
            b=v.bit_length()
            if b in B: v^=B[b]
            else: B[b]=v; break
    return B
def inspan(B,v):
    while v:
        b=v.bit_length()
        if b not in B: return False
        v^=B[b]
    return True
out=[]
depth=0
for i,row in enumerate(rows):
    if i in cand:
        assert row.startswith('HMR'),row
        w=int(row.split()[1][1:])
        qq=st.q[w]
        if not all(not m for m in qq):
            pending[i]=dict(hs=[v for m,v in qq.items()],mons=[sorted(map(str,m)) for m in qq],wire=w,free=None,cubic=None,save=cand[i]['save'])
    # test pending at this cut (before applying row i), only if clean
    if pending and depth==0:
        clean=all(all(not m for m in x) for x in st.q)
        if clean:
            q=[x.get(frozenset(),0) for x in st.q]
            act=[j for j,v in enumerate(q) if v]
            cols=[sym.ALL]+[q[j] for j in act]+[q[a]&q[b] for a,b in combinations(act,2)]
            B=basis(cols)
            for k,p in list(pending.items()):
                if i<=k: continue
                if p['free'] is None and all(inspan(B,h) for h in p['hs']):
                    p['free']=i
                if p['free'] is None and p['cubic'] is None and (i-k)%25==0:
                    B3=dict(B)
                    for a,b,c in combinations(act,3):
                        v=q[a]&q[b]&q[c]
                        while v:
                            bb=v.bit_length()
                            if bb in B3: v^=B3[bb]
                            else: B3[bb]=v; break
                    if all(inspan(B3,h) for h in p['hs']): p['cubic']=i
                if p['free'] is not None or i-k>K:
                    out.append(dict(index=k,wire=p['wire'],save=p['save'],free=p['free'],cubic=p['cubic'],mons=p['mons'])); del pending[k]
    st.apply([row])
    depth=len(st.stack)-1
    if i%2000==0: print('at',i,len(pending),flush=True,file=sys.stderr)
for k,p in pending.items(): out.append(dict(index=k,wire=p['wire'],save=p['save'],free=p['free'],cubic=p['cubic'],mons=p['mons']))
json.dump(out,open(sys.argv[4],'w'),indent=0)
for o in sorted(out,key=lambda o:-o.get('save',0)):
    if o.get('free') is not None or o.get('cubic') is not None: print(o)
