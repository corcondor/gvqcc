import sys, json
sys.path.insert(0,'/home/claude/comb/br/research/invsqrt36-hyperplane-carry-20261212')
import numpy as np, kickmix, sym
from itertools import combinations
_c=sym.check; sym.check=lambda ok,why: None if why=='unclosed condition' else _c(ok,why)
path=sys.argv[1]; hits=json.load(open(sys.argv[2])); W=int(sys.argv[3])
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(515).integers(1,3133453,size=8192)]).astype(np.uint32)
sym.N=len(xs); sym.ALL=(1<<len(xs))-1; sym.ONE=sym.scalar(sym.ALL)
st=sym.State()
st.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for _ in range(14)]
zeros=[]; G={}; res={}
keepj={h['keep'] for h in hits}
for i,row in enumerate(rows):
    zeros.append(sum(1 for x in st.q if not x))
    if i in keepj:
        w=int(row.split()[1][1:]); G[i]=st.q[w].get(frozenset(),0)
    for h in hits:
        key=(h['site'],h['keep'])
        if key in res or i<h['cut'] or i>h['cut']+W or len(st.stack)!=1: continue
        if not all(all(not m for m in x) for x in st.q): continue
        if (i-h['cut'])%5: continue
        q=[x.get(frozenset(),0) for x in st.q]; act=[j for j,v in enumerate(q) if v]
        B={}
        for c in [sym.ALL]+[q[j] for j in act]+[q[a]&q[b] for a,b in combinations(act,2)]:
            v=c
            while v:
                b=v.bit_length()
                if b in B: v^=B[b]
                else: B[b]=v; break
        v=G[h['keep']]
        while v and v.bit_length() in B: v^=B[v.bit_length()]
        if v==0: res[key]=i
    st.apply([row])
for h in hits:
    key=(h['site'],h['keep']); t2=res.get(key)
    end=t2 if t2 else h['cut']
    mz=min(zeros[h['keep']+1:end+1])
    print(h['site'],'keep',h['keep'],'cut',h['cut'],'g free-erase at',t2,'min zero wires over keep span',mz)
