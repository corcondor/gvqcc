"""Joint residual scan: at sampled clean cuts, reduce each recently measured paid
site's h modulo span{1,w,ww} of live wires; report linear dependencies among
residuals (sets of coins whose phases can share one repair)."""
import sys, json
sys.path.insert(0,'/home/claude/comb/br/research/invsqrt36-hyperplane-carry-20261212')
import numpy as np, kickmix, sym
from itertools import combinations
_c=sym.check; sym.check=lambda ok,why: None if why=='unclosed condition' else _c(ok,why)
path,sensf,outf=sys.argv[1:4]; W=int(sys.argv[4]); STEP=int(sys.argv[5])
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
sens=json.load(open(sensf)); cand={d['index']:d for d in sens}
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(515).integers(1,3133453,size=16384)]).astype(np.uint32)
sym.N=len(xs); sym.ALL=(1<<len(xs))-1; sym.ONE=sym.scalar(sym.ALL)
st=sym.State()
st.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for _ in range(14)]
H={}
KAP={}
found={}
CNT={}
for i,row in enumerate(rows):
    if i in cand:
        w=int(row.split()[1][1:]); qq=st.q[w]
        if all(not m for m in qq): H[i]=qq.get(frozenset(),0)
    if row.startswith('CCZ') and ' if ' not in row and len(st.stack)==1:
        a,b,c=[int(t[1:]) for t in row.split()[1:4]]
        if all(all(not m for m in st.q[t]) for t in (a,b,c)):
            KAP[i]=st.q[a].get(frozenset(),0)&st.q[b].get(frozenset(),0)&st.q[c].get(frozenset(),0)
    if i%STEP==0 and len(st.stack)==1:
        live=[k for k in H if k<i and i-k<=W]
        cl=all(all(not m for m in x) for x in st.q)
        if len(live)>=2: CNT[cl]=CNT.get(cl,0)+1
        if len(live)>=2 and cl:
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
            for k in live:
                for z,kap in KAP.items():
                    if abs(z-i)<=W and red(H[k]^kap)==0 and (k,z) not in found:
                        found[(k,z)]=i; print('ccz-merge at',i,'site',k,'ccz',z,cand[k]['save'],flush=True)
            R={}  # residual basis with tags
            for k in live:
                v=red(H[k]); tag=1<<live.index(k)
                if v==0: continue
                while v:
                    b=v.bit_length()
                    if b in R:
                        u,t=R[b]; v^=u; tag^=t
                        v=red(v)
                    else: R[b]=(v,tag); break
                if v==0:
                    S=tuple(sorted(live[j] for j in range(len(live)) if tag>>j&1))
                    if S not in found:
                        found[S]=i
                        print('dep at',i,S,[cand[s]['save'] for s in S],flush=True)
    st.apply([row])
    if i%2000==0: print('at',i,file=sys.stderr,flush=True)
json.dump({' '.join(map(str,k)):v for k,v in found.items()},open(outf,'w'),indent=0)
print(CNT,len(H),len(cand))
