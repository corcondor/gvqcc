"""Compare PR 700 with its immediate predecessor, separating measured and analytic ranks."""
import json,sys,os,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
os.environ['ANGLE_PARENT']=str(Path(sys.argv[1]).resolve())
sys.path.insert(0,str(root/'bank0'))
from inner import apply,bs,red,rank,add
def inspect(path):
 d=json.loads(path.read_text())
 groups=d['first_gates']
 W=[d[key][i]for i in groups for key in ['hu_199','hv_199']]
 U=d['U81_199'];P=[d[k+'_199']for k in ('p1','p2','p3')]
 z=[(n,rank(W+U[:n]))for n in range(14,len(U)+1)]
 assert all(apply(U[:n],a)&apply(U[:n],b)==U[n] for n,(a,b,_)in enumerate(d['U144_gates'],14))
 def lift(w):
    return sum(1<<a for i,row in enumerate(d['rows'])if w>>i&1 for a in row.values())
 high=U+P+W
 fixed=[lift(w) for w in d['fix14_199']]
 from inner import addresses
 x,y,z0=addresses[4:7]
 bare=fixed[:9]+[x,y,z0]
 y^=lift(P[1]);z0^=lift(P[2])
 low=[x,y,z0,x&y,x&z0,y&z0,x&y&z0]
 S=[lift(w)for w in high]+low
 needed=fixed+addresses[4:7]+[lift(P[0])]
 def adjust(a):
    return sum(1<<i for i in range(1219) if (a<<1)>>((x>>i&1)+2*(y>>i&1)+4*(z0>>i&1))&1)
 controls={}
 for i,(r,s,t)in enumerate(d['gates']):
    controls[i]=[lift(d['hu_199'][i])^adjust(r),lift(d['hv_199'][i])^adjust(s)]
 O=d['ord_full']
 assert sorted(O)==list(range(94))
 assert rank(S)==rank(S+[v for i in groups for v in controls[i]])
 # A tag can be omitted only if its coset is independent of every
 # pre-restoration control, including protected high and low coordinates.
 split=94-d['n_tail_keep']
 early=bare+[lift(v) for v in P]+low+[v for i in O[:split] for v in controls[i]]
 import itertools
 def feasible(n):
    return [choice for choice in itertools.combinations(range(5),n)
            if rank(early+[fixed[9+i] for i in choice])==rank(early)+n]
 gone=feasible(d['n_restore'])[0]
 # Construct the same complement as the emitter on the lifted 1219 points.
 # Find S intersect early using tagged elimination.
 R=bs(early)
 R={k:(v,0) for k,(v,_) in R.items()}
 shared=[]
 for i,u in enumerate(S):
    r,m=add(R,u,1<<i)
    if not r:shared.append(apply(S,m))
 tags=[fixed[9+i]for i in gone]
 L=shared[:];BL=bs(L+tags)
 for u in S:
    if add(BL,u)[0]:L.append(u)
 assert rank(L)+len(tags)==rank(S)
 facts=[]
 reduced=[]
 span=S[:]
 for k in range(33,57):
    suffix=needed+[v for i in O[k:]for v in controls[i]]
    r=rank(span);q=rank(suffix);both=rank(span+suffix)
    facts.append([k,r,q,both,r+q-both])
    reduced.append([k,rank(L),rank(L)+q-rank(L+suffix),len(tags)])
    L+=controls[O[k]]
    span+=controls[O[k]]
 return dict(high_fixed=rank(U+W),high_with_split=rank(high),dimU=len(U),C=rank(W),intersection=rank(W)+len(U)-rank(W+U),steps=z[:15]+z[-1:],n_restore=d['n_restore'],initial=rank(S)-d['n_restore'],omitted=gone,restoration_index=split,feasible_sets={n:feasible(n)for n in range(1,6)},unreduced_cuts=facts,reduced_cuts=reduced)
sources=[root/'bank0/angle_k_0.json',root/'parent/previous.json']
if len(sys.argv)>2:sources[1]=Path(sys.argv[2])
print(json.dumps({'PR700':inspect(sources[0]),'previous':inspect(sources[1])},indent=2))
