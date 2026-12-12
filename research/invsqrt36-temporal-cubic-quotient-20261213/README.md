# InvSqrt36 temporal cubic quotient screen — negative result, not adopted

Original circuit builder: Syed Asad Ali. Apache-2.0; use the original full
NOTICE and LICENSE.txt carried in the input archive. No circuit binary is
redistributed here. This file records an executed search, not a new score.

Parent SHA-256: b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183
(InvSqrt36_paid.kmb). Historical parent: width 36, arbitrary rotations 33,
expected paid 1421.9375, expected T 5.5, official default-salt cost
59729.51768311712, notebook-salt cost 59729.50782. No new official runs.

## Search

For a guarded CCZ with coefficient P_i(x) and a live single-bit guard g_i,
seek a later unconditional cut c where
P_i = Q_i + q_a q_b L_i (Boolean arithmetic).
Q_i is any degree <=2 polynomial of measurement-independent live wires;
L_i is any affine linear form (constant and factors a,b are absorbed in Q_i).
If two guarded CCZs share a,b and both original guard bits are still live,
the two cubic terms can share one conditional CCZ with third factor
g_i L_i + g_j L_j. The quadratic corrections can be implemented by
conditional Z/CZ; reversible affine preparation of the third factor is needed.
For independent fair guards this would cost at most 0.75 expected paid
instead of 1, subject to full-domain proof and physical synthesis.
No original data-path gates are altered in this screen; it is not a complete
arithmetic resynthesis or a lower bound on unrestricted circuits.

The sample quadratic quotient is accelerated with a linear randomized
64-bit projection, preserving every exact sample relation. Any hash witness
must then be checked against the original sample bitsets; a sample witness
would still require all-domain and all-measurement verification. Only
actual physical first/second factors are enumerated (not all affine factors).
Every earlier live eligible guard is considered, not just adjacent rows.

## Executed result

- 982 distinct legal input samples, including low and logarithmic samples.
- 70 eligible single-guard coefficient targets across the full circuit.
- 288 distinct unconditional cuts in repeated arithmetic rows 9000–11400.
- First 150 cuts: 920746 cubic evaluations, 717847 factor/target membership tests.
- Remaining 138 cuts: 852470 cubic evaluations, 2659987 membership tests.
- Total: 1773216 cubic evaluations, 3377834 membership tests.
- Zero quadratic or shared-pair witnesses. No candidate circuit generated.
- No paid/cost reduction, new KMB, official verification, or Kaggle submission.
- A negative result on these sampled, restricted templates is not proof of
  global optimality. Measurement-dependent wires, arbitrary new arithmetic,
  affine common factors, and sums of free phases at different cuts are not
  covered.

## Reproduce

Use native_kmb.py, inv_guard.py, exact_native.py and the original NOTICE/LICENSE
from the existing owner-supplied GVQCC_InvSqrt36_dual_context_20261213.zip
archive. Requires Python and NumPy. Original parent is InvSqrt36_paid.kmb from
InvSqrt36_paid_research.zip. The following two scripts were executed.

capture.py:
```python
import exact_native as E
from native_kmb import NativeKMB
import numpy as np,sys,pickle,itertools,hashlib
from pathlib import Path
p=Path(sys.argv[1]);k=NativeKMB.read(p)
N=int(sys.argv[2]); rng=np.random.default_rng(120613);xs=np.unique(np.r_[np.arange(1,129),rng.integers(1,3133453,N-128),np.round(np.geomspace(1,3133452,128)).astype(int)]).astype(np.uint32);N=len(xs)
E.N=N;E.ALL=(1<<N)-1;E.ONE={0:E.ALL}; e=E.Engine(k);e.init=[{0:int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)];e.q=e.init[:]
B=e.B; bit=[0]*k.header[2];stk=[1];fresh=0; targets=[]; cuts=[]; prev=None
for i,o in enumerate(k.ops):
 c=o.raw&127;g=e.guards[i];w=o.wires
 if c==48 and g:
  z=e.phase(i); a=e.g(i)
  if len(a)==1 and len(z)==1 and next(iter(z))==next(iter(a)):
   targets.append((i,g,next(iter(z.values())),next(iter(a))))
 if e.dep[i]==0 and 9000<=i<=11400 and (c in [49,80] or (c==1 and o.condition is not None)):
  s=tuple(v.get(0,0) if len(v)==0 or list(v)==[0] else None for v in e.q)
  if s!=prev:
   prev=s; live={v:j for j,v in enumerate(bit) if v>=2};cuts.append((i,s,live))
 e.step(i)
 if c==1: continue
 if not g:continue
 if c==80:bit[o.measurement]=B.mux(g,B.node(fresh,0,1),bit[o.measurement]);fresh+=1
 elif c in (64,65):bit[o.measurement]=B.mux(g,c-64,bit[o.measurement])
 elif c==66:bit[o.measurement]=B.XOR(bit[o.measurement],g)
print('N',N,'targets',len(targets),'cuts',len(cuts),'fresh',fresh,flush=True)
print([(i,g,m.bit_count()) for i,g,m,_ in targets]); print('cut guard live',sum(any(g in l for _,g,_,_ in targets) for _,s,l in cuts))
pickle.dump((xs,targets,cuts),open('capture.pkl','wb'))
```

search.py:
```python
import itertools as it,pickle,random,time,json,numpy as np,sys
from collections import defaultdict
xs,targets,cuts=pickle.load(open(sys.argv[1],'rb'));N=len(xs);L=(N+7)//8;A=(1<<N)-1; rng=random.Random(831);tri=0;tested=0;pairtested=0;results=[];ranks=[];start=time.monotonic()
def insert(b,v,m):
 while v:
  p=v.bit_length()-1
  if p not in b:b[p]=(v,m);return
  w,n=b[p];v^=w;m^=n

def solve(b,v):
 m=0
 while v:
  p=v.bit_length()-1
  if p not in b:return None
  w,n=b[p];v^=w;m^=n
 return m
for cut,s,live in cuts[int(sys.argv[3]):int(sys.argv[4])]:
 ts=[(i,g,v,live[g]) for i,g,v,_ in targets if i<cut and g in live and v]
 if not ts:continue
 valid=[];seen={0,A,None}
 for j,v in enumerate(s):
  if v not in seen:seen.add(v);valid.append(j)
 b={};terms=[A]+[s[j] for j in valid]+[s[i]&s[j] for i,j in it.combinations(valid,2)]
 for n,v in enumerate(terms):insert(b,v,1<<n)
 h=[]
 for p in range(L*8):
  if p not in b:h.append(rng.getrandbits(64));continue
  v=b[p][0]^(1<<p);z=0
  while v:
   w=v&-v;z^=h[w.bit_length()-1];v^=w
  h.append(z)
 h=np.array(h,dtype=np.uint64).reshape(L,8);lut=np.zeros((L,256),dtype=np.uint64)
 for k in range(8):lut[:,1<<k:1<<(k+1)]=lut[:,:1<<k]^h[:,k,None]
 def sig(vs):
  arr=np.frombuffer(b''.join(v.to_bytes(L,'little') for v in vs),dtype=np.uint8).reshape(-1,L)
  return list(map(int,np.bitwise_xor.reduce(lut[np.arange(L),arr],axis=1)))
 tsg=sig([v for _,_,v,_ in ts]);nonzero=[]
 for t,z in zip(ts,tsg):
  if z:nonzero.append((t,z))
  else:
   m=solve(b,t[2])
   if m is not None:results.append(dict(cut=cut,kind='quadratic',targets=[t[0]],bits=[t[3]],valid=valid,Q=[m]))
 if not nonzero:continue
 triples=list(it.combinations(valid,3));sg=sig([s[i]&s[j]&s[k] for i,j,k in triples]);d=defaultdict(list)
 for (i,j,k),z in zip(triples,sg):
  if z:d[i,j].append((k,z));d[i,k].append((j,z));d[j,k].append((i,z))
 tri+=len(triples);ranks.append((cut,len(b),len(valid),len(ts)))
 for (a,c),vs in d.items():
  pb={}
  for j,z in vs:insert(pb,z,1<<j)
  found=[]
  for t,z in nonzero:
   tested+=1;m=solve(pb,z)
   if m is not None:
    v=t[2];u=m
    while u:
     w=u&-u;v^=s[a]&s[c]&s[w.bit_length()-1];u^=w
    qm=solve(b,v)
    if qm is not None:found.append((t,m,qm))
  if len(found)>=2:
   for (t,m,qm),(v,n,qn) in it.combinations(found,2):
    pairtested+=1;results.append(dict(cut=cut,kind='pair',targets=[t[0],v[0]],bits=[t[3],v[3]],valid=valid,factors=[a,c],L=[m,n],Q=[qm,qn]))
 if len(ranks)%25==0:print(len(ranks),cut,'hits',len(results),'checks',tested,'sec',round(time.monotonic()-start,1),flush=True)
json.dump(dict(N=N,cuts=len(cuts[int(sys.argv[3]):int(sys.argv[4])]),ranks=ranks,tri=tri,tests=tested,pair_witnesses=pairtested,results=results),open(sys.argv[2],'w'));print('done',len(results),pairtested,tri,tested,time.monotonic()-start,flush=True)
```

```sh
python capture.py InvSqrt36_paid.kmb 1000
python search.py capture.pkl result1.json 0 150
python search.py capture.pkl result2.json 150 288
```

Recorded terminal summaries:
```
done 0 0 920746 717847 15.647586948000026
done 0 0 852470 2659987 18.532203711999955
```
