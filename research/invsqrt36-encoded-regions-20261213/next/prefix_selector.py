"""Rank certificates for early36.kmb [633,719). Original circuit attribution in NOTICE.
A counted operation adds a selector-dependent rank-one update to binary data.
Linear data operations may mix incrementally within each allowed component.
Selector functions may be arbitrary. No data-dependent selector update, nonlinear
data-data products or measurements inside this model. A Hamming code is a
necessary condition only, never a circuit. Run python prefix_selector.py early36.kmb.
"""
from pathlib import Path
import sys, numpy as np, json, hashlib
from itertools import combinations
from math import ceil
sys.path.insert(0,str(Path(__file__).resolve().parent/'base'))
import sym,kickmix
groups=[[18,16,14],[10,12,8,13],[6,4,2,0,9]]
w=sum(groups,[]);sel=[21]+list(range(23,32))
def rank(vectors):
 b={}
 for v in vectors:
  while v and v.bit_length() in b:v^=b[v.bit_length()]
  if v:b[v.bit_length()]=v
 return len(b)
def vals(q):
 assert not any(q)
 y=q.get(frozenset(),0)
 return np.unpackbits(np.frombuffer(y.to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
def checks(path):
 s=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
 x=sym.State();x.apply(s[:633])
 levels=sum(vals(x.q[i]) for i in sel)
 for i,q in enumerate(sel):assert np.array_equal(vals(x.q[q]),levels>i)
 data=sum(vals(x.q[q]).astype('i4')<<i for i,q in enumerate(w))
 domain=[set(map(int,np.unique(data[levels==j]))) for j in range(11)]
 assert all(0 in V and len(V)==1<<rank(V) for V in domain)
 perm=[];gatewords=[];size=[0]*3
 for level in range(11):
  v={q:int(i<level) for i,q in enumerate(sel)}|{q:i for i,q in enumerate(w)}
  word=0;j=0
  for row in s[633:719]:
   g,*args=row.split();a,*rest=[int(z[1:]) for z in args];assert a in sel
   if g=='X':v[a]^=1
   elif g=='CX':assert rest[0] in sel;v[rest[0]]^=v[a]
   else:
    assert g=='CSWAP'
    b,c=rest
    k=next(k for k,z in enumerate(groups) if b in z and c in z)
    if not level:size[k]+=1
    if v[a]:v[b],v[c]=v[c],v[b]
    word|=v[a]<<j;j+=1
  assert all(v[q]==int(i<level) for i,q in enumerate(sel))
  perm.append([v[q] for q in w]);gatewords.append(word)
 x.apply(s[633:719],True)
 assert not x.hmr and not x.sign and not x.rot
 for i,q in enumerate(w):
  assert np.array_equal(vals(x.q[q]),(data>>np.asarray([p[i] for p in perm])[levels])&1)
 def image(v,p):return sum((v>>j&1)<<k for k,j in enumerate(p))
 diffs={(i,j):[image(v,perm[i])^image(v,perm[j]) for v in domain[i]&domain[j]] for i,j in combinations(range(11),2)}
 cert={}
 for tag in range(1,8):
  names=[j for j in range(3) if tag>>j&1];label='+'.join(str(len(groups[j])) for j in names)
  mask=sum(1<<w.index(q) for j in names for q in groups[j])
  dist={(i,j):rank(v&mask for v in vecs) for (i,j),vecs in diffs.items()}
  best=(0,0,0)
  for n in range(2,12):
   for J in combinations(range(11),n):
    numerator=sum(dist[key] for key in combinations(J,2));den=n*n//4
    if numerator/den>best[0]:best=(numerator/den,numerator,den,J)
  _,a,b,J=best
  cert[label]=dict(levels=list(J),sum_ranks=a,per_gate_max=b,minimum_paid=ceil(a/b),parent_paid=sum(size[j] for j in names))
  if tag==7:joint=dist
 assert all(v['minimum_paid']==v['parent_paid'] for k,v in cert.items() if k!='3+4+5')
 assert cert['3+4+5']['minimum_paid']==13
 code=[0,511,7695,3824,4913,1814,603,559,119,63,95]
 assert max(code)<8192
 assert all((code[i]^code[j]).bit_count()>=z and (gatewords[i]^gatewords[j]).bit_count()>=z for (i,j),z in joint.items())
 return dict(sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),cut=[633,719],inputs=sym.N,
  support_dimensions=[rank(v) for v in domain],data_wire_groups=groups,selector_wires=sel,programmable_permutations=perm,
  original_14_switch_words=gatewords,bounds_by_component=cert,necessary_13_bit_words_only=code,
  joint_pair_ranks=[[joint[i,j] for i in range(j)] for j in range(11)],
  conclusion='Any partition into independent single or paired groups needs 14. Joint mixing has a 13 lower bound. No 13-gate synthesis is certified.')
if __name__=='__main__':print(json.dumps(checks(sys.argv[1]),indent=2))
