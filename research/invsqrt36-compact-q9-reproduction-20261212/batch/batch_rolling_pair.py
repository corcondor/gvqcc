"""Check whether the sliding q35 product can be carried across adjacent stages."""
import sym,kickmix,itertools,json
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
C=[i for i in range(9286,10810) if S[i].startswith('CCZ ')][2::3]
T=[next(j for j in range(i+1,i+10) if S[j]=='POP_CONDITION')+1 for i in C]
assert len(T)==13
t=sym.State();A=[]
for i in T:
 t.apply(S[t.clock:i]);X=[v.get(frozenset(),0) if not any(v) else None for v in t.q]
 assert all(x is not None for x in X)
 A.append(X)
def fits(x,v):
 B={}
 for a in v:
  while a:
   k=a.bit_length()
   if k not in B:B[k]=a;break
   a^=B[k]
 while x:
  p=B.get(x.bit_length())
  if p is None:return False
  x^=p
 return True
out=[]
for i in range(12):
 u,v=A[i:i+2]
 gs=[list(map(lambda q:int(q[1:]),S[C[j]].split()[1:4])) for j in (i,i+1)]
 both=[]; exact=[]
 for a,b in itertools.combinations(gs[0],2):
  for c,d in itertools.combinations(gs[1],2):
   left=u[a]&u[b];right=v[c]&v[d]
   if left==right:exact.append([[a,b],[c,d]])
   if fits(left^right,[sym.ALL]+v):both.append([[a,b],[c,d]])
 row=dict(stages=[i+1,i+2],exact=exact,affine_at_second=both)
 out.append(row);print(row,flush=True)
json.dump(dict(inputs=sym.N,rows=out),open('batch_rolling_pair.json','w'),indent=2)
