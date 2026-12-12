from collections import Counter
from itertools import combinations
from pathlib import Path
import json
def pack(a):return sum(x<<i for i,x in enumerate(a))
def span(U):
 r=[0]
 for v in U:r += [s^v for s in r]
 return r
def basis(U):
 M={}
 for i,x in enumerate(U):
  v=1<<i
  while x and x.bit_length() in M:
   y,z=M[x.bit_length()];x^=y;v^=z
  if x:M[x.bit_length()]=x,v
 return M
def exact(M,x):
 u=0
 while x:
  if x.bit_length() not in M:return None
  v,z=M[x.bit_length()];x^=v;u^=z
 return u
X=[pack([j>>k&1 for j in range(128)]) for k in range(7)]
ONE=(1<<128)-1
U=X+[ONE];V=U+[a&b for a,b in combinations(X,2)]
def flats():
 L=span(X)
 for i,j in combinations(range(1,len(L)),2):
  if (i^j)<j:continue
  for a,b in [(0,0),(1,0),(0,1),(1,1)]:
   yield (L[i]^(a*ONE))&(L[j]^(b*ONE)),i+128*a,j+128*b
def check(T,domain):
 C=Counter();w=[];processed=0
 for g,i,j in flats():
  g &= domain
  if not g:continue
  processed+=1
  if exact(basis(v&g for v in V),T&g) is None:continue
  L=span([x&g for x in X])
  A=basis(v&g for v in U)
  k=next(((a,b,h) for a,b in combinations(range(1,128),2)
     if (h:=exact(A,(T&g)^(L[a]&L[b]))) is not None),None)
  C['one_product' if k else 'quadratic_only']+=1
  if k:w.append([i,j,list(k),g.bit_count()])
 return dict(nonempty_flats=processed,counts=C,examples=w[:10],largest_one_product_support=max((r[-1] for r in w),default=0))
D={int(k):v for k,v in json.load(open('loan_table.json'))['table'].items()}
B={int(k):v for k,v in json.load(open('affine_split129.json'))['base'].items()}
S=[i for i in range(128) if i in D and i+128 in D]
inputs=[
 ("full_affine_base",pack([B[i] for i in range(128)]),ONE),
 ("q7_slope_shared_words",sum((D[i]^D[i+128])<<i for i in S),sum(1<<i for i in S)),
]
out={}
for name,f,m in inputs:
 out[name]=check(f,m);print(name,out[name],flush=True)
Path('flats_known_tables.json').write_text(json.dumps(out,indent=2)+'\n')

