import json,itertools
D={int(k):v for k,v in json.load(open('loan_table.json'))['table'].items()}
def red(M,x):
 while x:
  i=x.bit_length()-1
  if i not in M:break
  x^=M[i]
 return x
def vec(v):return sum(int(x)<<i for i,x in enumerate(v))
def basis(Q):
 B={}
 for v in Q:
  w=red(B,v)
  if w:B[w.bit_length()-1]=w
 return B
def fit(xs,ys,n=7):
 O=(1<<len(xs))-1
 X=[vec(a>>j&1 for a in xs) for j in range(n)]
 F=vec(ys); B={}; ranks=[]
 for k in range(n+1):
  for I in itertools.combinations(range(n),k):
   q=O
   for i in I:q&=X[i]
   w=red(B,q)
   if w:B[w.bit_length()-1]=w
  ranks.append(len(B))
  if not red(B,F):return k,ranks
out=[]
for d in range(1,256):
 j=d.bit_length()-1
 def ix(x):return ((x>>(j+1))<<j)|(x&((1<<j)-1))
 P=[x for x in D if not(x>>j&1) and x^d in D]
 k,r=fit([ix(x) for x in P],[D[x]^D[x^d] for x in P])
 out.append(dict(direction=d,degree=k,ranks=r,pairs=len(P)))
print(sorted(out,key=lambda a:(a['degree'],-a['pairs']))[:25])
from collections import Counter
print(Counter(a['degree'] for a in out))
json.dump(out,open('all_split_directions.json','w'),indent=2)

