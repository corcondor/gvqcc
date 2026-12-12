"""Find five-AND delta on the 63 shared q7 words, using quartic/cubic sieves."""
import json,itertools,random
D={int(k):v for k,v in json.load(open('loan_table.json'))['table'].items()}
xs=[a for a in range(128) if a in D and a+128 in D];O=(1<<len(xs))-1
X=[sum((x>>j&1)<<i for i,x in enumerate(xs)) for j in range(7)]; V=[O]+X
F=sum((D[a]^D[a+128])<<i for i,a in enumerate(xs))
def add(M,t,c):
 while t:
  j=t.bit_length()-1
  if j not in M:M[j]=(t,c);return None
  a,b=M[j];t^=a;c^=b
 return c
def solve(M,t,all=False):
 out=0;r=0
 while t:
  j=t.bit_length()-1
  if j not in M:
   if not all:return None
   r^=1<<j;t^=1<<j;continue
  a,b=M[j];t^=a;out^=b
 return r if all else out
def make(Q):
 B={}
 for x in enumerate(Q):add(B,x[1],1<<x[0])
 return B
from functools import reduce
def bx(a):return reduce(int.__xor__,a,0)
def vec(a,X=V):return bx(v for i,v in enumerate(X) if a>>i&1)
P=list(itertools.combinations(range(7),2))
q=[X[i]&X[j] for i,j in P]
B=make(V+q);B3=make(V+q+[bx([])^(X[i]&X[j]&X[k]) for i,j,k in itertools.combinations(range(7),3)])
L=make(V)
pure={};ker=[]
for i,x in enumerate(q):
 z=add(pure,solve(L,x,True),1<<i)
 if z is not None:ker.append(z)
def fast(M):
 x=[solve(M,1<<i,True) for i in range(len(xs))]+[0]*8
 tables=[tuple(bx(x[i+j] for j in range(8) if c>>j&1) for c in range(256)) for i in range(0,len(xs),8)]
 def f(a):return tables[0][a&255]^tables[1][a>>8&255]^tables[2][a>>16&255]^tables[3][a>>24&255]^tables[4][a>>32&255]^tables[5][a>>40&255]^tables[6][a>>48&255]^tables[7][a>>56&255]
 return f
Q,Q3,Aff=map(fast,(B,B3,L))
p3=Q3(F)
def alt(z):
 r=[0]*7
 for k,(a,b) in enumerate(P):
  if z>>k&1:r[a]^=1<<b;r[b]^=1<<a
 return r
pool=[]
for i,j in itertools.combinations(range(1,128),2):
 if i^j<=j:continue
 v=vec(i<<1)&vec(j<<1)
 pool.append((v,i<<1,j<<1,[Q(v&x) for x in X]))
print('ranks',len(L),len(B),len(B3),len(ker),len(pool),flush=True)
def rank(r):
 B={}
 for a in r:add(B,a,0)
 return len(B)
found=[];pre=0;fit=0;seen=set()
rng=random.Random(128);rng.shuffle(pool)
for ia,(A,a0,a1,Ac) in enumerate(pool):
 for B0,b0,b1,Bc in pool[:ia]:
  AB=A&B0
  if Q3(AB)!=p3:continue
  pre+=1; sep={};null=[]
  for i,q in enumerate(Bc+Ac):
   n=add(sep,q,1<<i)
   if n is not None:null.append(n)
  ab=solve(sep,Q(F^AB))
  if ab is None:continue
  fit+=1
  # Try the canonical lift and single/double moves in its kernel.
  for mask in [ab]+[ab^n for n in null]+[ab^n^m for n,m in itertools.combinations(null,2)]:
   a=(mask&127)<<1;b=(mask>>7)<<1
   G=(A^vec(a))&(B0^vec(b))
   d=solve(pure,Aff(F^G))
   if d is None:continue
   for dk in range(1<<len(ker)):
    z=d^bx(v for j,v in enumerate(ker) if dk>>j&1)
    if rank(alt(z))>4:continue
    key=(A,B0,a,b,z)
    if key in seen:continue
    seen.add(key); found.append([a0,a1,b0,b1,a,b,z])
 if len(found)>=180:break
print('sieves',pre,fit,'delta_candidates',len(found),flush=True)
json.dump(found,open('delta_sieved.json','w'))
