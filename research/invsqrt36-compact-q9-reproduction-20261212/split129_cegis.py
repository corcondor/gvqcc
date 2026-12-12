"""CEGIS for the fully specified seven-coordinate base H after affine split."""
import json, random, sys
from functools import reduce
from pysat.solvers import Solver
from pysat.formula import IDPool
H={int(k):v for k,v in json.load(open("affine_split129.json"))["base"].items()}
K=int(sys.argv[1]); seed=int(sys.argv[2]); S=Solver(name='cadical195'); P=IDPool(); T=P.id(); S.add_clause([T])
def vn(): return P.id()
def AND(a,b):
 if a==T:return b
 if b==T:return a
 if a==-T or b==-T or a==-b:return -T
 if a==b:return a
 c=vn();S.add_clause([-a,-b,c]);S.add_clause([a,-c]);S.add_clause([b,-c]);return c
def XOR(a,b):
 if a==-T:return b
 if b==-T:return a
 if a==T:return -b
 if b==T:return -a
 if a==b:return -T
 if a==-b:return T
 c=vn()
 for q in [[-a,-b,-c],[-a,b,c],[a,-b,c],[a,b,-c]]: S.add_clause(q)
 return c
AB=[([vn() for _ in range(7+i)],[vn() for _ in range(7+i)]) for i in range(K)]
Y=[vn() for _ in range(8+K)]
# Normalize each product as a canonical rank-two decomposable form in the
# available signal coordinates. Constants are absorbed by surrounding XORs.
for A,B in AB:
 S.add_clause(A); S.add_clause(B)
 s=T
 for a,b in zip(reversed(A),reversed(B)):
  S.add_clause([-s,-a]); s=AND(s,-b)
 # Clear the A-pivot bit in B to avoid equivalent (A,A+B).
 s=T
 for a,b in zip(reversed(A),reversed(B)):
  S.add_clause([-s,-a,-b]); s=AND(s,-a)
def linear(W,v):
 return reduce(XOR,(AND(a,b) for a,b in zip(W,v)),-T)
def clause(x):
 v=[T if x>>j&1 else -T for j in range(7)]
 for A,B in AB: v.append(AND(linear(A,v),linear(B,v)))
 bit=linear(Y,[T]+v)
 S.add_clause([bit if H[x] else -bit])
def compute(x,ab,y):
 v=x
 for i,(a,b) in enumerate(ab):
  g=((a&v).bit_count()&(b&v).bit_count())&1
  v|=g<<(7+i)
 return ((y&((v<<1)|1)).bit_count()&1)
rng=random.Random(seed); pts=list(H);rng.shuffle(pts)
active=set(pts[:30])
for x in sorted(active):clause(x)
it=0
while True:
 print("checking",K,seed,it,len(active),P.top,flush=True)
 if not S.solve(): print('UNSAT',flush=True);break
 mod={v for v in S.get_model() if v>0}
 def mask(W):return sum((v in mod)<<i for i,v in enumerate(W))
 ab=[(mask(A),mask(B)) for A,B in AB]; y=mask(Y)
 wrong=[x for x in pts if compute(x,ab,y)!=H[x]]
 print("mismatch",len(wrong),flush=True)
 if not wrong:
  print('FOUND',ab,y,flush=True)
  json.dump(dict(products=ab,out=y),open(f'base_xag_{K}_{seed}.json','w'));break
 assert not(active&set(wrong))
 for x in wrong[:4]:clause(x);active.add(x)
 it+=1

