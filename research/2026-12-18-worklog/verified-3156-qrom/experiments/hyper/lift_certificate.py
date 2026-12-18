"""Check the fixed 190-dimensional, all-rank-two family of banks 1 and 7."""
from prep import *
from itertools import combinations
def col(v,x):
 return sum(((v>>(16*x+128*y))&65535)<<(16*y)for y in range(9))
def data(k):
 tr=simulate(k)[1]
 orig=[F]+addr+[getwords(k-1)[i*7+5]^getwords(k-1)[i*7+6]for i in range(5)]
 B=bs(orig+[t[-1]for t in tr])
 S=mat([express(B,v)for v in delta(k)],len(orig)+len(tr))[len(orig):]
 L=[(a,b,S[i])for i,(p,w,a,b,z)in enumerate(tr)if w[-1]<46]
 def lo(f):
  u=0
  for i in range(1,8):
   z=col(f,i)^col(f,0)
   assert z in (0,(1<<144)-1)
   u|=(z&1)<<(i-1)
  return u
 T=[spread(v,s,7)for a,b,s in L for v in(lo(a),lo(b))]
 H=[col(v,0)for a,b,s in L for v in (b,a)]
 assert len(L)==95 and rank(T)==190
 rows=mat(H,144);rows=[t^rows[0]for t in rows]
 assert rank(rows)==143
 # Independently verify the normal mixed target matrix before searching.
 for y,r in enumerate(rows):
  assert apply(T,r)==XX(spread(lo0,1<<j,7) for j,f in enumerate(delta(k))
     for lo0 in [sum(((((f>>(16*x+(y//16)*128+y%16))^(f>>((y//16)*128+y%16))^(f>>(16*x))^f)&1))<<(x-1) for x in range(1,8))])
 return T,[s for a,b,s in L for u in (a,b)],mat(rows,190)
from random import Random
def proof(k):
 T,S,H=data(k)
 N=null(H);Z=mat(N,190)

 W=mat(S,30)
 def proj(v):return sum(((z&v).bit_count()&1)<<j for j,z in enumerate(S))
 rng=Random(10+k)
 C={}
 for c in [1,2,4,8,16,32,64,127]:
  basis=[spread(c,1<<g,7)for g in range(30)]
  N0=null(T+basis)
  vals0=sum(rank([(u>>(2*j))&3 for u in N0])==2 for j in range(95))
  print('single-row mask',c,'projection-only possibilities',vals0)
  if not vals0:continue
  assert len(N0)==10
  C[c]=mat([z>>190 for z in N0],30)
 for attempt in range(1000):
  J=[rng.randrange(1<<30)for _ in range(10)]
  cover=[c for c,B in C.items()if rank([apply(B,v)for v in J])==10]
  if len(cover)<len(C) and attempt<100:continue
  if len(cover)<min(len(C),3):continue
  for y,v in enumerate(vals([apply(W,u)for u in J])):
   inactive=[e for i,e in enumerate(Z)if not (v>>i&1)]
   D=null(inactive)
   if len(D)+47!=len(inactive) or reduce(int.__or__,D,0).bit_count()!=len(inactive):break
  else:
   print(k,'cover',cover,J)
   for c in cover:C.pop(c)
   if not C:return
 assert not C
for k in (1,5,7,11):proof(k)
