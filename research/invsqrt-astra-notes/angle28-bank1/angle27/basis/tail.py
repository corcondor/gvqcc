from core import *
from itertools import combinations
def choose(d,order,G=None,k=26):
 rng=random.Random(643)
 hold=14
 group=order[k:];tail=76-(hold-14)
 def close(I,X):
  X=X[:];I=I[:]
  while True:
   L2=span([a&b for a in I for b in I])
   if len(L2)==160:return True
   K2=ker([remap(L2,x)for x in X])
   if not K2:return False
   t=K2[0]
   I.append(val(t,X));X.pop(next(ix(t)))
 I=R[:14];L=span([a&b for a in I for b in I])
 pairs=[[W[j*2+1],W[j*2]]for j in group]
 X=R[14:16]+sum(pairs,[])
 K=ker([remap(L,x)for x in X])
 print('L K',len(L),len(K),flush=True)
 Q1=lambda x:(x|x>>1)&(((1<<len(X))-1)//3)&~1
 lim=34
 x=rng.choice(K);seen=set()
 for n in range(100000000):

  x^=rng.choice(K)
  v=Q1(x)
  if v.bit_count()>lim or not v or v in seen:continue
  seen.add(v)
  F={i//2-1 for i in ix(v)};z1=val(x,X)
  if not proj(span(I),z1)[0]:continue
  L2=span([a&b for a in I+[z1] for b in I+[z1]])
  Y=R[14:16]+sum([pairs[i]for i in F],[])
  L3=span(Y+[b for b,t in L2.values()])
  free=[i for i in range(len(group))if i not in F]
  def row(i):
   a,b=[remap(L3,t)for t in pairs[i]]
   return a,b,a^b
  U={i:row(i)for i in free};dic={}
  def meet():
   for i,j in combinations(free,2):
    for a in U[i]:
     for b in U[j]:
      target=a^b
      if target in dic:
       w,r=dic[target]
       if not ({w,r}&{i,j}):yield {i,j,w,r}
      dic[target]=i,j
  for extra in meet():
   final=F|extra
   if len(final)<38:final.update([j for j in free if j not in final][:38-len(final)])
   Y2=R[14:16]+sum([pairs[i]for i in final],[])
   if len(span(I+Y2))<92 or not close(I,Y2):continue
   if G and len(span(G+[W[2*j+o]for j in order[:k]for o in (0,1)]+[t for i,pair in enumerate(pairs)if i not in final for t in pair ]))<158-d:continue
   print('solved',n,len(seen),flush=True)
   return order[:k]+[j for i,j in enumerate(group)if i not in final]+[j for i,j in enumerate(group)if i in final]
 raise ValueError
