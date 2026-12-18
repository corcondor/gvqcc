import premix as pm
from life import *
from collections import defaultdict,Counter
def mixedplanes(n):
 pm.prep(n);V=pm.A
 pairs=[tuple(map(int,l.split()))for l in open(f'p{n}')]
 L=[0]
 for v in V[1:17]:L.extend(x^v for x in L[:])
 b=reduction(V[:17])[0]
 for u,t,h,K in pm.iterator(n):
  if not t:
   free=(1<<16)-1
   for i in range(1<<len(K)):
    if i:h^=K[(i&-i).bit_length()-1]
    a=h&free;c=h>>16&free
    if not a or c<(a^c):continue
    m=solve(b,L[a]&L[c])
    if m is not None:pairs.append((a<<1,(c<<1)^(u<<17),(m&~1)^((h>>32)<<17)))
  else:
   for i in range(1<<len(K)):
    if i:h^=K[(i&-i).bit_length()-1]
    a=h&65535;c=h>>16&65535
    m=solve(b,L[a]&L[c])
    if m is not None:pairs.append(((a<<1)^(t<<17),(c<<1)^(u<<17),(m&~1)^((h>>32)<<17)))
 for a,b,u in pairs:
  assert (ev(a,V)&ev(b,V))^ev(u,V) in (0,V[0])
 return pairs
def make(n):
 Ps=mixedplanes(n)
 Y=[2,8+32,4+16,32+(1<<19),16+(1<<20),64,128,1<<17,1<<18]+[1<<i for i in range(8,17)]+[4,8,1<<21]
 r=reduction(Y)[0];assert len(r)==21
 def to(m):return solve(r,m)<<1
 Ps=[tuple(map(to,p))for p in Ps]
 Xout=[to(x)for x in (64,128,8192,16384,32768,65536,1<<17,1<<18)]
 print('total',len(Ps),'output',Xout)
 V0={frozenset([0])};D=defaultdict(list)
 for j in range(1,13):
  T=set();count=0
  for s in V0:
   for a,b,u in Ps:
    if a>>10 in s and b>>10 in s and u>>10 not in s:
     h=s.union(x^(u>>10) for x in s)
     D[h].append((s,a,b,u));T.add(h);count+=1
  V0=T;print(j,len(V0),count)
 full=frozenset(range(4096));paths=defaultdict(int);paths[frozenset([0])]=1
 for k,p in D.items():
  for s,a,b,u in p:paths[k]+=paths[s]
 print('paths',paths[full])
 seen=set()
 def go(H,E,states):
  if len(H)==1:
   print('SUCCESS',n,states);return True
  if (H,E) in seen:return False
  seen.add((H,E))
  for S,a,b,u in D[H]:
   C=canonical(list(E)+[a,b])
   if len(C)>12:continue
   v=next((x for x in C if x>>10 not in S),None)
   if v is None:continue
   B=canonical([x if x>>10 in S else x^v for x in C]+[v^u])
   if len(B)>12:continue
   if go(S,B,states+[(a,b,u,list(B),list(E))]):return True
  return False
 print('sol?',go(full,canonical(Xout),[]),'checked',len(seen))
for n in [0,1,3]:make(n)
