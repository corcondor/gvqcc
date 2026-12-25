from final import *
from itertools import combinations
def check(src):
 d,U,C,P,F,V,O=get(src)
 k=d['bank']
 def lift(v):return sum(1<<a for i in ids(v)for a in d['rows'][i].values())
 A=complete(F,U[-7:]+list(map(lift,d['U81_199']+[d['p2_199'],d['p3_199']]+d['partial_controls']))+[x for i in O[:35] for x in C[i]])
 stop=35
 while len(A)<len(U):
  A=complete(A,C[O[stop]]);stop+=1
 G=complete(F,[x for i in O[stop:]for x in C[i]])
 cap=99-len(G)
 print('stop',stop,len(G),cap,flush=True)
 def twice(t):return t*((1<<N)+1)
 J=list(map(twice,F))+V
 b0={}
 for i,r in enumerate(J):
  for t in J[:i+1]:add(b0,r&t)
 def extensions(L):
  A=J[:];B=b0.copy()
  for a in L:
   w=twice(a)
   for t in A:add(B,w&t)
   A.append(w)
  K=bs(F+L);Z=[]
  for x in U:
   r,v=add(B,twice(x),x)
   if not r and add(K,v)[0]:Z.append(v)
  return Z
 def key(L):
  B=bs(L)
  for i in sorted(B):
   for j in B:
    if j>i and B[j][0]>>i&1:B[j]=(B[j][0]^B[i][0],0)
  return tuple(B[i][0]for i in sorted(B))
 states={():[]};t=[]
 for level in range(cap+1):
  nxt={};active=Counter();hit=[];total=0
  for key0,S in states.items():
   L=S[:];R=bs(G+L)
   while True:
    W=extensions(L);K={j:(x,0)for j,(x,y)in R.items()};outside=[];inside=[]
    for x in W:
     r,m=add(K,x,x)
     if r:outside.append(x)
     else:inside.append(m)
    if not inside:break
    L+=inside
   total+=len(L);active[len(L)]+=1;E=bs(F+L)
   for i in O[stop:]:
    if all(not red(E,v)[0]for v in C[i]):hit.append(i)
   if level<cap:
    for m in range(1,1<<len(outside)):
     x=apply(outside,m);nxt[key(G+L+[x])]=L+[x]
  t.append(dict(level=level,states=len(states),closure=dict(active),hits=hit));print(t[-1],flush=True)
  states=nxt
 out=dict(stop=stop,live=len(G),tail=O[stop:],extra=cap,tests=t)
 return out
if __name__=='__main__':json.dump(check('aft/target.json'),open('aft/stats.json','w'),indent=2)
