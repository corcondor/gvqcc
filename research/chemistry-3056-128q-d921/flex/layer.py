from outer import prep
from profilebank import *
import itertools,random,sys,json
def layers(k,mode=1):
 H,Q=prep(k,77)
 Y=H[:17];O=[];steps=[len(Y)]
 B=bs(H)
 def coord(x):
  r,m=red(B,x);assert not r;return m
 def mat0(x):return x^(sum(65535<<(i*16) for i in ids(proj(x,0)))&M)
 matH=list(map(mat0,H))
 def rem(x):
  for i in pc:
   if x>>i&1:x^=B[i][0]
  return x
 pc=sorted(B,reverse=True)
 A=[[0]*len(H) for _ in H]
 for i,x in enumerate(H):
  for j,y in enumerate(H[:i]):A[i][j]=A[j][i]=rem(x&y)
 Gs=[(coord(x),coord(y))for x,y in Q]
 targets=[r for g in Gs for r in [*g,g[0]^g[1]]]
 L=list(1<<i for i in range(17))
 while len(L)<len(H):
  G=bs(L);N=G.copy();T=[];W=[];K=null([apply(matH,t) for t in L])
  def include(u,v):
   z=apply(Y,u)&apply(Y,v)
   if add(N,coord(z))[0]:
    T.append((u,v));W.append(z)
  for a,b in Gs:
   r,u=red(G,a);q,v=red(G,b)
   if not r and not q:include(u,v)
  def trial(a):
   x=apply(L,a);v=[apply(row,x)for row in A]
   for b in null([apply(v,q)for q in L]):include(a,b)
  if mode:
   T0=list(1<<j for j in range(len(L)))+[red(G,a)[1]for a in targets if not red(G,a)[0]]
   if len(steps)<35:
    T0.extend(K)
    T0.extend(red(G,a)[1]for a in targets)
   if mode>=2:
    R=random.Random(5507+len(L)+k)
    T0.extend(apply(K,R.getrandbits(len(K)))for _ in range(90))
   for a in dict.fromkeys(T0):trial(a)
  assert T
  Y+=W;L+=[coord(z)for z in W];O.append(T);steps.append(len(L))
 print(k,len(O),steps,flush=True)
 Path(f'results/layer{k}.json').write_text(json.dumps(O))
 return Y,O
if __name__=='__main__':layers(int(sys.argv[1]),int(sys.argv[2]))
