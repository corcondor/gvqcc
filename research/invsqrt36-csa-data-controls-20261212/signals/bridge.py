from full import *
def btest(k,W,loose):
 t,I,Q,C=cuts();q,D=data(t,I,Q,C,k)
 T=list(combinations(range(3),2))
 U=[xor(C,v)for v in W]+[sym.ALL];S=span(W)
 if loose:
  D=[([z^(c if z&-c else 0)for z in x],[z^(c if z&-c else 0)for z in y])for c,(x,y)in zip(C,D)];U=C
 pi=[D[10][0].index(y)for y in D[10][1]]
 X=Q[[9,12][k-2]].copy()
 def apply(x,T,w):
  z=x.copy()
  for i,(a,b)in enumerate(T):
   if w>>i&1:z[a],z[b]=z[b],z[a]
  return [z[j]for j in pi]
 for topo in product(T,repeat=3):
  Z=[[w for w in range(8)if apply(x,topo,w)==y]for x,y in D[:10]]
  if not all(Z):continue
  G=[]
  def dfs(depth,Z):
   if depth==3:yield G.copy();return
   a,b=(q[j]for j in topo[depth]);d=X[a]^X[b]
   L=[w if j not in FQ+[23]else 0 for j,w in enumerate(X)]+[d]+U
   mask=sum(1<<i for i,c in enumerate(C[:-1])if d&c and (not loose or d&c!=c))
   cache={}
   for bits in product(*[sorted({(w>>depth&1)for w in z})if mask>>j&1 else [0] for j,z in enumerate(Z)]):
    m=sum(u<<j for j,u in enumerate(bits));g=d&xor(C,m)
    for v in S:
     if m&~v:continue
     z=xor(C,v)
     if v not in cache:cache[v]=basis([z&w for w in L])[0]
     f=solve(cache[v],g)
     if f is not None:
      G.append((a,b,v,inds(f)))
      X[a]^=g;X[b]^=g
      yield from dfs(depth+1,[[w for w in z if not(mask>>j&1)or w>>depth&1==bits[j]]for j,z in enumerate(Z)])
      G.pop();X[a]^=g;X[b]^=g;break
  yield from dfs(0,Z)
if __name__=='__main__':
 for k in (2,3):
  for loose in (False,True):
   print(k,loose,next(btest(k,(3,4,8,48,64,128,273,529),loose),None),flush=True)
