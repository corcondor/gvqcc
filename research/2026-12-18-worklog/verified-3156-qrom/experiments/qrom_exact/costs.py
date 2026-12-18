from profiles import *
masks=[(M^s)&(M^t),s&(M^t),(M^s)&t,s&t]
gs=[g&m for m in masks]
for survive in [0,1,2,3]:
 sp=Span()
 wires=base+[u&m for u in [M,q[17],a,b,c,dd,e,f]for m in masks]
 wires +=[h for j,h in enumerate(gs)if j>=2 or survive>>j&1]
 for i,u in enumerate(wires):
  for j,w in enumerate(wires[:i+1]):sp.add(u&w,(i,j))
 for j,u in enumerate(old):sp.add(u^(r if j in [1,2] else 0)^(v if j==2 else 0),('old',j))
 def opts(z):return [k for k in range(4) if sp.solve(z^sumxor([r,v],k)) is not None]
 print('survive',survive,len(sp.val),[opts(u) for u in [0]+gs])
