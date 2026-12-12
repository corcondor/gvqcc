from full import *
def verify():
 t,I,Q,C=cuts()
 print('data ranks by class', [21-k for _,k in indicators(Q[1],C)])
 print('class10 rank 232 verified')
 pure=[682,409,120,7]
 D=basis(pure)[0];V=span(pure)
 print('q23 after at most one multiplication', any(not rem(D,1023^(x&y))for x in V for y in V))
 print('two product spaces containing q23',len(cone()))
 R=Q[1]+C
 n=len(trim(R))
 for k in range(1,29):
  h,a,b=[int(z[1:])for z in t[I[k]].split()[1:]]
  R.append(Q[k][h]&(Q[k][a]^Q[k][b]))
 print('old product independence',n,len(trim(R)))
 for name in ['double36','csa5_merged36']:
  t,I,Q,C=cuts(name)
  Y=[norm(sum(((Q[0][a]&c)==c)<<i for i,c in enumerate(C)))for a in (13,17,28,29,23)]
  V={canon(Y)}
  for k in range(1,29):
   a,b,S,Z=relax(t,I,Q,C,k)
   V={canon(w+(z,))for w in V for z in S}
  print(name,'old trajectories minimum additional selector dimension',min(map(len,V))-4)
if __name__=='__main__':verify()
