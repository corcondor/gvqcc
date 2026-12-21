from two import *
def prepare(k):
 p=read2(k);B=bs(p.HH);pi=mat(p.pi,77);y0=p.I+[76];P=bs([pi[i]for i in y0]);assert len(P)==25
 V=bs(p.HH+[1<<i for i in range(77)if i not in B])
 with open(f'sgc{k}.in','w')as f:
  print(len(p.gens),*[v for a,b,v in p.gens],file=f)
  for y in range(76):print(len(p.labels[y]),*p.labels[y],file=f)
  print(*y0,*([0]*25),file=f)
  for i in range(77):print(i,red(V,1<<i)[1]&((1<<52)-1),express(P,pi[i]),file=f)
def seeds(p,nn):
 for idx,row in enumerate(open(f'sgc{p.k}_{nn}')):
  x,w,*v=map(int,row.split());tt=v[:3];n=v[3];Y=v[4::2]
  u=apply(p.HH,x);z=apply(p.HH,w)
  tr=[p.gens[i]for i in tt]
  assert not z&~u
  W=p.HH[:20]+[apply(p.HH,i)for _,_,i in tr]
  Q={y:[j for j in p.labels[y] if not dot(x,j)and dot(w,j)==(u>>y&1)and not any(dot(j,s)for a,b,s in tr)]for y in Y}
  assert all(Q.values())
  if rank(W)<23:continue
  yield idx,x,w,tr,Q,W
if __name__=='__main__':prepare(int(sys.argv[1]))
