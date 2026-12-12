from unique import *
from screen import mat,project,Y0
from functools import lru_cache
@lru_cache(20000)
def cp(U,d,x):return project(Y0T+U,d,x)
Y0T=tuple(Y0)
Y0M=basis(Y0)[0]
def canonext(cols):return canon([rem(Y0M,x)for x in cols])
def explore(Z,budget=4,report=None):
 @cache
 def ext(U,d):
  K=basis([cp(U,d,x) for x in Z])[1]
  return canon([lin(Z,m) for m in K])
 @cache
 def free(U):
  while len(U)!=len(Z):
   D=ext(U,2)
   if len(D)==len(U):break
   U=D
  return U
 @cache
 def go(U,b):
  if len(U)==len(Z):return []
  if b<=0:return
  if report!=None:report[len(U),b]+=1
  G=basis(U)[0];seen={0}
  for j in range(1,b+1):
   p=trim([rem(G,t) for t in ext(U,j+2)])
   for x in span(p)[1:]:
    if x in seen:continue
    seen.add(x)
    V=free(canon(U+(x,)))
    r=go(V,b-j)
    if r!=None:return [(j,x,len(U),len(V))]+r
 z=free(())
 return go(z,budget)
def run():
 p=json.loads(Path('paths.json').read_text())
 c=Counter();d=Counter();matches={}
 for i,ops in enumerate(p):
  U=trace(ops);h=[U[k]for k in [14,16,18]]
  b=screen(h)
  if b==2.125:continue
  Z=canonext(U)
  for j in range(1,5):
   e=explore(Z,j,d)
   if e is not None:break
  if e==None:c['none']+=1;continue
  matches[i]=e
  t=tuple((k,a,z)for k,x,a,z in e)
  c[t]+=1
  if c[t]==1:print('match',i,t,[[j,inds(solve(basis(U)[0],x))]for j,x,*p in e],flush=True)
  if len(matches)%10==0:print(i,c,'cache',mat.cache_info(),flush=True)
 print('all',len(matches),c,d,flush=True);Path('matches.json').write_text(json.dumps(matches))
if __name__=='__main__':run()
