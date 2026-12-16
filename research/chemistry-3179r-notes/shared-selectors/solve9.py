from shift import *
def raw(sf,name=''):
 fi=open(here/(sf.file()+name+'.out'))
 gam=[];Z=[]
 for s in fi:
  i,t=map(int,s.split())
  if i<0:break
  gam.append(t);Z.append(defaultdict(list))
 for s in fi:
  i,y,z=map(int,s.split());Z[i][y].append(z)
 return gam,Z
def bucket(W,d,r,P):
 w=repeat(P,r)
 A=bs([v&w for v in W])
 b,h=red(A,d&w)
 return h if not b else None,len(A)
def part(sf,z,mask,gam,rng,niter,lens):
 W,r=sf.system(z)
 y=list(ids(C^mask))
 assert sum(lens)==len(y)
 sol=[]
 counts=Counter()
 for _ in range(niter):
  rng.shuffle(y);a=0;out=[]
  for n in lens:
   P=sum(1<<j for j in y[a:a+n]);a+=n
   m,rk=bucket(W,r,sf.r,P)
   counts[(n,rk)]+=1
   if m==None:break
   out.append((P,m))
  else:return out,counts
 return None,counts
