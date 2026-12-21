from anchored import *
import sys,subprocess
from collections import Counter
class Hi(Selection):
 def __init__(d,k):
  super().__init__(k)
  d.ID=[0]+list(range(5,12))+list(range(23,70));d.H=[rx(d.G[j],0) for j in d.ID];d.B=bs(d.H)
  d.pi=orth(d.H,77)
  d.FULL=(1<<77)-1
  assert len(d.B)==55 and len(d.pi)==22
  d.mask=sum(1<<i for i in d.I)
  d.val=[bitver(d.H,y)for y in range(77)]
  d.P=mat(d.pi,77)
 def support(d,p):
  B={};L=[]
  for i in ids(p):
   a,m=add(B,d.P[i],1<<i)
   if not a:L.append(m)
  return L
 def sparse(d):
  p=d.mask|(1<<76);L=d.support(p)
  print('k',d.k,'dim',len(L))
  H=bs([d.P[i]if (p>>i)&1 else 0 for i in range(77)])
  mn=11 if d.k!=13 else 10
  for nc in range(5):
   hist=Counter();Z=[]
   for ext in itertools.combinations(ids(d.FULL^p),nc):
    m=sum(1<<j for j in ext);r,v=red(H,apply(d.P,m))
    if r:continue
    g=v^m
    for i in range(1<<len(L)):
     if i:g^=L[(i&-i).bit_length()-1]
     n=(g&d.mask).bit_count()
     if n<len(d.I)-mn:continue
     if n+nc<16:continue
     J=d.support(g)
     hist[n,len(J)]+=1
     if len(J)>=2:
      for w in J:
       if w!=g:Z.append((g,w));break
    if len(Z)>=3000:break
   print('sparse',nc,len(Z),hist.most_common(5),flush=True)
   if Z:pickle.dump(Z,open(f'sparse{d.k}_{nc}.pkl','wb'))
   if len(Z)>500:break
 def options(d):
  n,I=d.export()
  Q=defaultdict(list)
  for r in open(f'g{d.k}.0.out'):
   j,v=map(int,r.split())
   if v:Q[I[j]].append(apply(n,v)>>15)
  assert min(z&((1<<20)-1)for V in Q.values()for z in V)==0
  return Q
 def initial(d,n=20):
  W=d.H[:n]
  f=str(len(W))+' 75000\n'+'\n'.join(' '.join(str(sum(dot(x&y,t)<<i for i,t in enumerate(d.pi)))for y in W)for x in W)
  p=subprocess.run(['./gens'],input=f,capture_output=True,text=True)
  out=[];H=bs(W);used=set()
  for row in p.stdout.splitlines():
   a,b=map(int,row.split());z=apply(W,a)&apply(W,b)
   if red(H,z)[0]:
    v=express(d.B,z)
    if v>>n not in used:out.append((a,b,z,v));used.add(v>>n)
  pickle.dump(out,open(f'initial{d.k}.pkl','wb'))
  print('initial',len(out),flush=True)
if __name__=='__main__':
 d=Hi(int(sys.argv[1]));d.initial();d.sparse()
