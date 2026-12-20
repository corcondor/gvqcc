"""Integer determinantal divisor certificates for physical ANGLE1 traces."""
from lift import *
from math import gcd
from random import Random
def det(a):
 a=a.astype(object);sign=prev=1
 for i in range(len(a)-1):
  if not a[i,i]:
   j=next((j for j in range(i+1,len(a))if a[j,i]),None)
   if not j:return 0
   a[[i,j]]=a[[j,i]];sign=-sign
  v=a[i,i];A=a[i+1:,i+1:]
  A[:]=(v*A-a[i+1:,i,None]*a[i,i+1:])//prev
  prev=v
 return sign*a[-1,-1]
def run(p):
 trac=anal(p);print(trac['paid'],trac['rank'],flush=True)
 T=[(1<<160)-1]+[small(x)for x in addr[:4]+addr[7:]]+[small(getwords(0)[i]^getwords(0)[i-1])for i in range(6,35,7)]+[int(z,16)for pc,u,v,z in trac['record']]
 A=bits(T).astype('int64')
 # The rank modulo each prime gives a guaranteed divisor of *every* maximal minor.
 lower=1
 for k,r in trac['rank'].items():lower*=k**(len(T)-r)
 rng=Random(2711);m=0;proof=[]
 for i in range(16):
  skip=sorted(rng.sample(range(160),160-len(T)))
  v=det(np.delete(A,skip,axis=1))
  proof.append([skip,str(v)])
  m=gcd(v,m)
  if m==lower:break
 assert m%lower==0
 print('lower',lower,'gcd',m,'samples',len(proof),flush=True)
 return dict(sha=trac['sha'],paid=trac['paid'],rank=trac['rank'],lower=lower,multiple=m,exact=m==lower,deleted_columns_and_determinants=proof)
if __name__=='__main__':
 result=[]
 for p in sys.argv[1:]:
  result.append(run(p));Path('minors.json').write_text(json.dumps(result,indent=1))
