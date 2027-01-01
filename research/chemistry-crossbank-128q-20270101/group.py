from atoms import *
import itertools, multiprocessing,random
def comb(a,x):
 y=0
 for i in bits(x):y^=a[i]
 return y
def orthogonal(D,n):
 B,_=maketable(D)
 for i in range(n):
  if i in B:continue
  x=1<<i
  for j in sorted(B):
   if (B[j][0]&x).bit_count()&1:x|=1<<j
  yield x
def params(st):
 meta,R,G,U=st;lo=meta['ordinary'];S=basis(s for a,b,s in G)
 r=len(S);B=maketable(S)[0];D=[];A=[]
 for a,b,s in G:
  m=reduce(B,s)[1]
  for x,y in [(a,b),(b,a)]:
   D.append(sum(m<<(r*j)for j in bits(parityrow(y,lo))))
   A.append(sum((((x>>(16*h))^x)&1)<<(h-1) for h in range(1,76)))
 Y=[comb(D,m) for m in rows(A,75)]
 assert len(basis(Y))==len(basis(A)) or len(basis(Y))==len(basis(A))-1
 return r,D,A,Y
def gl(k):
 st=T[k];r,D,A,Y=params(st);K=list(orthogonal(D,12*r))
 # K tests membership in the original product span. Transform all 12 low
 # coordinates, then solve exactly for all r-by-r output maps.
 def parts(y):return [y>>(r*j)&((1<<r)-1) for j in range(12)]
 Kt=[rows(parts(z),r) for z in K]
 def solve(P):
  L={}
  for y in Y:
   yr=parts(y)
   block=[comb(yr,j)for j in P]
   # Lookup tables on 6+6 input bits
   a,b=[0],[0]
   for j in range(6):
    a+=[x^block[j]for x in a];b+=[x^block[j+6]for x in b]
   for z in Kt:
    x=0
    for i in z:x=(x<<r)^(a[i&63]^b[i>>6])
    put(L,x)
    if len(L)==r*r:return []
  return list(orthogonal([x for x,c in L.values()],r*r))
 I=[1<<j for j in range(12)]
 def cases():
  yield 'id',I
  for i,j in itertools.combinations(range(13),2):
   p=[0]+I;p[i],p[j]=p[j],p[i]
   yield 'swap',[x^p[0]for x in p[1:]]
  for i,j in itertools.permutations(range(12),2):
   p=I.copy();p[i]^=p[j]
   yield 'add',p
  rng=random.Random(709+k)
  for _ in range(100):
   p=I.copy()
   for _ in range(80):
    i,j=rng.sample(range(12),2);p[i]^=p[j]
   yield 'random',p
 c=Counter();details=[]
 for name,p in cases():
  sol=solve(p)
  ranks=[len(basis([x>>(r*i)&((1<<r)-1)for i in range(r)]))for x in sol]
  c[f'{name}_dim{len(ranks)}']+=1
  if ranks:details.append(dict(case=name,P=p,ranks=ranks,outputs=[hex(x)for x in sol]))
 d=dict(bank=k,r=r,rank=len(basis(D)),rows=len(basis(Y)),counts=c,solutions=details)
 print(k,c,flush=True)
 return d
if __name__=='__main__':
 w,T=data('cbopt')
 with multiprocessing.get_context('fork').Pool(5) as pool:
  result=pool.map(gl,[2,3,4,6,8,9,10,12,13,14])
 Path('cross/gl.json').write_text(json.dumps(result,indent=1))
