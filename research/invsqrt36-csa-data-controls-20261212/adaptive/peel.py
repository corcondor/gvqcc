from solve import *
@cache
def discard(U):
 forrom=[]
 for i,v in enumerate(U):
  for t in range(1<<i):
   V=rref([w^((t>>j&1)*v)for j,w in enumerate(U)if j!=i])
   forrom.append((V,v))
 return forrom
@cache
def cheap(U):
 # mask of all sign debts directly available with one CCZ and arbitrary free signs
 r=set()
 for j in range(9):
  if j==8:r.add(256);continue
  for t in span(U):
   if t>>(j+1)==1:r.add(red(q(U),(1<<j)^(t&((1<<j)-1))))
 return r-{0}
@cache
def peel(U,d,k):
 if k==0 or not U:return get(U,d)[0],('standard',)
 b,a=get(U,d)[0],('standard',)
 # explore up to k off-order measurements or corrections
 for z in cheap(U):
  v=d^z
  if v>=d:continue
  h=1+peel(U,v,k-1)[0]
  if h<b:b,a=h,('ccz',z)
 for j,(V,v) in enumerate(discard(U)):
  # difference from known HMR-free terms may be made before reading outcome
  for m in adjust(U,V):
   z=red(q(V),d^m);w=red(q(V),v^z)
   if w<z:continue
   h=(peel(V,z,k-int(j>0))[0]+peel(V,w,k-int(j>0))[0])/2
   if h<b:b,a=h,('hmr',j,V,v,m,z,w)
 return b,a
if __name__=='__main__':
 for k in [1,2,3]:
  for U,paid in [(domain([7,40,80,155,258,537]),2), (sample()[5],3),(sample()[16],3),((257,2,4,40,16,64,128),4)]:
   print(k,U,get(U,0)[0]+paid,peel(U,0,k)[0]+paid,peel(U,0,k)[1],peel.cache_info(),flush=True)
