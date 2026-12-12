"""Necessary-condition tests for the other two directions on parent path36."""
from proto import *
from collections import Counter
def masktest(q):
 one=q[36]
 z=[q[6],q[5],q[10],q[26]^one,q[24]]
 target=q[23]
 assert reduce(and_,(one^x for x in z))==target
 masks={tuple(sorted(span(list(g))))for g in combinations(range(1,32),3)}
 masks=sorted(v for v in masks if len(set(v))==8)
 assert len(masks)==155
 base=q[:23]+q[24:]
 out=Counter()
 for v in masks:
  mask=reduce(and_,(one^xorlist(z,vec(i))for i in v[1:]))
  m=mat([x&mask for x in base])[0]
  out[len(m),len(m)+int(solve(m,target)==None)]+=1
 print('codim3 subspaces, rank/augmented',len(masks),sorted(out.items()))
def swaptest():
 counts=Counter();indices=[]; peaks={}
 for i,g,w,j,c,q,t,b,s in replay(65536,allzero=True):
  point=i-24
  if point==16068:masktest(q)
  if 19596<=point<20116:
   r=len(mat(q)[0])-1
   peaks.setdefault(r,point)
  if g!='CSWAP':continue
  k,x,y=w
  B=mat(q)[0]
  u=q[k]&(q[x]^q[y]);sol=solve(B,u)
  counts[sol==None]+=1
  indices.append(point)
  if sol!=None:print('affine match on witnesses',point,vec(sol))
 print('CSWAP observed',len(indices),'non-affine',counts[True], 'affine on witnesses',counts[False])
 print('main parent peak affine rank excluding constant',max(peaks),'first seen',peaks[max(peaks)])
 assert len(indices)==54
if __name__=='__main__':swaptest()
def masked_quadratic():
 q=capture(8192,[16068])[16068]; one=q[36]
 z=[q[6],q[5],q[10],q[26]^one,q[24]]
 target=q[23];assert reduce(and_,(one^x for x in z))==target
 base=q[:23]+q[24:]
 for dim,columns in [(2,quad(base)),(3,base)]:
  masks={tuple(sorted(set(span(list(g)))))for g in combinations(range(1,32),dim)}
  masks=sorted(v for v in masks if len(v)==2**dim)
  assert len(masks)==155
  out=Counter(); hits=[]
  for v in masks:
   mask=reduce(and_,(one^xorlist(z,vec(i))for i in v[1:]))
   m=mat([x&mask for x in columns])[0]
   ok=solve(m,target)!=None
   out[len(m),int(ok)]+=1
   if ok:hits.append(v)
  print('codim',dim,'degree',4-dim,'surviving',len(hits),'ranks',sorted(out.items()))
if __name__=='__main__':masked_quadratic()
def verify_identity():
 # Use all wires here, including q16 outside extract.py's small projection.
 x,y,z=capture(N,[19596,19712,19812]).values()
 assert z[31]^x[11]==x[31]^y[15]^x[16]
 print('B=q31+U+q16 equality',N)
 import fast,kickmix
 rows=str(kickmix.Circuit.from_file('joined.kmb')).splitlines()
 fast.ops=[None]+list(map(op,rows))
 peak=[0,0]
 for i,gate,w,j,c,q,t,b,s in replay(65536,allzero=True):
  if i-24>=20324:break
  if i-24>=19596:
   r=len(mat(q)[0])-1
   if r>peak[0]:peak=[r,i-24]
 print('main joined peak affine rank excluding constant',peak[0],'first seen',peak[1])
if __name__=='__main__':verify_identity()
