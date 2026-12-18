"""Upper relaxation for the tested paths. Drop every non-rotation phase
condition except local measurement correction masks. Allow free additional
directions s*t, s*q17, t*q17 at every subsequent phase clock."""
import profiles as p
from profiles import *
extra=[s&t,s&q[17],t&q[17]]
orig=list(base)
def support(path,li):
 n=len(x);u=[];p0=[]
 def flat(lst):return sum(z<<(j*n) for j,z in enumerate(lst))
 for i in range(len(p.fx)):
  for j,z in enumerate(orig):
   if z:u.append(z<<(i*n));p0.append(('o',i,j))
 for i in range(len(path)):
  for j,z in enumerate(orig):
   if z:
    rr=[0]*len(path);rr[i]=z
    u.append(flat(walk(path,li,0,rr)[2]));p0.append(('v',i,j))
 return {p0[i][-1] for m in kernel(u) for i in loc(m)}
if __name__=='__main__':
 full=fx
 assert q[17] & s & t == s & t
 for name,coll in [('fixed',paths()),('variable',read()),('split5',read('ofive'))]:
  p.fx=full[:3]+[st[17122][15]] if name=='fixed' else full
  counts=Counter();total=set()
  for ii,li,path in coll:
   base[:]=orig
   z=support(path,li);total|=z
   assert z<={14,17,28,36},(ii,z)
   p.upper=extra; p.relax_last=True
   bigger=base+extra
   for i in range(len(bigger)):
    for k in range(len(orig),len(bigger)):
     sf.add(bigger[i]&bigger[k],('upper',i,k))
   dirs=[li]
   cost=min(p.minprice(check(ii,l,path)) for l in dirs)
   counts[cost]+=1
  print('relaxed',name,'null-support',sorted(total),counts)
