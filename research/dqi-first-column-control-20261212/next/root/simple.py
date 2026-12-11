import sys
sys.path.insert(0,'../../dqi')
from audit import *
from bezout_pair import divrem
def bm(s,log=False):
  d,a=[1],[];f=s[::-1]; l=0
  trace=[]
  for k in range(70):
    u,v=0,int(l==0)
    for i,b in enumerate(d): u^=m(b,f[k-i])
    for i,b in enumerate(a): v^=m(b,f[k-i])
    swap=(u and (not v or 2*l<=k))
    if log: print(k,len(d)-1,len(a)-1,u,v,swap)
    assert u or v
    trace.append((l,u,v,swap))
    if swap:
       c=m(v,inverse(u))
       a=add(a,[m(c,x) for x in d])
       d=[0]+d
       l+=1
    else:
       c=m(u,inverse(v))
       d=add(d,[m(c,x) for x in a])
       a=trim([0]+a)
    assert d[-1]==1 and len(d)==l+1
  h=35-l
  assert h>=0 and (not a or all(x==0 for x in a[:2*h+1]))
  p=[0]*h+d
  c=a[h+1:]
  return p,c,trace
if __name__=='__main__':
  for label,xs,es,mask in fixtures():
    p,c,trace=bm(moments(xs,es));h=35-len(xs)
    assert p==[0]*h+prod(xs)
    assert len(c)<=35
    for x,e in zip(xs,es):
        val=m(m(x,x),m(value(divide(p,x),x),value(c,x)))
        assert m(val,e)==1
  print('ok')
