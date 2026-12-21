from solve9 import *
from collections import defaultdict
W77=2*C+1
def symS(d):
 return hex(d)
class Factor:
 def __init__(f,sf):
  f.s=sf
  f.B=[rx(h,0)for h in sf.H0]
  f.H=orth(f.B,77);f.π=mat(f.H,77)
  f.A=[];f.G=[];f.HH=[]
  f.reg=defaultdict(list)
  for it,j in enumerate(sf.J):
   pc,h,g,p,a,b=sf.M[j-17]
   if sf.which[it]:h,g=g,h
   x=[t for t in sf.ex if rx(h,t)^(rx(h,0)&C)==C]
   assert len(x)==1 and x[0]!=sf.c
   assert rx(g,sf.c)^rx(g,0)&C==C
   ht,gt=rx(h,0),rx(g,0)
   assert rx(p,0)==(ht&gt)
   assert not red(bs(f.B),ht)[0]and not red(bs(f.B),gt)[0]
   for t in range(3,16):
    assert rx(h,t)==(ht&C)^(C if t in x else 0)
    assert rx(g,t)==(gt&C)^(C if t==sf.c else 0)
   f.reg[x[0]].append(it)
   f.A.append(apply(f.π,ht&gt));f.G.append(gt);f.HH.append(ht)
  assert rank(f.A)==sf.n
  f.m=0
 def extend(f,v,reg,desired,Y,mask,rng):
  # h=desired on mask and h*g mod B=A. Solve two independent projections, including y=76
  g=apply(f.G,v)
  A=apply(f.A,v)
  h=desired&mask
  r=W77^mask
  f.m+=1
  for t in [g,W77^g]:
   # π(h)=π(h ∩ g) + π(h ∩ ~g) = 0
   B={}
   for i in ids(t&r):
    a,m=add(B,f.π[i],1<<i)
    if not a and rng.getrandbits(1):h^=m
   e,w=red(B,A^apply(f.π,h&t))
   if e:return None
   h^=w
  assert not apply(f.π,h) and apply(f.π,h&g)==A
  return (v,h,g,reg)
