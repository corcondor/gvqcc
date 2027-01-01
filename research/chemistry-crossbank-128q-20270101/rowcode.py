from compare import *
def reduce(B,x,z=0):
 while x and x.bit_length()-1 in B:
  a,b=B[x.bit_length()-1];x^=a;z^=b
 return x,z
def maketable(vs):
 b={};ker=[]
 for j,x in enumerate(vs):
  ok,z=put(b,x,1<<j)
  if not ok:ker.append(z)
 return b,ker
def tensor(low,s):
 return sum(s<<(46*j)for j in bits(low))
def parityrow(x,lo):
 return sum((((x>>c)^x)&1)<<j for j,c in enumerate(lo[1:]))
