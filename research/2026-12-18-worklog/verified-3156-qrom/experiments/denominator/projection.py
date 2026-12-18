from first import *
def agate(g,a,b):
 p=[]
 for i in range(32):
  v=[]
  for h in range(8):
   x=(a^(X[0] if h&1 else 0))&(b^(X[0] if h&2 else 0))
   e=x^g^(X[0] if h&4 else 0)
   if not any(e>>j&1 for j,w in enumerate(z)if w>>7&31==i):v.append(h)
  if not v:return
  p.append(v)
 from math import prod
 if prod(map(len,p))>50000:return
 for q in itertools.product(*p):
  yield tuple(sum((w>>k&1)<<j for j,w in enumerate(q))for k in range(3))
if __name__=='__main__':
 for i in range(4):
  for j in range(4):
   for m in [1,2,3]:
    for k in range(4):
     r=Counter(rank(inputs+list(v))-6 for v in agate(ev(m,D[3:])^ev(k,D[5:]),X[6]^ev(i,D[5:]),X[7]^ev(j,D[5:])))
     if r:print(i,j,k,m,r)
