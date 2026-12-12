"""Class-centered C data. Constants, all earlier products and arbitrary affine postprocessing are free."""
from full import *
W=(7,25,33,64,139,267,512)
def geometry(k):
 t,I,Q,C=cuts();q,D=data(t,I,Q,C,k)
 X=[0]*5;Y=[0]*5
 for j,(x,y) in enumerate(D):
  M=basis([C[j]]+list(x))[0]
  assert len(M)<=5
  for vals,L in [(x,X),(y,Y)]:
   for i,v in enumerate(vals):L[i]|=(solve(M,v)>>1)<<(j*4)
 return canon(X),canon(X+Y)
for k in (4,5):
 X,T=geometry(k)
 H=[sum(15<<(4*j)for j in inds(v))for v in span(W)if v]
 print(len(X),len(T),len(H),*X,*T,*H)
