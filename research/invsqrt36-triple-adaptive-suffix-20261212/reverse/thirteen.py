"""Independent 13-direction certificate without Dijkstra. Original builder Syed Asad Ali."""
import reverse_bound as R
from reverse_bound import B,span,labels,extension,close,choices,canon
R.indices=[1,3,4,6,7,9,14,16,18]
R.Z=[B[i]for i in R.indices];R.L=span(R.Z)
c2=close((),2);c3=close(c2,3);c4=close(c3,4)
assert extension(c2,4)==c3 and extension(c3,5)==c4
print('Q, C3, C4',labels(c2),labels(c3),labels(c4))
for U,d,n,r in [(c2,6,12,15),(c4,5,1,16)]:
 V=choices(U,d)-set(span(c4))
 assert len(V)==n
 print('degree',d,'candidates',len(V))
 for v in sorted(V):
  E=close(canon(U+(v,)),3)
  print(labels([v]),'rank incl. constant',11+len(E))
  assert len(E)+11==r<20
print('PASS')
