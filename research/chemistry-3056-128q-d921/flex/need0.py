from membership import *
from collections import Counter
def derive(folder='win'):
 T=actual(Path(folder)/'angle_k_0.kmb',0);A=[M]+addresses;D=[];B=bs(A)
 for i,(x,y)in enumerate(T):
  a,u=red(B,x);b,v=red(B,y);assert not a and not b
  p=x&y;f,h=add(B,p,1<<len(A))
  if not f:print('repeat',i,list(ids(h)));continue
  A.append(p);D.append((u>>12,v>>12))
 ab=sum(1<<j for x,y in D for j in []) # indices of all control inputs
 for x,y in D:ab|=x|y
 print(len(A),ab.bit_count())
 mates=list(ids(((1<<220)-1)^ab));print('mixed',len(mates),mates[:10])
 def need(j):
  x,y=D[j];s=x|y
  for i in range(j-1,-1,-1):
   if s>>i&1:s|=D[i][0]|D[i][1]
  return s
 C=[need(j)for j in mates]
 print('sizes',Counter(x.bit_count()for x in C))
 print('pairs',Counter((x|y).bit_count() for j,x in enumerate(C)for y in C[:j]).most_common(6))
 print('earliest',[(j,need(j).bit_count())for j in mates if need(j).bit_count()<=82])
 return T,A,D,ab,mates,[need(j) for j in range(len(D))]
if __name__=='__main__':
 T,A,D,ab,mix,need=derive()
 for i in ids(ab):
  if i>=83:print(i,need[i].bit_count(),[t for t in range(83)if not (need[i]>>t)&1][:6])
