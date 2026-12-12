from itertools import *
def thresholds(t):return [k+1 for k in range(10) if t>>k&1]
def mask(v):return sum(1<<(i-1) for i in v if i<10)
def rref(a):
 b=[]
 for v in a:
  for w in b:v=min(v,v^w)
  if v:b=sorted([min(w,w^v) for w in b]+[v],reverse=True)
 return tuple(b)
A0=rref([mask(q) for q in [[1,2,3,4,5,6,7,8,9,10],[1,3,5,7,9],[1,4,6,9,10],[3,7],[3,4,5,6],[3]]])
def span(a):
 out=[0]
 for v in a:out+=[v^w for w in out]
 return out
def tolev(x):
 q=0
 for i in thresholds(x):q^=(1<<i)-1
 return q
def prod(x,y):
 q=tolev(x)&tolev(y)
 return q^(q>>1)
def qspace(a):return rref(list(a)+[prod(x,y) for x,y in combinations(a,2)])
if __name__=='__main__':
 print([thresholds(x) for x in A0])
 print([thresholds(x) for x in qspace(A0)])
 print([thresholds(x) for x in rref([*A0,mask([3,5]),mask([7,8])])])
