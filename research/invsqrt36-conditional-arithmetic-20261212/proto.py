from fast import *
from itertools import combinations
def mat(X):
 D={};K=[]
 for i,v in enumerate(X):
  if (z:=add(D,v,1<<i))!=None:K.append(z)
 return D,K
def quad(B):return [u&v for i,u in enumerate(B)for v in B[i:]]
def span(L):
 B=[0]
 for x in L:B+=[u^x for u in B]
 return B
def members(mask):
 return np.flatnonzero(np.unpackbits(np.frombuffer(mask.to_bytes((mask.bit_length()+7)//8,'little'),dtype=np.uint8),bitorder='little'))
def rem(D,x):
 out=0
 while x:
  j=x.bit_length()
  if j in D:x^=D[j][0]
  else:t=1<<(j-1);out|=t;x^=t
 return out
def capture(n,positions):
 out={}
 for i,g,w,j,c,q,t,b,stack in replay(n,allzero=True):
  if i-24 in positions:out[i-24]=q.copy()
  if i-24>=max(positions):break
 return out
def to_np(vals,n):
 return np.array([np.unpackbits(np.frombuffer(x.to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little')[:n] for x in vals])
def numbers(vals,n):
 return to_np(vals,n).T@np.array([1<<k for k in range(len(vals))],dtype=np.int64)
def pack(q):return [col(x) for x in q]
def grab(n):
 cuts=capture(n,[15565,15695,15707,15751,15788,15974])
 q=cuts[15707]
 z=cuts[15565]
 W=q[36]
 r,y,p,s,a,j,G,A,c,e,flag=[q[k] for k in [2,11,20,8,24,19,9,15,7,14,23]]
 g=[z[i]for i in (6,5,10,26,24)]
 K=g[0]&g[1];F=cuts[15751][15]
 assert reduce(and_,g)==flag and G==s&flag and A==(a&(p^s^W))
 X=[W,r,y,p,s,a,c,e,A,G,j,flag]
 return X,g,K,F,q,cuts
