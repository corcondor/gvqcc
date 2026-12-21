from innerdual import *
from functools import cache
import pickle
@cache
def cached(k):
 return data(k)
def investigate(k):
 G,M,S,R=cached(k);T=M[len(G)-17:];o=S[len(G)-17:];ex=[x for x in range(16) if not domain(G)>>x&1]
 print(k,ex)
 for j,(pc,a,b,p,u,v)in enumerate(T):
  lo=lambda z:sum((rx(z,x)^rx(z,0)&C)%2<<x for x in range(16)if x not in ex)
  if rank([lo(a),lo(b)])<2 or j>=len(T)-4:
   print(j,hex(o[j]),f'{lo(a):04x}',f'{lo(b):04x}',rx(a,0).bit_count(),rx(b,0).bit_count(),[(rx(a,x)^rx(a,0)&C).bit_count()for x in ex],[(rx(b,x)^rx(b,0)&C).bit_count()for x in ex],list(ids(u>>91)),list(ids(v>>91)),sum(1 for g in o if g^o[j] in o))
if __name__=='__main__':
 for k in [2,3,4,6,8,12,9,10,13,14]:investigate(k)
