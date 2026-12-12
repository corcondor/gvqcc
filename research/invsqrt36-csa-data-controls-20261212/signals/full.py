from high import *
from itertools import product
W=(7,40,80,155,258,537)
edges=list(combinations(range(5),2))
def solve(G,t):
 x=0
 while t:
  if t.bit_length()not in G:return
  u,v=G[t.bit_length()];t^=u;x^=v
 return x
def words():
 k=4
 for s in open('test.log'):
  u=s.split()
  if u and u[0]=='solution':yield k,list(map(int,u[2])),list(map(int,u[4:]))+[0]
  if u and u[0]=='tapes':k+=1
def exact(k,seq,A,C,X,Qp=False):
 q=[[12,15,16,21,26],[15,18,20,34,35]][k-4]
 R=[xor(C,v)for v in W]+[sym.ALL]
 for i in range(7):
  a,b=[q[j]for j in edges[seq[i]]]
  D=X[a]^X[b];g=sum((D&c)for u,c in zip(A,C)if u>>i&1)
  def finds():
   for v in span(W):
    z=xor(C,v)
    if (g&~z)!=0:continue
    T=[z&w if j not in FQ+[23]else 0 for j,w in enumerate(X)]+[z&D]+[z&w for w in R]
    if Qp:T+=C
    y=solve(basis(T)[0],g)
    if y!=None:yield v,y
  r=sorted(finds(),key=lambda t:t[1].bit_count())
  if not r:
   if not Qp:print('missing',i)
   return
  v,y=r[0];yield a,b,v,inds(y),len(r)
  X[a]^=g;X[b]^=g
def probe():
 t,I,Q,C=cuts()
 for k,seq,A in words():
  X=Q[[15,22][k-4]]
  B=list(exact(k,seq,A,C,X.copy()))
  Y=list(exact(k,seq,A,C,X.copy(),True))
  print(k,seq,len(B),len(Y),B if len(B)==7 else Y)
if __name__=='__main__':probe()
