from observe import *
class Base:
 def __init__(self,k):
  G,M,S,R=data(k);h=len(G)-17
  ex=[i for i in range(16)if rank([(rx(x,i)^rx(x,0))&C for x in G])>1]
  self.ex=ex;self.good=good=[i for i in range(16)if i not in ex]
  self.M=M;self.h=h;self.G=G;self.S=S
  self.X=X=[v for p in M[h:]for v in p[1:3]]
  self.A=A=[sum((((x>>i)^x)&1)<<j for j,i in enumerate(good[1:])) for x in X]
  self.Y=Y=[express(bs(span(S[h:])),s)for s in S[h:]]
  self.E=E=[XX(a<<(12*b) for b in ids(y)) for a,y in zip(A,[v for y in Y for v in (y,y)])]
  self.H=[rx(x,0)for x in X]
  self.k=k
if __name__=='__main__':
 for k in banks:
  p=Base(k)
  E,H,A,Y=p.E,p.H,p.A,p.Y
  print(k,len(E),rank(E),rank(H),rank(A),len(set(A)),Counter(A).most_common(6),'A===',len([1 for i in range(0,len(A),2)if rank(A[i:i+2])<2]),'Yuniq',len(set(Y)), 'dY',Counter([(Y[i]^Y[i-1]).bit_count()for i in range(1,len(Y))]))
  if k==2:print('E',[(hex(a),hex(b),hex(y))for a,b,y in zip(A[::2],A[1::2],Y)][:20])
