"""Factor a cared Boolean response over a forest of depth 1/2 products."""
from index import gen
from research import *
import random,itertools,json
Y=gen(i0=12895);M=(1<<len(Y))-1
F=sum((v>>8)<<i for i,v in enumerate(Y))
X=[M]+[sum(((v>>j)&1)<<i for i,v in enumerate(Y))for j in range(8)]
L=[xorlist(X,vec(i))for i in range(512)]
pairs=list(itertools.combinations(range(1,9),2))
W=X+[X[a]&X[b]for a,b in pairs]
def solve_tree(fs):
 P=[M]
 for i,(l,a,b,c)in enumerate(fs):
  assert l<=i
  P.append(((P[l]^L[a])&L[b])^L[c])
 A={};K=[]
 for z,q in enumerate(P):
  for j,v in enumerate(W):
   k=add(A,q&v,1<<(37*z+j))
   if k is not None:K.append(k)
 x=solve(A,F)
 return len(A),x,K
def make(r,n,m):
 fs=[]
 for i in range(n):
  fs.append([0]+[r.randrange(1,256)*2 for _ in range(3)])
  if i<m:fs.append([len(fs)]+[r.randrange(1,256)*2 for _ in range(3)])
 return fs
def step():
 r=random.Random(3133452)
 U=[]
 for n,m in [(3,2),(4,1),(3,3),(4,2),(5,1),(5,2),(4,3),(6,1)]:
  Z=Counter()
  for i in range(800):
   fs=make(r,n,m);k,x,K=solve_tree(fs);Z[k]+=1
   if x!=None:U.append([fs,x,K])
  print(n,m,min(Z),max(Z),Z[191],len(U),flush=True)
 json.dump(U,open('candidates.json','w'))
if __name__=='__main__':step()
