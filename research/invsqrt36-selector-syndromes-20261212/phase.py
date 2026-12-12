"""Factor the final measurement sign into two fixed products, one new product and CCZ.
Original InvSqrt circuit by Syed Asad Ali. All tests are on 768 reachable words.
"""
from place import *
from screen import mat
def kernel(V,t,d):
 M=mat(tuple(V),d)
 assert rem(M,t)==0 and rem(mat(tuple(V),d-1),t)!=0
 K=basis([rem(M,t&x) for x in V])[1]
 assert K[0]==1
 return K[1:]
def cubic(U,t):
 H=kernel(U,t,3);a=mat(tuple(U),2)
 u=rem(a,t)
 P=[lin(U,h) for h in H]
 # For a fixed first control x, the map from a pair y,z to xyz is
 # alternating modulo D2. A linear image test prunes impossible x.
 W=span(H)
 F=[(i,j)for i,j in combinations(range(len(H)),2)]
 A=[[rem(a,v&P[i]&P[j])for v in P]for i,j in F]
 for i in range(1,len(W)):
  z=[lin(row,i)for row in A]
  if solve(basis(z)[0],u)==None:continue
  Z=[[0]*len(P)for _ in P]
  for (j,k),c in zip(F,z):Z[j][k]=Z[k][j]=c
  for j in range(1,len(W)):
   if not i<j<i^j:continue
   k=solve(basis([lin(row,j)for row in Z])[0],u)
   if k==None:continue
   r=[W[i],W[j],W[k]]
   assert rem(a,t^reduce(int.__and__,(lin(U,x)for x in r)))==0
   return r
def fit():
 pre,q,vals,post,m=place(json.loads(Path('paths.json').read_text())[293],1925)
 t=vals.pop()
 print('wire order',q[1:-1])
 for a,b in [(8,16),(32,32792)]:
  print('degree',next(d for d in range(2,7) if not rem(mat(tuple(vals),d),t)),'product',inds(a),inds(b))
  vals.append(lin(vals,a)&lin(vals,b))
 H=kernel(vals,t,4)
 M=mat(tuple(vals),3)
 V=[lin(vals,k) for k in H]
 # The next single-wire control immediately after the two old pairs.
 a=1<<6
 assert solve(basis(H)[0],a)!=None
 x=lin(vals,a)
 R=rem(M,t)
 # Only the four top-degree factors contribute modulo D3.
 test=[[rem(M,x&w&y&z) for w in V]for y,z in combinations(V,2)]
 n=0
 for i,b in enumerate(span(H)):
  if not a<b<a^b:continue
  if solve(basis([lin(z,i)for z in test])[0],R)==None:continue
  n+=1
  D=x&lin(vals,b)
  r=cubic(vals+[D],t)
  if r:
   print('K4 dimension modulo constants',len(H),'planes passed before or at first solution',n)
   print('product',a,b,'CCZ',r)
   V=vals+[D]
   print('residual quadratic',inds(solve(basis(quad(V))[0],t^reduce(int.__and__,(lin(V,k) for k in r)))))
   return [a,b]+r
 raise ValueError
if __name__=='__main__':
 a,b,e,f,g=fit()
 # AB -> A(B+A) = AB+A. Change the last CCZ control to compensate.
 assert g>>17==1 and e>>17==f>>17==0
 result=[a,b^a,e,f,g^a]
 print('affine equivalent used in KMB',result)
 assert result==[64,119388,8320,99064,132000]
