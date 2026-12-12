"""Masked synthesis from a downstream carry. Original builder Syed Asad Ali.
Run next to fast.py with path36.kmb in the current directory.
"""
from fast import replay,add,solve,vec,xorlist,col,N,np
def mat(L):
 d={};ks=[]
 for i,x in enumerate(L):
  t=add(d,x,1<<i)
  if t!=None:ks.append(t)
 return d,ks
def rem(D,v):
 out=0
 while v:
  j=v.bit_length()
  if j in D:v^=D[j][0]
  else:t=1<<(j-1);out|=t;v^=t
 return out
def span(X):
 z=[0]
 for t in X:z+=[a^t for a in z]
 return z
def select(x,ix):
 a=np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype='u1')
 return col((a[ix//8]>>(ix%8))&1)
def enumerate_m(B,u,t):
 # Solve M=ab+c on u=1 with V=q26+uM, enumerating a and solving b,c.
 basis=mat([x&u for x in B])[0];cod={}
 def encode(z):
  z=rem(basis,z&u)
  add(cod,z,1<<len(cod))
  return solve(cod,z)
 pair=[[encode(x&y)for y in B]for x in B]
 target=encode(t)
 a=0;n=len(B)
 cols=[0]*n
 for code in range(1,1<<(n-1)):
  bit=(code&-code).bit_length()
  a^=1<<bit
  cols=[x^y for x,y in zip(cols,pair[bit])]
  r,K=mat(cols);k=solve(r,target)
  if k is None:continue
  p=xorlist(B,vec(a))
  for bb in span(K):
   b=k^bb
   v=p&xorlist(B,vec(b))
   c=solve(basis,(v^t)&u)
   assert c!=None
   yield vec(a),vec(b),vec(c)
def sample():
 cuts={}
 for i,_,_,_,_,q,*_ in replay(N,allzero=True):
  if i-24 in [19596,19640,19873,20116]:cuts[i-24]=q.copy()
  if i-24==20116:break
 A,B,C,D=cuts.values()
 V,U=B[30],B[15]
 Y=C[23];R=D[25]
 idx=[36,5,6,10,11,12,20,26,33,35,8,9,24,25]
 X=[A[i]for i in idx]
 u=A[11]^A[26]^A[24]
 tar=V^A[26]
 assert U==V^((A[35]^V)&(A[25]^A[11]^V))
 assert R==((A[5]^A[12])&(A[10]^A[33]))^A[5]^A[10]^A[33]
 assert Y==R^V^A[12]^A[20]^A[26]^A[35]^A[25]^A[33]^A[36]
 ix=np.arange(16,dtype=int)
 for roundno in range(500):
  B=[select(z,ix)for z in X]
  a,b,c=next(enumerate_m(B,select(u,ix),select(tar,ix)))
  x=map(lambda j:xorlist(X,j),[a,b,c])
  f,g,h=x;m=(f&g)^h
  err=(u&m)^tar
  if not err:break
  assert not select(err,ix)
  more=[]
  for _ in range(12):
   if not err:break
   i=(err&-err).bit_length()-1;more.append(i);err&=err-1
  print('counterexamples',*[i+1 for i in more])
  ix=np.array(sorted(set(list(ix)+more)),dtype=int)
 else:raise AssertionError
 print('iterations',roundno+1,'witnesses',len(ix),'full domain',N)
 print('M controls',*[tuple(idx[i]for i in p)for p in [a,b,c]])
 print('M support',m.bit_count(),'different from original K+q26',(m^cuts[19640][7]^A[26]).bit_count())
 print('V U Y R all exact on all-zero HMR path')
if __name__=='__main__':sample()
