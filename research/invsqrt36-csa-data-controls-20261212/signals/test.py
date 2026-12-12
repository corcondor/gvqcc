from high import *
import subprocess
def normData(D,C):
 return [([w^(c if w&-c else 0)for w in x],[w^(c if w&-c else 0)for w in y])for c,(x,y)in zip(C,D)]
def run():
 W=(682,409,120,7,1023);V=sorted({canon(W+(v,))for v in range(1024)if rem(basis(W)[0],v)});print('two products also q23',len(V),flush=True)
 t,I,Q,C=cuts()
 for k in (2,):
  q,D=data(t,I,Q,C,k)
  V=[v for v in V if feasible(q,normData(D,C),v)]
  print(k,len(V),flush=True)
 print(V,flush=True)
 Ctest(V)
def Ctest(V):
 t,I,Q,C=cuts()
 for k in (4,5):
  q,D=data(t,I,Q,C,k);D=normData(D,C)
  z=15 if k==4 else 22
  X=Q[z]
  U=[X[i]for i in q]
  for t1 in [X[j]for j in XQ+[15]if j not in [1,27]+q]:
   if rem(basis(U+C)[0],t1):U.append(t1)
  assert len(U)==21
  assert len(trim([u&C[9]for u in U]+[C[9]]))==21
  assert not ((X[1]|X[27])&sum(C[:10]))
  assert len(trim(C+U+[X[1]]))==len(trim(C+X))==32
  src=f"{len(V)} {1<<len(V[0])}\n"+''.join(' '.join(map(str,span(w)))+'\n'for w in V)
  for c in C[:10]:
   A=[(v&c)^(c if v&c&-c else 0)for v in U]
   K=basis(A)[1];M=basis([sum(((r>>j)&1)<<i for i,r in enumerate(K))for j in range(len(A))])[1]
   src+=str(len(M))+' '+' '.join(map(str,M))+'\n'
  subprocess.run(['./solve','raw'+str(k)+'.txt'],input=src,text=True,check=True)
if __name__=="__main__":run()
