from place import *
from phase import kernel,cubic,mat
def read(p):return json.loads(Path(p+'.json').read_text())
P=read('paths')
Mixed=read('xor_second')
A=[x[0] for x in read('frontier') if x[-1]in [1.625,1.75]]
M=[x['index']for x in read('xor_bounds') if x['lower']<2]
def deg(U,y):
 for d in range(1,8):
  if not rem(mat(tuple(U),d),y):return d
def coordinates(U,V):return [inds(solve(basis(U)[0],y))for y in V]
def scan(i):
 T=values(P[i])
 U=closure(Y0,T)
 print(i,'close',len(U),end=' ')
 for j in [8,4,1]:
  d=deg(U,T[j]);print((j,d,len(U)),end=' ')
  U=closure(trim(U+[T[j]]),T)
 print(len(U),flush=True)
if __name__=='__main__':
 print('frontier',A,'mixed',M)
 for i in A:scan(i)
 for i in [25,31,126,357,794,840,842,846]:
  V=values(P[i]);U=closure(Y0,V)
  print('X',i,coordinates(V,U[11:]),'stmt',P[i][3:])
  for j in (8,4,1):
   print(j,deg(U,V[j]),end=' / ')
   old=len(U);U=closure(trim(U+[V[j]]),V)
   print(coordinates(V,U[old:]))
