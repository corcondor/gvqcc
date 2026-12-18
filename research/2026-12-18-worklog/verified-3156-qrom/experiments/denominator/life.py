from cols import *
import json
def basis(vs):
 return [v for v,m in reduction(vs)[0].values()]
def canonical(X):
 B=sorted(basis(X),reverse=True)
 for j in range(1,len(B)):
  for i in range(j):
   if B[i]>>(B[j].bit_length()-1)&1:B[i]^=B[j]
 return tuple(B)
def inside(B,v):return solve(reduction(B)[0],v)!=None
def inst(gates):
 V=X[:8]
 for a,b,c in gates:V.append((ev(a,V)&ev(b,V))^ev(c,V))
 return V
def norm(j,a,b,c):
 return (a&~1,b&~1,(c^(b if a&1 else 0)^(a if b&1 else 0)^(1<<j))&~1)
def back(gates):
 E=canonical([64,128,8192,16384,32768,65536]);out=[]
 for j in range(16,7,-1):
  a,b,u=norm(j,*gates[j-8]);assert E[0]>>j==1
  h=E[0]^u
  C=canonical(list(E[1:])+[a,b])
  B=canonical(list(C)+[h]);out.append((a,b,u,list(B),list(E)))
  E=B
 return out[::-1]
gs=json.load(open('sol_gates.json'))
if __name__=='__main__':
 for gate in gs:
  V=inst(gate)
  print('F',rank(F+V)-rank(F),[(i,rank(F+V[:i+1])-rank(F+V[:i]))for i in range(8,17)])
  for a,b,u,p,e in back(gate):
   print(a,b,u,len(p),len(e),rank(e+[a,b])-len(e),p)
