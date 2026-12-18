from life import *
import numpy as np
v=np.array([x for _,x in json.load(open("external.json"))],dtype=np.uint64)
T=[1,27,21,7,9,30,34,13,17]
w=sum(((v>>j)&1)<<i for i,j in enumerate(T))
r=np.unique(w);print('states',len(r))
vals=[sum(int(y>>j&1)<<i for i,y in enumerate(r)) for j in range(9)]
q=[(1<<len(r))-1]+vals
def prev(V):
 x=q[8];y=q[9]
 a=q[3]^q[5];b=q[4]^q[2]
 f=y&a;g=(y^x)&b;h=x&(q[4]^q[5]^g^f)
 B=[V[5]^f^h,V[4]^g^h,a,b,q[1],q[6],q[7],x,y]
 return B
for n,gs0 in enumerate(gs):
 V=q[:8]
 for a,b,c in gs0:V.append(ev(a,V)&ev(b,V)^ev(c,V))
 B=prev(V);A=V+q[8:]+[B[0],B[1],q[9]&B[2]]
 print(n,rank(A),len(A),rank(B),rank(quad(A)))
 with open('A%d'%n,'w')as fp:
  for x in A:print(*(x>>i&((1<<64)-1)for i in range(0,384,64)),file=fp)
