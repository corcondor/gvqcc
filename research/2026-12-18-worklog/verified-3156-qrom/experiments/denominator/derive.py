import sys
root=sys.argv[1];sys.path.insert(0,sys.argv[2])
sys.argv=['x',root,'out.kmb']
from joint_steps10 import *
import json
X0,D,z,_=cache();R,BR,P,F,C=source(X0,D)
bits=[sum(((X0[1+j]>>i)&1)<<(4-j) for j in range(5)) for i in range(X0[0].bit_count())]
X=X0[:8]+[sum(((z>>j)&1)<<i for i,j in enumerate(bits)) for z in high]+[D[3]]+[ev(j,[D[4],D[5],D[6]])for j in idx]
sg=labelS(X,D)
json.dump(dict(X=X,X0=X0,D=D,F=F,z=z,sg=sg,order=order,M=M,I=I,O=O,high=high,truth=truth()),open('cache.json','w'))
for i,j,k in truth():print('%02d'%i,format(i,'07b')[::-1],format(j,'07b')[::-1],'%02d'%j,k)
print('F',len(F),len(basis(F+list(sg.values()))),len(basis(F+X)))
print(order)
# Optional witnesses for the external-rank and prior controls checks.
A=rpoints()[17678]
v=np.zeros(N,dtype=np.uint64)
for i,x in enumerate(A):
 v|=np.unpackbits(np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little')[:N].astype(np.uint64)<<i
np.save('v.npy',v)
import extras
