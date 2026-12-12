"""Reachable truth columns for the three-row interface of path36."""
from proto import *
from extract import points
tape=raw[23:]
a=np.load(__import__('os').environ.get('LOW_NPZ','low.npz'));cnt=a['cnt']
assert cnt.sum()==N and len(cnt)==2304
cs={k:pack(x)for k,x in zip(points,a['arr'])}
A,B,X,D,E,Y,Z,C,J,NX=cs.values()
W=A[36]
L,K,V,U=B[14],X[8],X[23],X[15]
Y0,Y1,Y2=Y[23],Y[8],Y[30]
H=C[24];T=J[8];R=J[25]
def xs(*args):return xorlist(A,args)
qa=[36,5,6,10,11,12,20,26,31,33,35]
xo=[A[k] for k in qa if k!=31]
xn=[A[k] for k in qa if k not in (11,31)]
Z31=D[31]^A[11]
Ch=Z31^Y1
co=xn+[R,T,Ch];ms=xo+[R,T,Ch]
assert T==A[20]^((A[5]^A[12]^A[20]^A[33])&(A[20]^R))
assert Y1==(A[5]^A[10])&(A[5]^A[33])^xorlist(ms,[3,6,7,8,9,10,11])^Z31
assert Y2==Y1^((A[35]^Y1)&(Ch^A[6]))
assert J[31]==Ch^A[35]^A[5]^T
