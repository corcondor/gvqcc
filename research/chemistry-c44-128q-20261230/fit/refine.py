"""Simultaneously vary the one-body contraction and the rank-44 Gram factors."""
import variable as vi
from variable import np, optimize, save44, evaluate, D
import sys

vi.target=3.914898005
idx=int(sys.argv[1])
x=np.load('path%d.npy'%(3 if idx<3 else 6))
d=np.zeros(len(D))
for j,(n,eps,ridge) in enumerate([(290,4.e-6,.008),(380,8.e-7,.008),(400,2.e-7,.016)]):
    c=[3.6e5,5.e5,7.e5,2.3e6,4.e6,1.e7][idx]
    x,d=optimize(x,d,c,n,eps,ridge=ridge,astep=6,dstep=1.8,mu=2.,goal=.019945,perm=vi.order0)
    info=evaluate(x)[4]
    save44(x,'joint%d_%d'%(idx,j))
    np.savez('step%d_%d'%(idx,j),x=x,d=d)
    print('result',idx,j,info,405*12367*info['le'],flush=True)
