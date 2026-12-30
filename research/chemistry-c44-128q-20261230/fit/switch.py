"""Re-optimize using the measured one-body matching at the start of each stage."""
import variable as vi
from variable import np, optimize, save44, evaluate, D
import sys

vi.target=3.914898005
idx=int(sys.argv[1])
u=np.load('step%d_2.npz'%idx)
x,d=u['x'],u['d']
for j,(n,eps,ridge) in enumerate([(270,1.e-6,.012),(290,4.e-7,.012)]):
    c={0:4.2e5,1:4.45e5,3:3.4e6,5:5.5e6}[idx]
    current=vi.geom(d)[-1]
    x,d=optimize(x,d,c,n,eps,ridge=ridge,astep=6,dstep=1.8,mu=3.,goal=.019982,perm=current)
    info=evaluate(x)[4]
    save44(x,'switch%d_%d'%(idx,j))
    np.savez('s%d_%d'%(idx,j),x=x,d=d)
    print('result',idx,j,info,405*12367*info['le'],flush=True)
