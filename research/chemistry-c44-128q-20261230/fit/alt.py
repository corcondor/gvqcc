"""4554 angle set. Optimize once, then switch to the observed one-body assignment."""
import variable as var
from fit import *

var.target=3.914898005
x,d=var.improve(x0,np.zeros(len(D)),220,1.e-5,dstep=1.4)
save44(x,'startnews0')
palt=order0.copy()
palt[[7,55,39,23]]=order0[[23,7,55,39]]
var.order0=palt
for i,(n,eps,ridge) in enumerate([(240,5.e-6,.005),(230,3.e-6,.007),(240,1.e-6,.006)]):
    x,d=var.improve(x,d,n,eps,ridge=ridge,astep=6,dstep=2.1,penalty=4.e6,goal=.01990)
    save44(x,'alte%d'%i)
