"""Equalize cycle margins per changed matrix entry at the final feasible point."""
from full import *
from exchange import graph
import sys

def finish(src,dst):
    x=load(src)
    free[:,:127]=x[:,:127]!=0
    target=targ.copy()
    # For a cycle on l rows the objective difference uses 2*l entries.
    for k,i in enumerate(active):
        target[3+k]=-2*len(cycles()[i][0])*6.6e-8
    assert eigset==[60,61]
    target[-1]=-2.e-9
    y,gain,info,_,c,ok=retract(x,nt=16,target=target)
    F=evalall(x)[0]
    extra=gain-(f0-F)*scale
    print("additional modeled gain",extra,"total",gain,"constraints",c,flush=True)
    assert ok and extra>0
    _,T,p=assign(ho(y))
    u,_,low=graph(abs(V@T)[:,p])
    assert min(g/(2*len(t)*u) for t,g,_ in low)>5.e-8
    save(y,dst)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    finish(*sys.argv[1:])
