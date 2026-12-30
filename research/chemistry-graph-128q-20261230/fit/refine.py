"""Reassess dormant coefficients after reloading the latest feasible point."""
from solve import *

def refine(n):
    x=load('boost6.npz')
    best=(f0-evalall(x)[0])*scale
    for k in range(n):
        x,best=improve(x,best,reg=.001,first=58,correct=68,rounds=2,
                       shift=.0008,ridge=.00016,open_tol=1.001 if k==0 else np.inf)
        save(x,'refined%d'%(k+1))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    refine(int(sys.argv[1]))
