"""Further change the nonzero weights after the 20-step checkpoint."""
from solve import *

def expand(n):
    x=load('result.npz')
    best=(f0-evalall(x)[0])*scale
    for k in range(n):
        x,best=improve(x,best,reg=.00055,first=58,correct=68,rounds=2,
                       shift=.0008,ridge=.00016,open_tol=1.001 if k%3==0 else np.inf)
        save(x,'boost%d'%(k+1))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    expand(int(sys.argv[1]))
