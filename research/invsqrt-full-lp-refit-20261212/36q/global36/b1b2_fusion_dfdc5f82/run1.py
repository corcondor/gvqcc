import sys; sys.path.insert(0,'.')
from mcsearch import *
def f(q33,q12,q20,q8,q24): return 29+q33+4*q24+(1+2*q8)*(q12+2*q20)+5*q8
def tt(fn,n,nb):
    N=1<<n
    outs=[0]*nb
    for k in range(N):
        bits=[(k>>i)&1 for i in range(n)]
        val=fn(*bits)
        for b in range(nb):
            if (val>>b)&1: outs[b]|=1<<k
    return outs
import sys as _s
if __name__=="__main__":
  mode=sys.argv[1]; nb=int(sys.argv[2]); maxand=int(sys.argv[3])
  cs=[int(c) for c in sys.argv[4].split(',')]
  for c in cs:
      if mode=='f5':
          T=tt(lambda *s: (f(*s)+c)%64,5,nb); n=5
      else:  # f+q0+c, 6 vars
          T=tt(lambda a,b_,c_,d,e,q0: (f(a,b_,c_,d,e)+q0+c)%64,6,nb); n=6
      print('== mode',mode,'bits',nb,'c',c, flush=True)
      s=search(T,n,maxand)
      print('  solutions:',len(s), s[:1], flush=True)
