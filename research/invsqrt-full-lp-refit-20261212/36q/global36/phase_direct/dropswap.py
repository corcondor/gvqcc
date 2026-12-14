import sys, numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
exec(open('droplp.py').read().split("print('tol min'")[0])
j=int(sys.argv[1])
_,ui=np.unique(F[::31].T,axis=0,return_index=True)
need=0.33*58803290
best=[]
for n,f in enumerate(sorted(ui)):
    m=run(j,int(f))
    if isinstance(m,tuple): m=m[2]
    if m is None: m=-1e30
    best.append((m,int(f)))
    if m>-1e7: print('cand',f,tuple(D['meta'][f]),m,flush=True)
    if n%50==0: best.sort(reverse=True); print(n,'best',best[:3],flush=True)
best.sort(reverse=True); print('final',[(m,f,tuple(D['meta'][f])) for m,f in best[:10]],'need',need)
