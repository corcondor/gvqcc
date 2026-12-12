"""Fit one adjustable Gram eigenvector and 43 unconstrained directions at a fixed group contraction."""
from pathlib import Path
import sys, json
import numpy as np
from scipy import linalg as la
from multigroup import Groups


def fit(src, reference, out, sweeps=120):
    out.mkdir(exist_ok=True,parents=True)
    z=dict(np.load(src))
    model=Groups(z,np.load(reference),z['angle_words'])
    old_offsets=z['H2_I']-z['W'].sum(1)
    contractions=(model.y@old_offsets[:,:,None])[:,:,0]
    directions=contractions/la.norm(contractions,axis=1)[:,None]
    strengths=la.norm(contractions,axis=1)**2/la.norm(old_offsets,axis=1)**2
    gauges=[]
    for off in old_offsets:
        unit=off/la.norm(off)
        gauges.append(np.column_stack((unit,la.null_space(unit[None]))))
    # In each group, the exact contraction lies in the direction of column 0.
    # Its strength is a free positive variable. For fixed strength, the remaining
    # 43 columns are the best PSD rank-43 approximation of a symmetric residual.
    model.y=np.stack([y@gauge for y,gauge in zip(model.y,gauges)])
    model.build()
    history=[]
    for sweep in range(sweeps+1):
        if sweep in [0,4,12,24,60,sweeps]:
            w=np.stack([la.solve_triangular(l,y@gauge.T) for l,y,gauge in zip(model.l,model.y,gauges)])
            offsets=np.stack([g[:,0]*la.norm(c)/np.sqrt(t) for c,g,t in zip(contractions,gauges,strengths)])
            defect=la.norm(((model.l@w)@offsets[:,:,None])[:,:,0]-contractions)
            assert defect<1e-8
            e2=model.dense()
            history.append(dict(sweep=sweep,e2_mha=e2,fixed_contraction_defect=float(defect),offset_norms=la.norm(offsets,axis=1).tolist()))
            print(sweep,e2,defect,flush=True)
            np.savez_compressed(out/'submission.npz',**dict(z,W=w,H2_I=w.sum(1)+offsets))
            (out/'history.json').write_text(json.dumps(history,indent=2))
        if sweep==sweeps:break
        for i,e in enumerate(directions):
            t0=strengths[i]
            target=model.a[i]-model.m[i]
            target=(target+target.T)*.5
            ee=np.outer(e,e)
            def solve(t):
                eig,vec=la.eigh(target-t*ee,subset_by_index=(model.b-model.c+1,model.b-1),check_finite=False)
                free=vec*np.sqrt(np.maximum(eig,0))
                y=np.column_stack((np.sqrt(t)*e,free))
                # Drop the constant norm of the target in this comparison.
                loss=t*t-2*t*(e@target@e)-np.maximum(eig,0)@np.maximum(eig,0)
                grad=2*(t-e@target@e+la.norm(free.T@e)**2)
                return loss,t,y,grad
            best=solve(t0)
            # The derivative can be very flat when e almost belongs to the top
            # eigen-subspace. Probe a geometric grid and interpolate the derivative.
            relative=.6 if sweep<10 else .22 if sweep<30 else .08
            sign=-1 if best[-1]>0 else 1
            t1=t0*np.exp(sign*relative)
            other=solve(t1)
            if best[-1]*other[-1]<0:
                t2=(t0*other[-1]-t1*best[-1])/(other[-1]-best[-1])
                best=min([best,other,solve(t2)],key=lambda item:item[0])
            else:best=min(best,other,key=lambda item:item[0])
            _,strengths[i],y,_=best
            model.update(i,y)


if __name__=='__main__':fit(*map(Path,sys.argv[1:4]),*(int(v) for v in sys.argv[4:]))
