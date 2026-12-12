"""Refit changed word dictionaries at the official one-body threshold."""
from pathlib import Path
import sys,json,os
import numpy as np
from scipy import linalg as la
from scipy.optimize import minimize
from variational import Model,Chart
from active_release import run as active
def solve(src,ref,base,beta,out,iters=230):
    os.environ['ANGLE_BETA']=str(int(beta))
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    m=Model(src,ref);z=np.load(base);w=z['W'];y=m.L@w;d=z['H2_I']-w.sum(1)
    def metrics(y,d):
        return [float(1000*np.sqrt(m.one(y,d)[0])),float(1000*np.sqrt(m.two(y)[0]))]
    print('start',metrics(y,d),flush=True);hist=[]
    for j in range(4):
        path=out/'start.npz';m.save(path,y,d)
        try:
            active(m,path,19.9999999,out/'active',iters,margin=3e-7)
            break
        except RuntimeError as ex:
            print(str(ex),flush=True)
        chart=Chart(m,y,d);zero=np.zeros(y.size+d.size);rho=2500
        def obj(v):
            yy,dd=chart.decode(v);s,gy,gd,gap=m.one(yy,dd);f,g=m.two(yy);vi=s-.019998**2;pen=max(vi,0);a=2*rho*pen+.012
            return 1e6*(f+.012*vi+rho*pen*pen),1e6*chart.grad(g+a*gy,a*gd)
        opt=minimize(obj,zero,jac=True,method='L-BFGS-B',options=dict(maxiter=120,maxls=30,ftol=1e-14))
        y,d=chart.decode(opt.x)
        hist.append(metrics(y,d))
        print(hist[-1],flush=True)
        if len(hist)>=2 and max(abs(a-b) for a,b in zip(hist[-1],hist[-2]))<2e-8:
            break
    (out/'preparation.json').write_text(json.dumps(hist))
if __name__=='__main__':solve(*sys.argv[1:5],sys.argv[5],int(sys.argv[6]) if len(sys.argv)>6 else 230)
