"""Joint dual certificates for multiple cross-group exchanges.

For moved atoms i, u_i is a normalized dual of original dictionary column i.
If i is in new group g and v_i is orthogonal to that group's complete primal
span, the symmetric witness Z_i=u_i v_i^T+v_i u_i^T annihilates every block
Gram model (any real symmetric group coefficients). Optimizing their linear
combination uses a small Gram solve rather than maximizing individual bounds.
Only the sum outside the global orbital span is added as orthogonal energy.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed

def screen(parent,reference,proposals,output):
    with np.load(parent) as z:
        r,b,_=z['W'].shape
        D=packed(z['angle_words'][76:],z['tree_edges'])
    q,R=la.qr(D,mode='economic',check_finite=False)
    F=np.load(reference)['F'];B=q.T@(F@q);base=la.norm(F-q@B@q.T)**2
    dual=la.solve_triangular(R.T,np.eye(r*b),lower=True,check_finite=False)
    dual/=la.norm(dual,axis=0)
    buf={};rows=[]
    for cand in json.loads(proposals.read_text())['results']:
        repl={}
        for i,j in cand['pairs']:
            i-=76;j-=76
            repl.setdefault(i//b,[]).append((i,j))
            repl.setdefault(j//b,[]).append((j,i))
        us=[];vs=[]
        for group,changed in repl.items():
            key=group,tuple(sorted(changed))
            if key not in buf:
                orig=np.arange(group*b,(group+1)*b)
                rem,add=np.array(changed).T
                orig[rem-group*b]=add
                v,_=la.qr(R[:,orig],mode='economic',check_finite=False)
                u=dual[:,add];bu=B@u
                t=bu-v@(v.T@bu)
                h=u-v@(v.T@u)
                a=(h*t).sum(axis=0)/(1+(h*h).sum(axis=0))
                t=t-h*a
                # The normalized vector v maximizes a single witness Rayleigh quotient.
                t/=la.norm(t,axis=0)
                buf[key]=(u,t)
            u,t=buf[key];us.append(u);vs.append(t)
        u=np.concatenate(us,axis=1);v=np.concatenate(vs,axis=1)
        uu=u.T@u;vv=v.T@v;uv=u.T@v
        H=2*(uu*vv+uv*uv.T)
        target=2*(v*(B@u)).sum(axis=0)
        # Even an approximate solution gives a dual Rayleigh-quotient bound.
        w=la.lstsq(H,target,cond=1e-11)[0];num=w@target
        energy=num*num/(w@H@w)
        rows.append(dict(d=cand['d'],mask=cand['control'],bias=cand['bias'],
                         count=len(target),dual_gram_min_eigenvalue=float(la.eigvalsh(H)[0]),
                         lower_bound_mha=float(1000*np.sqrt(base+energy))))
    out=dict(float64=True,cases=len(rows),eliminated=sum(row['lower_bound_mha']>20 for row in rows),
             range=[min(v['lower_bound_mha'] for v in rows),max(v['lower_bound_mha'] for v in rows)],
             results=rows)
    output.write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='results'})
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['parent','ref','proposals','out']:p.add_argument(n,type=Path)
    a=p.parse_args();screen(a.parent,a.ref,a.proposals,a.out)
