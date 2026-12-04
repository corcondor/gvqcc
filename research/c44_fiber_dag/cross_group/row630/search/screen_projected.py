"""Score rank-preserving refits of group coefficients against all singleton dictionaries."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from affine_regroup import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def run(src,reference,modes,out):
    z=np.load(src);W=z['W'];r,b,c=W.shape;aw=z['angle_words'];edge=z['tree_edges'];F=np.load(reference)['F']
    D=packed(reconstruct_u_vectors(aw[76:]/64,edge)).reshape(len(F),r,b).transpose(1,0,2)
    X=D@W;xx=np.concatenate(list(X),axis=1);E=xx@xx.T-F;f0=np.sum(E*E)
    masks=json.loads(modes.read_text())['top'];ranking=[]
    for g in range(r):
        ids=[i for i,t in enumerate(masks) if t['g']==g]
        q,R=la.qr(D[g],mode='economic',check_finite=False);dual=q@la.solve_triangular(R.T,np.eye(b),lower=True);dual/=la.norm(dual,axis=0)
        target=X[g]@X[g].T-E;Qtarget=q.T@target;B=Qtarget@q;etarget=np.sum(target*target)
        qqq=la.eigvalsh(B,subset_by_index=(b-c,b-1),check_finite=False)
        before=np.sqrt(etarget-np.sum(np.maximum(qqq,0)**2))*1000
        for ii in ids:
            rec=masks[ii];addr=rec['address'];i=addr-76-b*g;w=aw[addr]^np.array([(int(rec['mask'],16)>>(7*k))&127 for k in range(75)])
            donor=packed(reconstruct_u_vectors(w[None]/64,edge))[:,0];coef=q.T@donor;u=donor-q@coef;rho=la.norm(u)
            if rho<1e-12:continue
            u/=rho;cc=q.T@dual[:,i];alpha=cc@coef;v=(alpha*dual[:,i]+rho*u)/np.hypot(alpha,rho);delta=v-dual[:,i]
            # New basis Q+(v-e)e^T Q for e=normalized dual_i. The
            # coordinates of Q retain all 126 common directions.
            qt=Qtarget@delta
            bnew=B+np.outer(qt,cc)+np.outer(cc,qt)+(delta@target@delta)*np.outer(cc,cc)
            lam=la.eigvalsh(bnew,subset_by_index=(b-c,b-1),check_finite=False)
            fnew=etarget-np.sum(np.maximum(lam,0)**2);score=float(np.sqrt(fnew)*1000)
            ranking.append(dict(index=ii,address=addr,conditional_e2=score,conditional_parent=before,recipes=rec['recipes']))
    ranking.sort(key=lambda t:t['conditional_e2']);out.write_text(json.dumps(ranking,indent=2));print(ranking[:8],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['source','reference','modes','out']:p.add_argument(k,type=Path)
    a=p.parse_args();run(a.source,a.reference,a.modes,a.out)
