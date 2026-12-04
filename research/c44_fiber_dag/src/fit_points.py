"""Choose legal group-local row replacements by conditional rank-44 PSD residual."""
import argparse, json
from pathlib import Path
import sys
import numpy as np
import scipy.linalg as la

def main():
    parser=argparse.ArgumentParser()
    for name in ('parent','donor_words','domains','reference','verifiers','output'):
        parser.add_argument('--'+name.replace('_','-'), dest=name, required=True, type=Path)
    parser.add_argument('--count',type=int,default=4)
    parser.add_argument('--control',action='store_true')
    args=parser.parse_args()
    sys.path.insert(0,str(args.verifiers))
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
    z=dict(np.load(args.parent)); ref=np.load(args.reference); F=ref['F']; h0=ref['h0']
    words=z['angle_words'].copy(); edges=z['tree_edges']; rr,b,c=z['W'].shape
    ii,jj=np.tril_indices(76); weights=np.where(ii==jj,1,np.sqrt(2.0))
    def project(w):
        u=reconstruct_u_vectors(w/64,edges)
        return (u[:,ii]*u[:,jj]*weights).T.copy()
    donors=json.loads(args.domains.read_text())['extra']
    dw=np.load(args.donor_words)['words'][donors]
    D=project(dw)
    P=[project(words[76+r*b:76+(r+1)*b]) for r in range(rr)]
    X=[p@w for p,w in zip(P,z['W'])]; W=z['W'].copy()
    old_contraction=np.concatenate(X,axis=1)@(z['H2_I']-W.sum(1)).ravel()
    R=F-sum(x@x.T for x in X)
    def eigfit(a):
        ev,V=la.eigh((a+a.T)*.5,subset_by_index=[len(a)-c,len(a)-1],check_finite=False)
        ev=np.maximum(ev,0); return float(ev@ev),V*np.sqrt(ev)
    selected=[]; used=set(); hist=[]; first=None
    for sweep in range(5):
        for r in range(rr):
            T=R+X[r]@X[r].T
            Q,L=la.qr(P[r],mode='economic',check_finite=False)
            K=Q.T@T@Q
            base,Y=eigfit(K); best=(base,None,None,Q@Y)
            if sweep==0 and r in (0,2,4,6) and len(selected)<args.count and not args.control:
                # Normals to the remaining 126 columns in the current span.
                J=la.solve_triangular(L.T,np.eye(b),lower=True,check_finite=False)
                J/=np.sqrt(np.sum(J*J,axis=0))
                ix=np.argsort(np.sum((J.T@Y)**2,axis=1))[:8]
                components=Q.T@D; Z=D-Q@components
                norm=np.linalg.norm(Z,axis=0); Z/=np.maximum(norm,1e-14)
                coupling=Q.T@(T@Z); zz=np.sum(Z*(T@Z),axis=0)
                for a in ix:
                    normal=J[:,a]; keep=la.null_space(normal[None,:])
                    t0=keep.T@K@keep
                    for d in range(len(donors)):
                        if d in used:continue
                        alpha=float(normal@components[:,d]); beta=float(norm[d])
                        length=np.hypot(alpha,beta)
                        if length<1e-12:continue
                        alpha/=length; beta/=length
                        g=alpha*(K@normal)+beta*coupling[:,d]
                        cc=alpha**2*(normal@K@normal)+2*alpha*beta*(normal@coupling[:,d])+beta**2*zz[d]
                        A=np.empty((b,b));A[:-1,:-1]=t0;A[:-1,-1]=A[-1,:-1]=keep.T@g;A[-1,-1]=cc
                        gain,coef=eigfit(A)
                        if gain>best[0]+1e-10:
                            V=np.column_stack((Q@keep,alpha*(Q@normal)+beta*Z[:,d]))
                            best=(gain,int(a),int(d),V@coef)
                if best[1] is not None:
                    _,a,d,_=best
                    words[76+r*b+a]=dw[d]
                    P[r][:,a]=D[:,d]
                    selected.append(dict(address=76+r*b+a,group=r,donor=donors[d],conditional_gain=best[0]-base))
                    used.add(d)
            newX=best[3]; W[r]=la.lstsq(P[r],newX,cond=1e-10,check_finite=False)[0];X[r]=P[r]@W[r];R=T-X[r]@X[r].T
        XX=np.concatenate(X,axis=1); true=1000*la.norm(F-XX@XX.T)
        hist.append(float(true)); print('sweep',sweep,'e2',true,'edits',selected,flush=True)
    Doff=la.lstsq(XX,old_contraction,cond=1e-9,check_finite=False)[0].reshape(rr,c)
    u=reconstruct_u_vectors(words/64,edges); zout=z|dict(U=u[76:].reshape(rr,b,76),W=W,H2_I=W.sum(1)+Doff,angle_words=words)
    args.output.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(args.output/'submission.npz',**zout)
    (args.output/'row_edits.json').write_text(json.dumps(dict(selected=selected,e2_history_mha=hist),indent=2)+'\n')
if __name__=='__main__':main()
