"""Necessary-condition screen for fixed-angle DFTHC refitting (not official verifier)."""
import numpy as np, json, pathlib, hashlib
from scipy.linalg import qr
P=pathlib.Path(__file__).resolve().parent/'candidates'
N=76; i,j=np.tril_indices(N); scale=np.where(i==j,1.,np.sqrt(2.))
def vectors(d):
    w=d['angle_words'];u=np.zeros((len(w),N));u[:,0]=1
    for k,(a,b) in enumerate(d['tree_edges']):
        x=u[:,a].copy(); y=u[:,b].copy();t=w[:,k]*np.pi/64
        u[:,a]=np.cos(t)*x-np.sin(t)*y;u[:,b]=np.sin(t)*x+np.cos(t)*y
    return u/np.linalg.norm(u,axis=1)[:,None]
def proj(u):return (u[:,i]*u[:,j])*scale
base=dict(np.load(P/'base/dfthcsos/submission.npz')); U=vectors(base); V=proj(U[N:]); X=np.einsum('rbm,rbc->rcm',V.reshape(9,127,-1),base['W'],optimize=True).reshape(9*46,-1)
# G0=X^TX; any fixed-angle refit has G'=Y^TY with each row of Y in the new projector span.
# For P=QQ^T, ||G0-PG0P||_F^2=||Z^TZ||_F^2+2||Y^TZ||_F^2, Z=X(I-P),Y=XP.
res={}
for name in ['base/dfthcsos','weighted_candidate','central_compact_candidate']:
    d=dict(np.load(P/name/'submission.npz'));u=vectors(d);v=proj(u[N:]);
    # QR includes even numerically dependent columns; enlarging the allowed space is conservative.
    Q,R=qr(v.T,mode='economic',pivoting=False,check_finite=True)
    y=X@Q; z=X-y@Q.T
    zz=z@z.T; yy=y@y.T
    dist=float(np.sqrt(max(0,np.sum(zz*zz)+2*np.sum(zz*yy))))
    r={'angle_sha256':hashlib.sha256(d['angle_words'].tobytes()).hexdigest(),'changed_rows':int(np.any(d['angle_words']!=base['angle_words'],axis=1).sum()),'projector_columns':v.shape[0],'orthogonality_error':float(np.max(abs(Q.T@Q-np.eye(Q.shape[1])))),'span_reconstruction_residual':float(np.max(abs(v-(v@Q)@Q.T))),'baseline_gram_distance_lower_relaxed':dist,'reference_error2_lower_triangle':max(0,dist-0.02),'refit_rejected_at_20mHa':dist>0.040001,'min_qr_diagonal':float(abs(np.diag(R)).min())}
    res[name]=r;print(name,r,flush=True)
(pathlib.Path(__file__).parent/'refit_screen_receipt.json').write_text(json.dumps(res,indent=2)+'\n')
