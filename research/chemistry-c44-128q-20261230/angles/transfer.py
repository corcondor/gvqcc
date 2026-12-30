"""Optional C44 experiment. Generate physical coefficients, without synthesizing KMB."""
import hashlib, json, sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment as assignment
from scipy.optimize import minimize
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m

from sweep import (decode, digest, e2, inputs, matrix, pack, project, refine,
                   rotations, symmetric)

def binary_cost(base,target,edges,W,F):
    u=decode(base,edges).reshape(9,127,76)
    D=pack(u)
    X=W.transpose(0,2,1)@D
    U=X.reshape((-1,2926))
    E=U.T@U-F
    out=np.empty((9,127,75))
    for j in range(9):
        R=D[j]
        inv=np.linalg.inv(R@R.T)
        XW=W[j]@X[j]
        XE=XW@E
        XT=symmetric(XE-((XE@R.T)@inv)@R)
        x2=np.sum(XW*XW,axis=1)
        n=np.sum(W[j]*W[j],axis=1)
        w=base.reshape(9,127,75)[j]
        d=target.reshape(9,127,75)[j]-w
        f,t=rotations(u[j],w,edges)
        a=d[...,None]*np.pi/64
        v=u[j][:,None]+(np.cos(a)-1.)*f+np.sin(a)*t
        G=(v@u[j].T)**2
        coeff=G@inv
        h=coeff[np.arange(127),:,np.arange(127)]
        h=np.where(abs(h)>1.e-12,h,1.e-12)
        d2=np.maximum(0.,1.-np.einsum('btc,btc->bt',G,coeff))/h**2
        dg=np.einsum('btp,btp->bt',v@XT,v)/h
        out[j]=4*dg+2*d2*x2[:,None]+(d2*n[:,None])**2
    return out.reshape(-1,75)

def signed_near(source,tgt,edges):
    # Dynamic programming over sign flips on internal binary-tree wires.
    # State: desired output sign of predecessor. Fix final signs all equal.
    N=len(tgt)
    cost=np.zeros((N,76,2));cost[:,:,1]=1e6
    rr=np.arange(N)
    paths=[]
    for k in range(74,-1,-1):
        i,j=edges[k]
        inner=[]
        for p in [0,1]:
            options=[]
            for t in range(4):
                a,b=divmod(t,2)
                w=(((-1)**(a^b))*source[:,k]+64*(p^a))%128
                dw=np.abs((w-tgt[:,k]+64)%128-64)
                loss=(dw!=0).astype(float) +dw*.0001
                options.append(cost[:,i,a]+cost[:,j,b]+loss)
            inner.append(np.stack(options,axis=1))
        q=np.stack(inner,axis=1)
        cost[:,i]=np.min(q,axis=2)
        paths.append(np.argmin(q,axis=2))
    joint=np.zeros((N,76),dtype=int)
    joint[:,0]=np.argmin(cost[:,0],axis=1)
    result=np.zeros_like(tgt)
    for k,(i,j) in enumerate(edges):
        p=joint[:,i].copy()
        a,b=np.divmod(paths[74-k][rr,p],2)
        result[:,k]=(np.where(a==b,1,-1)*source[:,k]+64*(p^a))%128
        joint[:,i]=a
        joint[:,j]=b
    assert np.max(np.abs(abs(np.sum(decode(source,edges)*decode(result,edges),axis=1))-1))<1.e-12
    return result

def tr(x):return x.swapaxes(-1,-2)
def gram(x):return x@tr(x)

def contract(word,w,zeta,F,edges,oldgap,oldl,newgap,nrounds=250,alpha=0.):
  D,X=matrix(word,edges,w)
  Q,R=np.linalg.qr(tr(D))
  u=Q.transpose(1,0,2).reshape(2926,-1)
  H=(u.T@u).reshape(9,127,9,127).transpose(0,2,1,3).copy()
  T=tr(Q)@(F@Q)
  def G(d):return ((H@d[None])@tr(H)).sum(1)
  x0=R@w
  B=gram(x0)
  base=G(B)-T
  Rinv=np.linalg.inv(R)
  v0=(x0@zeta[:,:,None])
  z2=np.sum(zeta*zeta)+2*(newgap-oldgap)
  l1=oldl-m.lambda_h2(w,zeta)
  initial=e2(X,F)**2
  def retract(y):
    x=y[:,:127]; a=y[:,127]
    gamma=np.sqrt(z2/np.sum(a*a))
    a=a*gamma
    v=a[:,:,None]
    g=tr(v)@v
    r=(v0-x@v)/g
    b=x+r@tr(v)
    def adj(gb,ga):
        h=(gb@v)/g
        ax=gb-h@tr(v)
        aa=ga+(tr(gb)@r-tr(b+r@tr(v))@h)[:,:,0]
        return np.concatenate([ax,(gamma*(aa-(aa*a).sum()/z2*a))[:,None]],axis=1)
    return b,a,adj
  start=np.concatenate([x0,zeta[:,None]],axis=1)
  ev,O=np.linalg.eigh(tr(x0)@x0)
  cond=(ev[:,None,:]+.002)**(-.5)
  def pre(g):
    c=g[:,:127]@O
    return np.concatenate([(c*cond)@tr(O),g[:,127,None]*2],axis=1)
  def fun(y,report=False):
    b,a,adj=retract(start+pre(y.reshape(start.shape)))
    delta=gram(b)-B
    q=G(delta)
    energy=initial+np.sum((q+2*base)*delta)
    gb=4*((q+base)@b)
    ga=np.zeros_like(a)
    penalty=0.
    if alpha or report:
        W=Rinv@b
        bsum=W.sum(1)+a
        s=np.sqrt(W*W+1.e-11);t=np.sqrt(bsum*bsum+1.e-11)
        C=s.sum(1)+t
        penalty=.25*alpha*np.sum(C*C)
        grad=.5*alpha*C*bsum/t
        gb+=tr(Rinv)@(.5*alpha*C[:,None]*W/s+grad[:,None])
        ga+=grad
    if report:
        lam=l1+m.lambda_h2(W,a)
        return W,a,float(np.sqrt(energy)),np.sqrt(newgap*(2*lam-newgap))
    return 1.e8*(energy+penalty),1.e8*pre(adj(gb,ga)).ravel()
  ctr=0
  def cb(y):
    nonlocal ctr
    ctr+=1
    if ctr%50==0:print(ctr,fun(y,True)[2:],flush=True)
  result=minimize(fun,np.zeros(start.size),jac=True,method='L-BFGS-B',callback=cb,
       options=dict(maxiter=nrounds,maxcor=12,ftol=1.e-14,gtol=1.e-10))
  return fun(result.x,True)

def lower(o,edges,M,V,offset):
 X=matrix(o['word'],edges,o['W'])[1]
 a=o['Z'].ravel()
 T=X.reshape(-1,2926)
 U,s,Q=np.linalg.svd(T,full_matrices=False)
 U=U/s
 Q=symmetric(Q).reshape(-1,76**2)
 base=M-symmetric(a@T)
 def info(z):
  b=a+U@z
  H=base-(z@Q).reshape(76,76)
  e,R=np.linalg.eigh(H)
  p=assignment(-np.abs(V@R))[1]
  Y=V.T*e[p]@V-H
  gap=float(offset+abs(e).sum()-e.sum()+.5*np.sum(b*b))
  H2=m.lambda_h2(o['W'],b.reshape(9,44))
  lam=np.sqrt(gap*(2*(np.sum(abs(e))+H2)-gap))
  return b,e,R,p,Y,gap,lam
 x=np.zeros(len(a))
 b,e,R,p,Y,gap,lam=info(x)
 best=lam
 chosen=b.copy()
 print('init',np.linalg.norm(Y),gap,lam,flush=True)
 def objective(z,k):
  b,e,R,new,YY,gap,lam=info(z)
  Y=V.T*e[p]@V-base+(z@Q).reshape(76,76)
  ve=np.empty(76);ve[p]=(Y@V.T*V.T).sum(0)
  h=max(np.linalg.norm(Y)-.01999,0)
  v=(R*(1.-np.sign(e)))@R.T+k*h/np.linalg.norm(Y)*(Y-(R*ve)@R.T)
  return gap+.5*k*h*h,U.T@b+Q@v.ravel()
 for j,k in enumerate([1e5,1e6,1e7]):
  result=minimize(lambda z:objective(z,k),x,jac=True,method='L-BFGS-B',options=dict(maxiter=300,maxcor=10,ftol=1e-14))
  x=result.x
  b,e,R,q,Y,gap,lam=info(x)
  print('fit',k,np.linalg.norm(Y),gap,lam,np.sum(q!=p),flush=True)
  if np.linalg.norm(Y)<.02 and gap>3.914898 and lam<best:
   best=lam
   chosen=b.copy()


 # Eigenvalue crossings can change the verifier assignment. Rescore scaled steps.
 for scale in np.linspace(0.998,0.02,60):
  b,e,R,q,Y,gap,lam=info(scale*x)
  if np.linalg.norm(Y)<.02 and gap>3.914898 and lam<best:
   best=lam
   chosen=b.copy()
 return chosen.reshape(9,44)

def prepare(orig,edges,F,prior):
    if hashlib.sha256(prior.read_bytes()).hexdigest()!='b6008b245aeac1335a080a99cff29c5d69937fce252356990fb4272736dd596d':
        raise ValueError('prior must be the C44 4800 paid candidate')
    s=verify.load_inputs(prior)
    a=dict(np.load(prior))
    np.testing.assert_array_equal(edges,a['tree_edges'])
    B=a['angle_words']
    base=signed_near(B[76:],orig[76:],edges)
    r,err=refine(B[76:],edges,s.w,F,220)
    t=orig[76:]
    cost=binary_cost(base,t,edges,r,F)
    order=np.argsort(-np.where(base!=t,cost,-np.inf).ravel())
    return s,a,B,base,r,t,order

def optimize(orig,edges,F,prepared,first,goal):
    s,a,B,base,r,t,order=prepared
    a=a.copy()
    if not 0<first<=np.count_nonzero(base!=t): raise ValueError(first)
    word=t.copy()
    word.ravel()[order[:first]]=base.ravel()[order[:first]]
    assert np.count_nonzero(word!=t)==first
    X=matrix(base,edges,r)[1]
    D2,_=matrix(word,edges,r)
    Y,w=project(D2,X)
    Y=Y.reshape(-1,2926).T
    old=matrix(B[76:],edges,s.w)[1]
    target=old.reshape(-1,2926).T@s.W.ravel()
    a0=np.linalg.solve(Y.T@Y,Y.T@target).reshape(9,44)
    a0*=np.linalg.norm(s.W)/np.linalg.norm(a0)
    trial=np.vstack((B[:76],word))
    def measure(w,h):
        return m.evaluate_dfthc_angle_words(trial,w,h,s.S,s.beta_1,s.ref,brot=7,tree_edges=edges,energy_upper=s.energy_upper)
    before=measure(w,a0)
    print('initial',before,flush=True)
    projected=dict(a)
    projected.update(W=w,H2_I=a0+w.sum(1),angle_words=trial,U=decode(word,edges).reshape(9,127,76))
    np.savez_compressed(f'projected_{first}.npz',**projected)
    w,a1,e2val,lam=contract(word,w,a0,F,edges,before['E_gap'],before['Lambda'],goal,650,8.e-7)
    fixed=measure(w,a1)
    print('fixed',fixed,flush=True)
    M=(s.ref['oei']-.5*np.einsum('prrq->pq',s.ref['tei'])-.5*s.ref['electrons']*s.S+s.beta_1*np.eye(76))
    V=decode(B[:76],edges)
    off=s.energy_upper-s.ref['ecore']+s.ref['electrons']*s.beta_1
    a2=lower(dict(word=word,W=w,Z=a1),edges,M,V,off)
    a['W']=w
    a['H2_I']=a2+w.sum(1)
    a['angle_words']=trial
    a['U']=decode(word,edges).reshape(9,127,76)
    filename=f'c44_{first}_{goal:.4f}.npz'
    np.savez_compressed(filename,**a)
    # Re-open through the official parameter conversion before measuring the output.
    params=verify.load_factorization(filename)
    params.update(verify.load_fixed_shifts())
    w,h,shift,beta=verify.native_inputs(params)
    final=m.evaluate_dfthc_angle_words(trial,w,h,shift,beta,s.ref,brot=7,tree_edges=edges,energy_upper=s.energy_upper)
    print('final',final,flush=True)
    accepted=verify.passes_accuracy(final)
    result=dict(scope='physical evaluation only, KMB has not been synthesized',
        input_two_body_changes=int(np.count_nonzero(B[76:]!=t)),
        sign_optimized_changes=int(np.count_nonzero(base!=t)),
        kept_two_body_changes=first,one_body_changes=int(np.count_nonzero(B[:76]!=orig[:76])),
        accepted=accepted,goal=goal,before=before,fixed=fixed,final=final,
        words_le_i64_sha256=digest(trial.astype('<i8')),
        npz_sha256=hashlib.sha256(Path(filename).read_bytes()).hexdigest())

    return result

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    path,rank,prior=map(Path,sys.argv[1:4])
    orig,edges,_,F=inputs(path,rank)
    prepared=prepare(orig,edges,F,prior)
    table=[]
    if len(sys.argv)<5: raise ValueError('Pass at least one number of changes and target gap')
    for pair in sys.argv[4:]:
        first,goal=pair.split(',')
        table.append(optimize(orig,edges,F,prepared,int(first),float(goal)))
        Path('physical.json').write_text(json.dumps(table,indent=2)+'\n')
