"""Reduce the gap in the direction that keeps each one-body contraction fixed."""
from score import *

def lower_gap(words,w,z,e,F,limit=.01999990):
    # Subtract a scalar multiple of H2 from the two-body residual.
    Y=matrix(words,e,w)[1]
    X=Y.reshape(-1,2926)
    a=np.linalg.norm(z,axis=1,keepdims=True)
    q=z/a
    T=(q[:,None,:]@Y)[:,0,:]
    U=T.T@T
    E=X.T@X-F
    A=np.sum(U*U)
    B=2*np.sum(U*E)
    C=np.sum(E*E)-limit**2
    D=B*B-4*A*C
    if D<=0:raise ValueError('Missing real root')
    t=(-B+np.sqrt(D))/(2*A)
    assert t> -1
    u=np.sqrt(1+t)
    v=w+(u-1.)*(w@q[...,None])*q[:,None,:]
    b=z/u
    np.testing.assert_allclose(v@b[...,None],w@z[...,None],atol=1.e-12)
    measured=e2(matrix(words,e,v)[1],F)
    assert abs(measured-limit)<1.e-10
    return v,b

def tune(ctx,path,goal,F,tag,alpha):
    s,b,e,o,C,off,T0,tgt=ctx
    x,w,z=fit(ctx,path)
    H=C-symmetric(z.ravel()@matrix(x,e,w)[1].reshape(-1,2926))
    ev=np.linalg.eigvalsh(H)
    g=off+np.sum(abs(ev)-ev)+.5*np.sum(z*z)
    norm=abs(ev).sum()+m.lambda_h2(w,z)
    print('start',g,norm,flush=True)
    ww,zz,err,le=contract(x,w,z,F,e,g,norm,goal,400,alpha)
    print('refit',err,le,flush=True)
    ww,zz=lower_gap(x,ww,zz,e,F)
    row=evaluate(ctx,Path('gap_'+tag+'.npz'),x,ww,zz)
    a=np.load('gap_'+tag+'.npz')
    top=a['angle_words'][:76]
    z2=lower(dict(W=ww,word=x,Z=zz),e,C,decode(top,e),off)
    row2=evaluate(ctx,Path('extra_'+tag+'.npz'),x,ww,z2,top)
    return [row,row2]

if __name__=='__main__':
    ctx=load()
    F=np.load('rank/matrix.npz')['F']
    for entry in sys.argv[1:]:
        path,goal,tag,alpha=entry.split(',')
        result=tune(ctx,path,float(goal),F,tag,float(alpha))
        Path(tag+'.json').write_text(json.dumps(result,indent=2)+'\n')
