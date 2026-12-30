from rank import *
import json

def evaluate(c,order,rounds,cuts,accelerate=False):
    V=z['Q']
    with np.load('dual.npz') as dw:
        Z=dw['Z']
    P=F-Z
    U=V.transpose(1,0,2).reshape(len(F),-1)
    A=U.T@P@U
    G=U.T@U
    t=np.concatenate([np.arange(j*127,j*127+127) for j in order])
    k=t[::-1]
    L=np.linalg.cholesky(G[t[:,None],t])
    R=np.linalg.cholesky(G[k[:,None],k])
    def cross(Y):
        return np.linalg.solve(R,np.linalg.solve(L,Y[t[:,None],k]).T).T[:,::-1].copy()
    C=cross(A)
    Q=cross(G)
    M=L.T
    rng=np.random.default_rng(710)
    supp=[]
    for j in range(cuts):
        a=rng.permutation(9)
        def part(ix):
            b=np.concatenate([np.arange(i*127,i*127+127)for i in ix])
            return np.linalg.qr(M[:,b],mode='complete')[0][:,len(b):].copy()
        supp.append((part(a[:4]),part(a[4:])))
    B=np.zeros_like(C)
    J=B.copy()
    s0=2*np.sum(F*Z)-np.sum(Z*Z)
    Pleft=C@Q.T
    ix=np.arange(9)
    scores=[]
    oldB=B.copy()
    oldJ=J.copy()
    for step in range(rounds):
        K=B+J
        m=C+K@Q
        W=m.reshape(9,127,9,127).transpose(0,2,1,3)
        u,s,v=np.linalg.svd(W[ix,ix],full_matrices=False)
        W[ix,ix]=(u[:,:,c:]*s[:,None,c:])@v[:,c:]
        W[np.triu_indices(9,1)]=0
        score=s0+(m*m).sum()-(K*K).sum()-2*(K*Pleft).sum()
        Y=m@Q.T
        scores.append(float(np.sqrt(max(0,score))))
        if step==int(np.argmax(scores)):
            record=(K.copy(),float(np.sum(K*K)),float(np.sum(K*Pleft)),float(np.sum(m*m)))
        if step%4==0:print(c,step,scores[-1],flush=True)
        a,b=supp[step%len(supp)]
        if accelerate:
            alpha=.75/(step+4)**.40
            inertia=min(.75,step/(step+8))
            J,oldJ=J+inertia*(J-oldJ)+alpha*((Y-Y.T)/2-J),J
            B,oldB=B+inertia*(B-oldB),B
            d=(Y+Y.T)/2-oldB
        else:
            u,v,alpha={6:(.62,.38,.85),14:(.62,.38,.54),28:(.48,.52,.49)}[cuts]
            J=u*(Y-Y.T)/2+v*J
            d=(Y+Y.T)/2-B
        change=a@((a.T@d)@b)@b.T
        B+=alpha*(change+change.T)
    print('max',c,max(scores),np.argmax(scores),flush=True)
    K,knorm,kp,rnorm=record
    # Recheck via thin QR of the physical vectors and a full symmetric compression.
    left,l=np.linalg.qr(U[:,t])
    left*=np.sign(np.diag(l))
    right,r=np.linalg.qr(U[:,k])
    right=(right*np.sign(np.diag(r)))[:,::-1]
    W=Z-(left@K)@left.T
    symmetric=(W+W.T)/2
    leakage=max(float(np.linalg.eigvalsh(x.T@symmetric@x)[-1]) for x in V)
    assert leakage<0, leakage
    base=2*np.sum(F*W)-np.sum(W*W)
    check=left.T@(F-W)@right
    blocks=check.reshape(9,127,9,127).transpose(0,2,1,3)
    below=sum(float((blocks[i,:i]**2).sum()) for i in range(9))
    tail=(np.linalg.svd(blocks[ix,ix],compute_uv=False)[:,c:]**2).sum()
    result=float(np.sqrt(base+tail+below))
    assert abs(max(scores)-result)<1.e-9
    print('certified',c,result,leakage,flush=True)
    return dict(c=c,order=order,rounds=rounds,chosen=int(np.argmax(scores)),base=base,
                initial=scores[0],lower=result,norm_sq=knorm,inner=kp,
                lower_triangle_sq=below,tail_sq=tail,compression_top=leakage)

if __name__=='__main__':
    from pathlib import Path
    orders=json.loads(Path('orders.json').read_text())
    experiments={
        'bounds': [(c,24,6,False) for c in (44,37,38,43,42)],
        'strong': [(c,65,14,False) for c in (38,44)],
        'edge': [(39,180,28,False)],
        'momentum': [(39,270,28,True),(40,490,28,True),(44,490,28,True)],
    }
    for name in sys.argv[1:] or experiments:
        results={}
        for c,rounds,cuts,accelerate in experiments[name]:
            results[str(c)]=evaluate(c,orders[str(c)]['order'],rounds,cuts,accelerate)
        Path(name+'.json').write_text(json.dumps(results,indent=2))
