"""C44 two-body diagnostics, starting at the common A9G2/A9G3 angle table.
No KMB compilation or resource forecast is performed here.
"""
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from dfthcsos.scoreinfra import dfthc_math as m

def decode(words, edges):
    u=m.reconstruct_u_vectors(words/64,edges)
    return u/np.linalg.norm(u,axis=1,keepdims=True)

def pack(d):
    i,j=np.tril_indices(76)
    return d[...,i]*d[...,j]*np.where(i==j,1.,2.**.5)

def matrix(words,edges,W):
    D=pack(decode(words,edges)).reshape(9,127,-1)
    return D,W.transpose(0,2,1)@D
def e2(X,F):
    U=X.reshape(-1,2926)
    E=U.T@U-F
    return np.linalg.norm(E)
def project(D,X):
    H=D@D.transpose(0,2,1)
    W=np.linalg.solve(H,D@X.transpose(0,2,1))
    Y=W.transpose(0,2,1)@D
    return Y,W

def objective(D,X,F):
    U,R=np.linalg.qr(D.transpose(0,2,1))
    x=U.transpose(0,2,1)@X.transpose(0,2,1)
    u=U.transpose(1,0,2).reshape(2926,-1)
    H=(u.T@u).reshape(9,127,9,127).transpose(0,2,1,3).copy()
    T=U.transpose(0,2,1)@(F@U)
    def G(d):return ((H@d[None])@H.transpose(0,1,3,2)).sum(1)
    B=x@x.transpose(0,2,1)
    base=G(B)-T
    def f(vec):
        v=vec.reshape(x.shape)
        d=v@v.transpose(0,2,1)-B
        q=G(d)
        return 1e8*np.sum((q+2*base)*d),4e8*((q+base)@v).ravel()
    return f,x,R
def refine(words,edges,W,F,n):
    D,X=matrix(words,edges,W)
    f,x,R=objective(D,X,F)
    opt=minimize(f,x.ravel(),jac=True,method='L-BFGS-B',options=dict(maxiter=n,maxcor=12,ftol=1.e-14,gtol=1.e-10))
    v=opt.x.reshape(x.shape)
    W2=np.linalg.solve(R,v)
    Y=W2.transpose(0,2,1)@D
    return W2,e2(Y,F)
def interaction(words,edges,W,F,s):
    D,X=matrix(words,edges,W)
    inv=np.linalg.inv(D@D.transpose(0,2,1))
    val,row,idx,di=s.T
    row=row.astype(int)
    j,b=np.divmod(row,127)
    changed=words[row]+np.eye(75,dtype=int)[idx.astype(int)]*di.astype(int)[:,None]
    v=pack(decode(changed%128,edges))
    d=np.empty_like(v)
    for i in range(9):
        mask=j==i
        T=(v[mask]@D[i].T)@inv[i]
        d[mask]=(v[mask]-T@D[i])/T[np.arange(len(T)),b[mask],None]
    A=(W@X).reshape(-1,2926)[row]
    w=W.reshape(-1,44)[row]
    A+=.5*np.sum(w*w,axis=1)[:,None]*d
    U=X.reshape(-1,2926)
    E=U.T@U-F
    wd=d@A.T
    L=4*((d@d.T)*(A@A.T)+wd*wd.T)
    diag=.5*np.diag(L)+4*np.sum((d@E)*A,axis=1)
    np.fill_diagonal(L,0)
    return diag,L
def greedy(s,d,L,limit=-1.e-13,max_count=1200):
    v=d.copy()
    left=s[:,1]
    selected=[]
    path=[]
    for t in range(max_count):
        i=np.argmin(v)
        if v[i]>=limit:break
        selected.append(i)
        path.append(v[i])
        v[left==left[i]]=np.inf
        v+=L[i]
    return np.array(selected,dtype=int),np.array(path)
def select(words,s,ix):
    out=words.copy()
    for _,i,k,j in s[ix]:out[int(i),int(k)]+=int(j)
    return out%128

def symmetric(y):
    i,j=np.tril_indices(76)
    B=np.zeros((*y.shape[:-1],76,76))
    B[...,i,j]=B[...,j,i]=y/np.where(i==j,1.,2.**.5)
    return B

def rotations(u,w,edges):
    # For each angle build the incoming two-dimensional plane in output coordinates.
    n=len(u)
    A=np.broadcast_to(np.eye(76),(n,76,76)).copy()
    f=np.empty((n,75,76))
    t=np.empty_like(f)
    cs=np.cos(w*np.pi/64);sn=np.sin(w*np.pi/64)
    for k in range(74,-1,-1):
        i,j=edges[k]
        a=A[:,i].copy()
        b=A[:,j].copy()
        x=(a*u).sum(1)[:,None]
        y=(b*u).sum(1)[:,None]
        f[:,k]=x*a+y*b
        t[:,k]=x*b-y*a
        A[:,i]=cs[:,k,None]*a+sn[:,k,None]*b
        A[:,j]=cs[:,k,None]*b-sn[:,k,None]*a
    return f,t

def approx(W,words,edges,F,dist=(1,-1)):
    u=decode(words,edges).reshape(9,127,76)
    D=pack(u)
    X=W.transpose(0,2,1)@D
    U=X.reshape((-1,2926))
    E=U.T@U-F
    out=np.empty((9,127,75,len(dist)))
    for j in range(9):
        B=D[j]
        inv=np.linalg.inv(B@B.T)
        XW=W[j]@X[j]
        XE=XW@E
        XT=symmetric(XE-((XE@B.T)@inv)@B)
        x2=np.sum(XW*XW,axis=1)
        n=np.sum(W[j]*W[j],axis=1)
        w=words.reshape(9,127,75)[j]
        f,t=rotations(u[j],w,edges)
        for l,delta in enumerate(dist):
            a=delta*np.pi/64
            v=u[j][:,None]+(np.cos(a)-1.)*f+np.sin(a)*t
            G=(v@u[j].T)**2
            coeff=G@inv
            h=coeff[np.arange(127),:,np.arange(127)]
            h=np.where(abs(h)>1.e-12,h,1.e-12)
            d2=np.maximum(0.,1.-np.einsum('btc,btc->bt',G,coeff))/h**2
            dg=np.einsum('btp,btp->bt',v@XT,v)/h
            out[j,:,:,l]=4*dg+2*d2*x2[:,None]+(d2*n[:,None])**2
    ids=np.argsort(out.ravel())
    g,b,k,h=np.unravel_index(ids,out.shape)
    return np.stack((out[g,b,k,h],127*g+b,k,np.array(dist)[h]),axis=1)

def run(W,words,edges,F,rounds,start=0):
    t=time.time()
    orig=words.copy()
    records=[]
    for g in range(start,rounds):
        s=approx(W,words,edges,F,dist=(1,-1,2,-2) if g%4==3 else (1,-1))
        s=s[:1300]
        d,L=interaction(words,edges,W,F,s)
        ix,path=greedy(s,d,L)
        if len(ix)==0:break
        v=select(words,s,ix)
        D,X=matrix(words,edges,W)
        D2,_=matrix(v,edges,W)
        Y,W2=project(D2,X)
        W,err=refine(v,edges,W2,F,50 if g%5==4 else 20)
        words=v
        records.append([g,len(ix),int((words!=orig).sum()),float(np.sum(path)),float(e2(Y,F)),float(err)])
        print(*records[-1],time.time()-t,flush=True)
        np.savez('run%d.npz'%g,W=W,word=v,error=err,records=np.asarray(records))
    return records

def digest(a):
    return hashlib.sha256(a.tobytes(order='C')).hexdigest()

def record(original,edges,F,run):
    W=run['W']
    word=run['word']
    records=run['records']
    D,X=matrix(word,edges,W)
    err=e2(X,F)
    assert abs(err-float(records[-1,-1])) < 1.e-12
    parent=original[76:]
    assert word.shape==parent.shape and W.shape==(9,127,44)
    assert word.max()<128 and word.min()>=0
    changed=word!=parent
    return dict(scope='two-body only, no KMB',e2=float(err),
         changed_rows=int(np.any(changed,axis=1).sum()),changed_words=int(changed.sum()),
         per_column=changed.sum(0).tolist(),
         angle_words_le_i64_sha256=digest(np.vstack((original[:76],word)).astype('<i8')),
         w_le_f64_sha256=digest(W.astype('<f8')),
         rounds=[dict(iteration=int(g)+1,moves=int(count),changed_words=int(net),predicted_delta_e2_sq=pred,
               projected_e2=proj,refitted_e2=fit) for g,count,net,pred,proj,fit in records.tolist()])

def inputs(path,rank):
    z=np.load(path)
    orig=z['angle_words']
    edges=z['tree_edges']
    W=np.load(rank/'test_W44.npy')
    F=np.load(rank/'matrix.npz')['F']
    assert digest(W.astype('<f8'))=='ba23a2ca1a6553b2b5f6f9cdf898d51c362f3c372f7f822964a5377607509f88'
    assert abs(e2(matrix(orig[76:],edges,W)[1],F)-.020575726240960227)<1e-12
    return orig,edges,W,F

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    path,rank=map(Path,sys.argv[1:3])
    orig,edges,W,F=inputs(path,rank)
    run(W,orig[76:],edges,F,40)
    observed=record(orig,edges,F,np.load('run39.npz'))
    Path('observed.json').write_text(json.dumps(observed,indent=2)+'\n')
    expected=json.loads(Path(__file__).with_name('sweep.json').read_text())
    np.testing.assert_allclose(observed['e2'],expected['e2'],rtol=0,atol=1e-10)
    assert observed['angle_words_le_i64_sha256']==expected['angle_words_le_i64_sha256']
