from basic import *
import types
from scipy.linalg import cho_solve,cho_factor,block_diag
Gi=np.stack([b[i] for i,b in enumerate(blocks)])
T4raw=np.linalg.eigh(D.reshape(-1,76,76))[1][:,:,-1]
def model(x,activate=None):
    global a, w, F
    w=x[:,:127];a=x[:,127]
    f,t,c,J,info=evalall(x)
    signw=np.sign(w)
    if activate is not None:
        tau=.5*info["gap"]/f*(abs(w).sum(1)+abs(x.sum(1)))
        signw+=activate
        t[:,:127]+=tau[:,None,:]*activate
    M=proj(J);d=norm(M,axis=1);A=M/d[:,None]
    QR=np.linalg.qr(A.T,mode='reduced')[0]
    mu=np.linalg.lstsq(A.T,-proj(t)[0],rcond=1e-11)[0]/d
    if near:
        v=assign(ho(x))[1];q=proj(matgrad(np.outer(v[:,60],v[:,61]),x))[0];q/=norm(q)
        QR=np.linalg.qr(np.vstack([A,q]).T,mode='reduced')[0]
    def p(v):
        y=proj(v)[0]
        return (y-QR@(QR.T@y)).reshape(x.shape)
    E0,T0,perm=assign(ho(x));assert np.array_equal(perm,order0)
    G = (V @ V.T) ** 2
    ia = np.argsort(order0)
    R = V[ia] @ T0
    E = E0
    Y = R.T * E @ R - np.diag(E)
    alpha = (info['Lambda'] - info['gap']) / f - mu[2]
    beta = info['gap'] / f
    dtau = mu[0] * np.sum(R @ Y * R, axis=1) + (alpha + beta) * np.sign(E) - alpha
    for k,i in enumerate(eigset):dtau[i]+=mu[3+len(active)+k]
    T4 = T4raw @ T0
    Z = -T4[:, :, None] * T4[:, None, :]
    de = Z.diagonal(axis1=1, axis2=2)
    H = mu[0] * (K + de @ G[ia][:, ia] @ de.T + de @ ((T4 @ R.T) ** 2).T + (T4 @ R.T) ** 2 @ de.T)
    L = E[None, :] - E[:, None] + np.eye(76)
    I = 1 / L
    np.fill_diagonal(I, 0)
    if len(eigset)==2 and near:I[60,61]=I[61,60]=0
    Z2 = Z.reshape(len(D), -1)
    H += 2 * Z2 @ (Z * (I * dtau)).reshape(len(D), -1).T
    Q = np.zeros_like(R)
    for j, (ind, aa, bb, margin) in enumerate([cycles()[k] for k in active]):
        Q[:, aa] -= mu[j + 3] * V[ind].T * np.sign((V @ T0)[ind, aa])
        Q[:, bb] += mu[j + 3] * V[ind].T * np.sign((V @ T0)[ind, bb])
    Q = T0.T @ Q
    for i in np.where(np.any(Q, axis=0))[0]:
        S = Z[:, :, i] * I[None, :, i]
        b = Q[:, i] * I[:, i]
        if near and i in (60,61):
            k=121-i
            b[k]=(Q[k,i]-Q[i,k])/L[k,i] if k>i else 0.
        H += 2 * (Z @ b - de[:, i, None] * b) @ S.T - Q[i, i] * (S @ S.T)
    H=(H+H.T)*.5
    O=V[ia]
    y=O.T*E@O-ho(x)
    ve=(O@y*O).sum(1)
    P=T0*np.sign(E)@T0.T
    C=alpha*(P-np.eye(76))+beta*P+mu[0]*(T0*ve@T0.T-y)
    for k,i in enumerate(eigset):C+=mu[3+len(active)+k]*np.outer(T0[:,i],T0[:,i])
    if near:I[60,61]=1.0/L[60,61];I[61,60]=1.0/L[61,60]
    tmp=T0@(Q*I)@T0.T
    C+=(tmp+tmp.T)*.5
    dz=-(D@C.ravel()).reshape(9,127,1)
    Y=signw+np.sign(x.sum(1))[:,None]
    sgn=np.sign(x.sum(1))
    j=JJ+(blocks@(w@w.transpose(0,2,1)-B0)[None]@KK).sum(1)
    def lin(v):
        u=p(v)
        uw=u[:,:127];ua=u[:,127]
        r=(uw@a[:,:,None]+w@ua[:,:,None]).ravel()
        h=(H@r).reshape(9,127,1)
        Dt=uw@w.transpose(0,2,1)
        Dt=Dt+Dt.transpose(0,2,1)
        b=j@uw+(blocks@Dt[None]@KK).sum(1)@w
        z=.5*beta*(sgn*ua+(Y*uw).sum(1))
        out=np.empty_like(x)
        out[:,:127]=h*a[:,None]+dz*ua[:,None]+mu[1]*b+z[:,None]*Y
        out[:,127]=(h*w+dz*uw).sum(1)+alpha*ua+sgn*z
        return p(out).ravel()
    F=types.SimpleNamespace(p=p,lin=lin,G=Gi,H=H,R=QR,mu=mu)
    return p(t).ravel()
def coupled(shift=0.008, ridge=0.001, cshift=0.4):
    """Use a Schur complement for forbidden entries, a Woodbury update for W a, then constrain the tangent."""
    d=1+shift
    G=F.G+ridge*np.eye(127)
    Dinv=np.linalg.inv(w.transpose(0,2,1)@G@w)
    P=w@Dinv
    inv1=(np.linalg.inv(G)+(P@w.transpose(0,2,1))/(d*d-1))/d
    inv2=Dinv/F.mu[1]
    coeff=-1/((d*d-1)*F.mu[1])
    def unconstrained(v):
        return inv1@v@inv2+coeff*(P@v.transpose(0,2,1)@P)
    ac = 1.0 / cshift
    mask = []
    G0 = []
    for k, (E, D) in enumerate(zip(inv1, inv2)):
        i, j = np.where(~free[k, :127])
        H = E[i[:, None], i] * D[j[:, None], j]
        Z = P[k][i[:,None],j]
        H += coeff*Z*Z.T
        K = cho_solve(cho_factor(H), np.eye(len(i)))
        mask.append((i, j, K))
        s = D @ a[k]
        T = E[:, i] * s[j]
        q = P[k]@a[k]
        T += coeff*P[k][:,j]*q[i]
        G = s @ a[k] * E + coeff*np.outer(q,q) + ac * w[k] @ w[k].T - T @ K @ T.T
        G0.append(G)
    M = block_diag(*G0)
    L = np.linalg.cholesky((M + M.T) * 0.5)
    q, U = np.linalg.eigh(L.T @ F.H @ L)
    print('wood Hessian', np.quantile(q, [0, 0.05, 0.25, 0.5, 0.9, 1]), flush=True)
    q = np.maximum(q, 0.0)
    U = np.linalg.solve(L.T, U)
    B = U * (q / (1 + q)) @ U.T

    def restricted(v):
        """Apply the per-block inverse restricted to the original nonzero W coefficients."""
        t = unconstrained(v[:,:127])
        y = np.zeros_like(t)
        for k, (i, j, K) in enumerate(mask):
            y[k, i, j] = K @ t[k, i, j]
        r = np.empty_like(v)
        r[:, :127] = t - unconstrained(y)
        r[:, 127] = v[:, 127] * ac
        return r

    def begin(v):
        """Apply the spectral update in the 1,143-dimensional contraction coordinates."""
        t = restricted(v.reshape(x0.shape))
        d = (t[:, :127] @ a[:, :, None] + w @ t[:, 127, :, None]).ravel()
        z = (B @ d).reshape(9, 127, 1)
        y = np.empty_like(t)
        y[:, :127] = z * a[:, None]
        y[:, 127] = (z * w).sum(1)
        return (t - restricted(y)).ravel()
    A=F.R.T
    if np.any(flat):A=np.concatenate([A,np.array([(free * (np.arange(w.shape[-1])[None, None, :] == j) * (np.arange(9)[:, None, None] == i)).ravel() for i, j in zip(*np.where(flat))])])
    U = np.stack([begin(v) for v in A])
    L = np.linalg.cholesky(A @ U.T)
    C = np.linalg.solve(L, U)

    def pre(v):
        out = begin(v) - C.T @ (C @ v)
        return F.p(out).ravel()
    return pre
def transition(x,y):
    b=x+y
    w=x[:,:127];a=x[:,127]
    tar=(w@b[:,127,:,None]+b[:,:127]@a[:,:,None]-w@a[:,:,None])[:,:,0]
    for _ in range(2):
        err=tar-(b[:,:127]@b[:,127,:,None])[:,:,0]
        b[:,:127]+=err[:,:,None]*b[:,None,127,:]*free[:,:127]/np.maximum(1e-10,(b[:,None,127,:]**2*free[:,:127]).sum(2,keepdims=True))
        b=exact(b)
    return b
def load(file):
    z=np.load(file)
    return np.concatenate((z['W'], (z['H2_I']-z['W'].sum(1))[:,None]),axis=1)
