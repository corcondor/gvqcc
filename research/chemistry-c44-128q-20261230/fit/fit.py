"""C44 coefficient search, physical contractions and sign penalties."""
from scipy.optimize import minimize
import numpy as np
from scipy.optimize import linear_sum_assignment
from pathlib import Path

def init():
    global M0, V, D, K, J, w, W, off, e2sq, x0, w0, B0, blocks, JJ, KK, dd, sz
    with np.load(Path(__file__).parent / 'cache.npz') as a:
        globals().update({k: a[k].copy() for k in a.files})
    w0 = w.copy()
    B0 = w @ w.transpose(0, 2, 1)
    x0 = np.concatenate((w, W[:, None, :]), axis=1)
    blocks = K.reshape(9, 127, 9, 127).transpose(0, 2, 1, 3).copy()
    JJ = np.stack([v[i] for i, v in enumerate(J.reshape(9, 127, 9, 127).transpose(0, 2, 1, 3))])
    KK = blocks.transpose(0, 1, 3, 2).copy()
    dd = D.reshape(9, 127, -1)
    sz = x0.size
init()

def ho(x):
    w = x[:, :127]
    a = x[:, 127]
    return M0 - ((w @ a[:, :, None]).ravel() @ D).reshape(76, 76)

def assign(H):
    e, T = np.linalg.eigh(H)
    ii, jj = linear_sum_assignment(-np.abs(V @ T))
    return (e, T, jj)
E0, T0, order0 = assign(ho(x0))

def matgrad(y, x):
    w = x[:, :127]
    a = x[:, 127]
    t = (D @ y.ravel()).reshape(9, 127, 1)
    return np.concatenate((-t * a[:, None, :], -t.transpose(0, 2, 1) @ w), axis=1)

def evaluate(x):
    """Return the objective, its gradient, three physical gates, their derivatives and diagnostics."""
    w = x[:, :127]
    a = x[:, 127]
    M = ho(x)
    e, T, p = assign(M)
    observed = p
    p = order0
    y = V.T * e[p] @ V - M
    e1sq = (y * y).sum()
    l1 = abs(e).sum()
    g = off + l1 - e.sum() + 0.5 * np.sum(a * a)
    L = abs(w).sum(1) + abs(w.sum(1) + a)
    lam = l1 + 0.25 * (L * L).sum()
    P = T * np.sign(e) @ T.T
    t = matgrad(P, x)
    tau = L * 0.5
    t[:, :127] += tau[:, None, :] * np.sign(w)
    t += np.sign(w.sum(1) + a)[:, None, :] * tau[:, None, :]
    gg = matgrad(P - np.eye(76), x)
    gg[:, 127] += a
    ve = np.empty(76)
    ve[p] = (V @ y * V).sum(1)
    ge = matgrad(T * ve @ T.T - y, x)
    d = w @ w.transpose(0, 2, 1) - B0
    z = (blocks @ d[None, :, :, :] @ KK).sum(1)
    sq = e2sq + np.sum(d * (2 * JJ + z))
    gh = np.zeros_like(x)
    gh[:, :127] = (JJ + z) @ w
    if sq < 0:
        raise ArithmeticError
    c = np.array([0.5 * (e1sq - 0.02 ** 2), 0.25 * (sq - 0.02 ** 2), 3.914898 - g])
    J = np.stack([ge, gh, -gg])
    f = np.sqrt(g * (2 * lam - g))
    grad = ((lam - g) * gg + g * t) / f
    return (f, grad, c, J, dict(e1=e1sq ** 0.5, e2=sq ** 0.5, gap=g, Lambda=lam, le=f, perm=int((observed != order0).sum()), eig=e[60:62].tolist(), support=int(np.count_nonzero(w))))

norm=np.linalg.norm
def trans(x):return x.swapaxes(-1,-2)
def comp(x):return trans(x)@x
def selfgram(x):return x@trans(x)
def cut(X):
    v=X[:,:127]
    a=X[:,127]
    an=a/np.linalg.norm(a,axis=1,keepdims=True)
    s=np.sum(X[:,:127],axis=1)+a
    P=np.eye(45)-selfgram(an[:,:,None])
    k=np.stack([blocks[i,i]for i in range(9)])
    B=(trans(v)@k)@v
    e,E=np.linalg.eigh(P@B@P+selfgram(an[:,:,None])*100)
    q=E[:,:,0]
    return q,e
def hh(q):
    v=q.copy()
    v[np.arange(len(v)),np.argmax(abs(v),axis=1)]+=np.sign(v[np.arange(len(v)),np.argmax(abs(v),axis=1)])
    v/=np.linalg.norm(v,axis=1,keepdims=True)
    H=np.eye(45)-2*selfgram(v[:,:,None])
    return np.stack([np.delete(H[i],j,axis=1)for i,j in enumerate(np.argmax(abs(v),axis=1))])
def from_w(y):
    a=np.zeros((9,1,44))
    a[:,0,0]=norm(W,axis=1)
    return np.concatenate([y,a],axis=1)
def procrustes(y,xref):
    u,s,t=np.linalg.svd(trans(y)@xref,full_matrices=False)
    return y@(u@t)
def anti(x):return x-trans(x)
def orient(x,eps,n):
    h=np.concatenate([x[:,:127],x.sum(axis=1)[:,None]],axis=1)
    eye=np.eye(44)
    def rot(v):return np.linalg.inv(eye-anti(v.reshape(9,44,44)))
    def obj(v):
        R=rot(v)
        Z=h@(2*R-eye)
        L=np.sqrt(eps**2+Z*Z)
        s=L.sum(1)
        grad=trans(h)@((Z/L)*s[:,None])
        return .25*np.sum(s*s),anti(trans(R)@grad@trans(R)).ravel()
    sol=minimize(obj,np.zeros(9*44*44),jac=True,method='L-BFGS-B',options=dict(maxiter=n,maxcor=10,ftol=1.e-12,gtol=1.e-8))
    y=x@(2*rot(sol.x)-eye)
    print(eps,sol.nit,sol.fun,evaluate(y)[4],flush=True)
    return y
D0=w@W[:,:,None]
glob=norm(W)
def project(y):
    w=y[:,:127]
    a=y[:,127]
    scale=glob/norm(a)
    a=a*scale
    av=a[:,None]
    av2=a[:,:,None]
    norm2=(av@av2)
    u=(D0-w@av2)/norm2
    Wp=w+u*av
    x=np.concatenate([Wp,av],axis=1)
    def adj(gt):
        G=gt[:,:127]
        wt=(G@av2)/norm2
        ga=gt[:,127]+(trans(u)@G-trans(wt)@(Wp+u*av))[:,0]
        ga=(ga-a*np.sum(ga*a)/glob**2)*scale
        return np.concatenate([G-wt*av,ga[:,None]],axis=1)
    return x,adj
def evaluate2(w):
    dd=selfgram(w)-B0
    residual=(blocks @ dd[None] @ KK).sum(1)
    e2=e2sq+np.sum(dd*(2*JJ+residual))
    return .25*e2,(JJ+residual)@w
def save44(x,path):
    data=dict(np.load('parent/submission.npz'))
    data['W']=x[:,:127]
    data['H2_I']=x.sum(axis=1)
    np.savez_compressed(path,**data)
G=np.stack([blocks[i,i]for i in range(9)])
def level(x,eps):
    z=x[:,:127]
    a=x[:,127]
    b=x.sum(1)
    sign=np.sign(a)
    wrong=np.concatenate([z,-b[:,None]],axis=1)*sign[:,None]
    t=np.maximum(0,np.minimum(1,wrong/eps))
    err=((wrong-.5*eps*t)*t).sum(1)
    val=(err*(abs(a)+err)).sum()
    gg=(a+2*err*sign)[:,None]*t
    g=gg-gg[:,127,None]
    g[:,127]=sign*err-gg[:,127]
    return val,g
def runpre(y,c,n,eps,ridge=.004,astep=4, boundary=None):
    w=y[:,:127]
    E,A=np.linalg.eigh(G)
    L,B=np.linalg.eigh(trans(w)@G@w)
    P=(E[:,:,None]*L[:,None,:]+ridge)**(-.5)
    def pre(v):
        h=trans(A)@v[:,:127]@B
        return np.concatenate([A@(P*h)@trans(B),v[:,127,None]*astep],axis=1)
    def obj(v):
        z=y+pre(v.reshape(y.shape))
        x,adj=project(z)
        f,g=evaluate2(x[:,:127])
        cost,grad=level(x,eps)
        if boundary is not None:
            excess=max(0.,cost-boundary)
            cost=.5*excess**2
            grad*=excess
        grad[:,:127]+=c*g
        return c*(f-.0001)+cost,pre(adj(grad)).ravel()
    k=0
    def cb(v):
        nonlocal k
        k+=1
        if k%40==0:
            x=project(y+pre(v.reshape(y.shape)))[0]
            info=evaluate(x)[4]
            print(k,info['e2'],info['le'],flush=True)
    sol=minimize(obj,np.zeros(y.size),jac=True,callback=cb,method='L-BFGS-B',options=dict(maxiter=n,maxcor=12,ftol=1.e-14,gtol=1.e-8))
    x=project(y+pre(sol.x.reshape(y.shape)))[0]
    print(c,eps,sol.nit,sol.fun,evaluate(x)[4],flush=True)
    return x
