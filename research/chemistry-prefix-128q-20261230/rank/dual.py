from rank import *
import json
def run(it=500):
    # Project the compression of the residual onto the negative semidefinite cone on ker(B).
    B=np.load('best127.npz')['B']
    resid=-grad(B)
    X=np.zeros_like(B)
    for i in range(9):
        l,V=np.linalg.eigh(B[i])
        J=V[:,l<1e-12]
        eig,W=np.linalg.eigh(J.T@resid[i]@J)
        X[i]=(J@W*np.minimum(eig,0))@(J@W).T
    err=resid-X
    def act(v):return ((H@v[None])@Ht).sum(1)
    d=err.copy()
    L=d.copy()
    Udual=np.zeros_like(d)
    for k in range(it):
        q=act(L)
        a=power(d)/np.sum(L*q)
        Udual+=a*L
        h=d-a*q
        L=h+L*power(h)/power(d)
        d=h
        if k in [0,15,63,127,255,499] or k+1==it:
            U=z['Q'].transpose(1,0,2).reshape(len(F),-1)
            W=U.T@U
            iv=np.linalg.inv(W)
            D=U@iv
            def lift(A,G):
                V=A.T.reshape(9,127,-1)
                return A@(G@V).reshape(A.shape[1],-1)
            P=lift(U,B+Udual)+lift(D,err-act(Udual))
            Z=F-P
            Z=(Z+Z.T)/2
            Q=z['Q']
            margin=max(np.linalg.eigvalsh(y.T@Z@y)[-1] for y in Q)
            eps=max(margin,0)+1.e-13
            Z-=eps*np.eye(len(F))
            P=F-Z
            lb=2.*(F*Z).sum()-(Z*Z).sum()
            print(k,power(d),np.linalg.norm(Z),eps,lb,np.sqrt(max(0.,lb)),np.linalg.norm(P-lift(U,B)),flush=True)
            np.savez('dual.npz',Z=Z,lower=lb,step=k)
        if power(d)<1e-31:break
if __name__=='__main__':run()
