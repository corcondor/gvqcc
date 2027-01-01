from masks import *
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m
a=verify.load_inputs(f)
v=m.reconstruct_u_vectors(W/64,E)
v/=np.linalg.norm(v,axis=1,keepdims=True)
u=v[76:].reshape(9,127,76)
X=m.reconstruct_x(u,a.w)
X=np.tril(X)+np.swapaxes(np.tril(X,k=-1),-1,-2)
h=a.ref['oei']-.5*np.einsum('prrq->pq',a.ref['tei'])
M=m.build_h1_prime(h,a.S,a.beta_1,a.ref['electrons'],a.W,X)
S=m.reconstruct_h2(X)-a.ref['tei']
idx=np.arange(76)
S[:,:,idx,idx]-=.5*a.S[:,:,None]
S[idx,idx,:,:]-=.5*a.S[None]
e2=np.linalg.norm(S)
S=S.reshape(5776,5776)
L=(a.w@X.reshape(9,46,-1)).reshape(1143,-1)
b=np.sum(a.w**2,axis=2).ravel()
l=np.sum(L**2,axis=1)
c=(a.w@a.W[:,:,None]).ravel()
A=(L@S)
print(e2,np.quantile(l/b,[0,.01,.5,1]),np.quantile(np.abs(c),[0,.01,.5,1]),flush=True)
np.savez('cart.npz',v=v,L=L,b=b,l=l,c=c,A=A,M=M,e2=e2)
np.save('S.npy',S)
