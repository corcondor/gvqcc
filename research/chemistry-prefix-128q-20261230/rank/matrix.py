from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m
import numpy as np
a=verify.load_inputs('parent/submission.npz')
z= np.load('parent/submission.npz')
v=m.reconstruct_u_vectors(z['angle_words']/64,z['tree_edges'])
v/=np.linalg.norm(v,axis=1,keepdims=True)
u=v[76:].reshape(9,127,76)
u/=np.linalg.norm(u,axis=2,keepdims=True)
i,j=np.tril_indices(76)
s=np.where(i==j,1.,2.**.5)
D=(u[:,:,i]*u[:,:,j]*s).transpose(0,2,1)
Q,R=np.linalg.qr(D)
U=Q.transpose(1,0,2).reshape(len(i),-1)
H=U.T@U
F=(a.ref['tei'][i[:,None],j[:,None],i,j]+.5*((i==j)[:,None]*a.S[i,j]+(i==j)*a.S[i,j][:,None]))*s[:,None]*s
T=U.T@F@U
A=R@a.w
Y= (Q@A).transpose(1,0,2).reshape(len(i),-1)
e0=np.linalg.norm(Y@Y.T-F)
print('e0',e0,flush=True)
assert abs(e0-.02)<1e-8
np.savez('matrix.npz',H=H,T=T,R=R,Q=Q,F=F,A=A)
