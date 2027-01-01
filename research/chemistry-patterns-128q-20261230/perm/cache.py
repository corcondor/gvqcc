"""Reconstruct the common 1143-dimensional span and its unit dual columns."""
import numpy as np

z=np.load('matrix.npz')
R=z['R']
Q=z['Q']
F=z['F']
D=(Q@R).transpose(1,0,2).reshape(len(F),-1)
W,R0=np.linalg.qr(D)
B=W.T@F@W
U=np.linalg.inv(R0).T
U/=np.linalg.norm(U,axis=0,keepdims=True)
C=U.T@R0
assert np.min(np.diag(C))>0
assert np.max(abs(C-np.diag(np.diag(C))))<1.e-11
np.savez('cache.npz',D=D,W=W,R=R0,B=B,U=U)
