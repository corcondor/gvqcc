"""Fixed angle and one-body operator. Fit an extra ensemble component if its cost is recovered."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from pathlib import Path
import sys
def t(x):return x.transpose(0,2,1)
class Augment:
 def __init__(s,f):
  z=np.load(f)
  s.w=z['w'];s.a=z['W'];s.e2=z['e2sq'].item()
  s.K=z['K'].reshape(9,127,9,127).transpose(0,2,1,3).copy()
  s.KT=s.K.transpose(0,1,3,2).copy()
  s.J=z['J'].reshape(9,127,9,127)[np.arange(9),:,np.arange(9),:]
  s.G=s.K[np.arange(9),np.arange(9)]
  s.aa=(s.a*s.a).sum(1)
  s.d=(s.w@s.a[:,:,None])
  s.A=s.a/np.sqrt(s.aa[:,None])
  s.B=s.w@t(s.w)
  s.Z=s.d/np.sqrt(s.aa[:,None,None])
  s.free=s.w-s.Z*s.A[:,None,:]
  s.S=np.array([np.linalg.inv(np.linalg.cholesky(g)).T for g in s.G])
  s.H=t(s.S)@s.J@s.S
  s.base=np.sum((np.abs(s.w).sum(1)+np.abs(s.w.sum(1)+s.a))**2)/4
 def eval(s,B):
  db=B-s.B; V=(s.K@db[None]@s.KT).sum(1)
  return s.e2+np.sum((2*s.J+V)*db),s.J+V
 def initial(s,eps):
  s.eps=eps
  s.scale=np.sqrt(1-2*eps/s.aa.sum())
  s.a1=s.a*s.scale
  s.w1=s.free+s.Z/s.scale*s.A[:,None,:]
  B=s.w1@t(s.w1)
  e,J=s.eval(B)
  u=[]
  for i in range(9):
   eig,Q=eigh(J[i],s.G[i])
   u.append(np.sqrt(max(0,-eig[0]))*Q[:,0])
  U=np.array(u)[:,:,None]
  E=s.eval(B+U@t(U))[0]
  print('gap reduction',eps,'error before/after new columns',np.sqrt(e),np.sqrt(E),flush=True)
  return U
