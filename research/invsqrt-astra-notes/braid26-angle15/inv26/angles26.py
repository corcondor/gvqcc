"""Bound arbitrary low-bit recoding on a fixed no-wrap branch. Build exact rational LP dual witnesses."""
import numpy as np, hashlib, json,sys,math
from fractions import Fraction as F
from pathlib import Path
def load():
 import os
 v=Path('../archive/old/r17/ver/official_verifiers/invsqrt').resolve()
 p=Path.cwd();saved_args=sys.argv
 os.chdir('../archive/dac_final')
 sys.argv=['angles26.py','R22',str(v)]
 ns={};exec(Path('../newt/validate8.py').read_text(),ns)
 os.chdir(p);sys.argv=saved_args
 w,vec=zip(*sorted(((f-2)*(1<<63),t)for t,f in ns['rot']))
 return np.array([ns['limbs'](t)for t in vec],dtype=np.uint8),w,ns['err'],ns['tol'].astype(np.int64)
def dual(A,w,E,tol,k):
 from scipy.optimize import linprog
 import sympy as sp
 W=[-t for t in w[-k:]]
 m=A[:-k];total=sum(W)
 # Multiply by 1e-6 only in the separation oracle
 E0=(E+np.array(list(map(float,W)))@A[-k:])*1e-6
 d=tol*1e-6
 J=np.argsort(d-np.maximum(E0-float(total)*1e-6,-E0))[:2000]
 for _ in range(20):
  M=m[:,J].T.astype(float)
  U=np.r_[np.c_[M,np.ones(len(J))],np.c_[-M,np.ones(len(J))]]
  v=np.r_[d[J]-E0[J]+float(total)*1e-6,d[J]+E0[J]]
  cost=np.r_[np.zeros(len(m)),-1]
  L=linprog(cost,A_ub=U,b_ub=v,bounds=(None,None))
  if not L.success:
   J=np.unique(np.r_[J,np.arange(0,len(d),293)])
   continue
  r=np.flatnonzero(L.ineqlin.marginals<-1e-8)
  mat=sp.Matrix(U[r].astype(int).T)
  y=mat.gauss_jordan_solve(sp.Matrix(-cost.astype(int)))[0]
  rows=[(int(J[i%len(J)])+1,1 if i<len(J) else -1,str(F(t)))for i,t in zip(r,y)]
  assert all(F(t)>0 for x,s,t in rows)
  V=E0+L.x[:-1]@m
  margin=d-np.maximum(V-float(total)*1e-6,-V)
  if margin.min()>=-L.fun-1e-5:
   digits=np.array([sum(float(W[j])*(c>>j&1)for j in range(k))for c in range(1<<k)])*1e-6
   dist=np.abs(V)
   for x in digits[1:]:np.minimum(dist,np.abs(V-x),out=dist)
   print('free bits',k,'continuous fit',-L.fun,'discrete checked',float((d-dist).min()),'current-code violations',int(np.sum(d-np.abs(E*1e-6+L.x[:-1]@m)<83.934523)))
   return rows
  J=np.unique(np.r_[J,np.argpartition(margin,400)[:400]])
 raise RuntimeError('LP did not converge')
def verify(A,w,E,tol,k,rows):
 assert sum(F(t)for x,s,t in rows)==1
 assert all(sum(F(t)*s*int(a[x-1])for x,s,t in rows)==0 for a in A[:-k])
 hi=F(0)
 for x,s,t in rows:
  assert s in (1,-1)and F(t)>0
  e0=int(E[x-1])-sum(w[j]*int(A[j,x-1])for j in range(-k,0))
  hi+=F(t)*(int(tol[x-1])-s*e0-(sum(w[-k:])if s==1 else 0))
 # Initial and final phase rounding give at most 1 unit of aggregate slack.
 print('k',k,'witness rows',len(rows),'integer upper',math.floor(hi+1),'upper exact with rounding',str(hi+1),flush=True)
 return math.floor(hi+1)
if __name__=='__main__':
 A,w,err,tol=load()
 need=math.ceil(58803291*2**(float((F(975703,32768)-4*F(2597,512))*9)/(9*.56*33)))
 print('required minimum margin at current costs',need)
 for k in (1,2,3):
  p=Path(f'dual26_{k}.json')
  if '--make' in sys.argv:p.write_text(json.dumps(dual(A,w,err,tol,k)))
  limit=verify(A,w,err,tol,k,json.loads(p.read_text()))
  if k==1:assert limit<need
