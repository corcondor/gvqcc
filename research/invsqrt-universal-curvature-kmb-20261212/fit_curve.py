import itertools, json, math, numpy as np
from pathlib import Path
from scipy.optimize import linprog
from product_phase import params
from fit_shared import ref
B=np.arange(65536,dtype=np.int64)
D=B-32768
N=2*(B>>9)-127
S=np.abs(N)
V=1+2*np.arange(64,dtype=np.int64)
T=4e-11
X=D/32768.
H=2.**-51

def shiftbasis(j):
 _,a=params(1,j)
 g=a[2]/2
 cand=[[(1,3)]]
 # Sparse slopes near the desired A2. Optimization and exact acceptance
 # below use every legal input in the chart.
 for n in (1,2,3,4):
  candidates=[]
  for ks in itertools.combinations(range(4,17),n):
   for signs in itertools.product((-1,1),repeat=n):
    sl=[(1,3)]+list(zip(signs,ks))
    approx=sum(s*2.**-k for s,k in sl)
    if abs(approx-g)<1.8e-4:candidates.append((abs(approx-g),sl))
  candidates.sort()
  cand.extend([p[1] for p in candidates[:15]])
 return cand

def masked(d,w,K):
 y=np.zeros(np.broadcast_shapes(np.shape(d),np.shape(w)))
 for i in range(K):
  n=min(K-i,13); mask=(1<<n)-1
  s=w&mask
  if n==13:s=s-2*(s&4096);mask-=8192
  a=(d>>i)&1
  y+=((.5*a-.25)*mask+(.5-a)*s)*(1<<i)
 return y

def fit(err,tol):
 rad=tol/T;u=err/T
 xx=np.stack([np.ones_like(X),X],axis=1)
 ix=np.arange(0,len(X),97)
 ix=np.r_[ix,65535]
 c=np.zeros(3)
 for _ in range(12):
  x=xx[ix];r=rad[ix];base=u[ix]
  A=np.vstack([np.c_[-x,-r],np.c_[x,-r]])
  b=np.r_[-base,base]
  z=linprog([0,0,1],A_ub=A,b_ub=b,bounds=[(None,None),(None,None),(0,None)],method='highs')
  assert z.success
  c=z.x
  E=(u-c[0]-c[1]*X)/rad
  k=int(abs(E).argmax());gap=abs(E[k])-c[2]
  if gap<1e-6:break
  ix=np.r_[ix,np.argpartition(abs(E),-16)[-16:]]
 return float(np.max(abs(E))),c[:2]*T

def chart(j,Q,K):
 _,A=params(1,j);base_linear=(A[0]+D*A[1]*2.**-21)*2.**-10
 target,tol=ref(j)
 M=np.rint(Q*S*S/65536).astype(np.int64)
 out=[]
 # Short list of slopes by cheap raw phase fit. Retune the two linear
 # phase constants for the best cases with exact worst-input constraints.
 sho=[]
 for sl in shiftbasis(j):
  w=M+sum(s*(D>>k) for s,k in sl)
  if abs(w).max()>=4096:continue
  e=target-(base_linear+(D*w+masked(D,w,K))*H)
  # LP is only in 2 variables; prescreen with sparse points and then
  # attest full chart for every promising candidate.
  score=np.max(np.abs(e-e.mean())/tol)
  sho.append((float(score),sl,e))
 sho.sort(key=lambda x:(x[0],len(x[1])))
 # Keep candidates from every cost tier.
 trylist=[]
 for n in (2,3,4,5):
  trylist.extend([x for x in sho if len(x[1])==n][:3])
 for _,sl,e in trylist:
  v,cc=fit(e,tol)
  # quantize once for the circuit, preserving dyadic phase constants.
  a0=float(np.rint((A[0]+cc[0]*1024)*2.**39)/2.**39)
  a1=float(np.rint((A[1]+cc[1]*65536)*2.**36)/2.**36)
  y=base_linear + e*0
  # recompute residual using quantized A0/A1 on the entire chart
  pred=target-e+(a0-A[0]+D*(a1-A[1])*2.**-21)*2.**-10
  ratio=float(np.max(abs(pred-target)/tol))
  margin=float(np.min(tol-abs(pred-target)))
  out.append(dict(j=j,slopes=sl,ratio=ratio,margin=margin,A0=a0,A1=a1))
 return out

def main():
 cases=[]
 requests=[(K,Q) for K in (11,12,13) for Q in (-193,-186,-180,-174)] + [(K,Q) for K in (14,15) for Q in (-196,-193,-189,-186,-183,-180,-176,-174)]
 for K,Q in requests:
   t=[chart(j,Q,K) for j in (1,2)]
   m=[]
   for a,b in itertools.product(*t):
    if max(a['ratio'],b['ratio'])>=.99995:continue
    common=set(map(tuple,a['slopes']))&set(map(tuple,b['slopes']))
    count=len(common)+len(a['slopes'])+len(b['slopes'])-2*len(common)
    m.append((count,max(a['ratio'],b['ratio']),a,b))
   if m:
    choices=[min(m,key=lambda r:r[:2]),min(m,key=lambda r:(r[1],r[0]))]
    for c,mx,a,b in choices:
     row=dict(cut=K,Q=Q,table=[round(Q*int(k)*int(k)/65536) for k in V],steps=c,ratio=mx,charts=[a,b])
     if row not in cases:cases.append(row);print(K,Q,c,mx,[x['slopes'] for x in (a,b)],flush=True)
   else:print('infeasible',K,Q,[min(x['ratio'] for x in z) for z in t],flush=True)
 Path('curve_fit.json').write_text(json.dumps(cases,indent=2)+'\n')
if __name__=='__main__':main()
