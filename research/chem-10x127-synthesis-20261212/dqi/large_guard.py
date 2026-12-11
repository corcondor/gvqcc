"""Algebraic singular-pivot sampling only. No masks, paid counts or simulator."""
from native import ghosts, gf
from direct_native import chart
from choose import tr
from schur import derivative_weights
from dqi import verify_submission_dqi as v
import numpy as np,json
from pathlib import Path
lg=np.array(gf.LOG,dtype=np.int32);ex=np.array(gf.EXP+[0]*8200,dtype=np.int32)
lg[0]=8190
def m(a,b):return ex[lg[a]+lg[b]]
def inv(a):return ex[4095-lg[a]]
def ev(p,x):
 y=0
 for a in p[::-1]:y=m(y,x)^a
 return y
def guard(p,a):
 p=p.copy()
 if a:
  for shift in (1,2,4,8,16,32):
   j=np.flatnonzero(np.arange(36)&shift)
   p[j^shift]^=m(gf.fpow(a,shift),p[j])
 z=ex[(lg[p]*2048)%4095];z[p==0]=0
 A=z[::2];B=z[1::2];nodes=np.arange(1,18)[:,None]
 u=ev(A,nodes);r=ev(B,nodes);lead=A[-1].copy()
 fail=np.zeros(p.shape[1],int)
 for k in range(17):
  pivot=k+1
  fail[(r[k]==0)&(fail==0)]=k*2+1
  t=m(u[k],inv(r[k]));lead^=t;u[k+1:]^=m(t,r[k+1:])
  dw=np.array(derivative_weights(tuple(range(k+1,18)),pivot)[1:],int)[:,None]
  diff=nodes[k+1:]^pivot;w=1
  for val in diff[:,0]:w=gf.mul(w,int(val))
  d=np.bitwise_xor.reduce(m(u[k+1:],dw),axis=0)^m(lead,w)
  fail[(d==0)&(fail==0)]=k*2+2
  u[k+1:]=m(u[k+1:],inv(diff))
  r[k+1:]=m(r[k+1:]^m(m(r[k],inv(d)),u[k+1:]),inv(diff))
 return fail
def main():
 probs=v.optimal_dqi_weights(4095,35,12,2016)**2
 fac=ghosts()
 data=[]
 for seed in [481234,578927]:
  rng=np.random.default_rng(seed);record=[]
  for batch in range(10):
   n=10240;weights=rng.choice(36,n,p=probs)
   xs=rng.integers(1,4096,(35,n))
   for j in range(1,35):
    while True:
     bad=(xs[:j]==xs[j]).any(axis=0)
     if not bad.any():break
     xs[j,bad]=rng.integers(1,4096,int(bad.sum()))
   p=np.zeros((36,n),np.int32);p[0]=1
   for j in range(35):
    sel=(j<weights)|((j==weights)&((35-weights)%2==1))
    q=m(p[:j+1],np.where(j<weights,xs[j],0))
    q[1:]^=p[:j];p[j+1]=p[j]*sel
    p[:j+1]=np.where(sel,q,p[:j+1])
   for j in range(17):
    sel=(35-weights)//2>j
    q=m(p[:,sel],fac[j]);q[1:]^=p[:-1,sel];q[2:]^=p[:-2,sel]
    p[:,sel]=q
   assert np.all(p[-1]==1)
   old=guard(p,0);idx=np.flatnonzero(old)
   alt=guard(p[:,idx],31);rem=idx[alt!=0]
   third=guard(p[:,rem],4)
   # Independent scalar check of all flagged second-chart failures, samples of both outcomes.
   for i in set([*range(3),*idx[:3],*rem]):
    P=p[:,i].tolist()
    for a in (0,31,4):
     ok,k,reason=chart(tr(P,a) if a else P)
     assert (0 if ok else 2*k+(1 if reason=='B' else 2))==guard(p[:,[i]],a)[0]
   record.append(dict(old=len(idx),after_two=len(rem),after_three=int(np.count_nonzero(third)),witnesses=[dict(index=int(i+batch*n),weight=int(weights[i]),roots=xs[:weights[i],i].tolist(),third_fails=bool(fail)) for i,fail in zip(rem,third)]))
  result=dict(seed=seed,n=102400,old=sum(t['old'] for t in record),after_two=sum(t['after_two'] for t in record),after_three=sum(t['after_three'] for t in record),witnesses=sum([t['witnesses'] for t in record],[]))
  data.append(result);print({k:v for k,v in result.items() if k!='witnesses'},flush=True)
 Path(__file__).with_name('large_guard.json').write_text(json.dumps(data,indent=1))
if __name__=='__main__':main()
