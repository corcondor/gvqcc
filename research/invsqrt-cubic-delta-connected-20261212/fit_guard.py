import json,numpy as np,itertools,math
from product_phase import params
from pathlib import Path

def init(p,j,guard):
 f,a=params(p,j); F=f+guard
 i=np.arange(65536,dtype=np.int64);d=i-32768
 m=1+j/32+i*2.**-21; ref=1/np.sqrt((1<<p)*m);tol=ref*2.**-24
 scale=2.**(-21-F);w=12+guard
 # A leading dyadic slope plus two optional correction shifts. Constants
 # are chosen globally per chart, rather than by shot or a verifier seed.
 aim=a[2]*2.**(F-21)
 def approx(cs):return sum(s*2.**(-k) for s,k in cs)
 opts=sorted([[(1,k)] for k in range(1,11)]+[[(1,k),(s,l)] for k in range(1,9) for l in range(k+1,15) for s in (-1,1)]+
      [[(1,k),(s,l),(t,m)] for k in range(1,8) for l in range(k+1,13) for m in range(l+1,16) for s,t in itertools.product((-1,1),repeat=2)],
       key=lambda cs:abs(approx(cs)-aim))[:8]
 f3=np.floor((a[2]+a[3]*((i&~511)+256-32768)*2.**-21)*2.**19+.5)*2.**-19
 goal=np.floor(((i&~1)+1-32768)*f3*scale*2.**(2*(21+F)-42)+.5).astype(np.int64)
 out=[]
 # Fixed phase coefficient offset can correct a mean quantization shift.
 for cs in opts:
  base=sum(s*(d>>k) for s,k in cs)
  for r in (4,5,6,7):
   for b0 in (0.,):
    mid=np.floor(np.median((goal-base).reshape(1<<r,-1),axis=1)).astype(np.int64)
    tab=[]
    vals=[]
    # constraint search vectorized across chart: integer value closest to
    # the minmax solution, rather than just rounding the local midpoint.
    L=16-r
    raw0=a[0]+b0+d*a[1]*2.**-21+d*base*scale-ref
    delta=d*scale
    for hi in range(1<<r):
     sl=slice(hi<<L,(hi+1)<<L)
     ts=np.arange(mid[hi]-12,mid[hi]+13)
     v=(np.abs(raw0[sl][None,:]+ts[:,None]*delta[sl][None,:])/tol[sl][None,:]).max(axis=1)
     q=int(v.argmin());tab.append(int(ts[q]));vals.append(float(v[q]))
    W=base+np.take(tab,i>>(16-r))
    if abs(W).max()>=1<<(w-1):continue
    out.append(dict(p=p,j=j,guard=guard,F=F,w=w,r=r,slopes=cs,table=tab,
                    ratio=max(vals),base_base=0,amplitude=int(abs(W).max())))
 return out

if __name__=='__main__':
 out=[]
 for p,j in [(1,0),(1,1),(1,2),(0,6)]:
  rows=sum([init(p,j,g) for g in (1,2)],[])
  ok=[x for x in rows if x['ratio']<=.96]
  rows.sort(key=lambda x:(x['ratio'],x['r']))
  print('chart',p,j,'minimum',[(x['guard'],x['r'],x['slopes'],round(x['ratio'],4),x['amplitude']) for x in rows[:4]],flush=True)
  if ok:
   ok.sort(key=lambda x:(x['r'],len(x['slopes']),x['guard'],x['ratio']))
   v=ok[0];print('picked',v['guard'],v['r'],v['slopes'],v['ratio'],min(v['table']),max(v['table']),flush=True)
   out.append(v)
 Path('guard_fit.json').write_text(json.dumps(out,indent=2)+'\n')
