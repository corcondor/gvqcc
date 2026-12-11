import itertools,numpy as np,json
from pathlib import Path
from product_phase import params
I=np.arange(65536,dtype=np.int64)
D=I-32768
F=20; W=13
DEFAULT=((1,3),(-1,7))

def ref(j):
 x=2097152+j*65536+I
 y=1/np.sqrt(x)
 return y,y*2.**-24

def model(j,r,slopes,K,table=None):
 l=I&((1<<(16-r))-1)
 B=sum(s*(l>>n) for s,n in slopes)
 _,a=params(1,j)
 g,tol=ref(j)
 coeff=D*2.**(-21-F-10)
 off=(a[0]+D*a[1]*2.**-21)/1024
 if table is None:
  # Cubic values furnish initial estimate. A weighted minimax discrete
  # selection then optimizes the phase, independently within each bin.
  d=D*2.**-21
  pred=np.round((d*(a[2]+d*a[3]))*2.**F).astype(np.int64)
  t0=np.rint(np.median((pred-B).reshape(1<<r,-1),axis=1)).astype(int)
  tab=[]
  for i,m in enumerate(t0):
   j0=(i<<(16-r)); j1=(i+1)<<(16-r)
   cand=np.arange(m-10,m+11)
   w=B[j0:j1]+cand[:,None]
   y=off[j0:j1]+coeff[j0:j1]*w
   err=(abs(y-g[j0:j1])/tol[j0:j1]).max(axis=1)
   tab.append(int(cand[err.argmin()]))
  table=tab
 w=B+np.take(table,I>>(16-r))
 acc=np.zeros(len(I))
 for a in range(16):
  for b in range(min(W,K-a)):
   u=(D>>a)&1;v=(w>>b)&1
   sign=-1 if (a==15)^(b==W-1) else 1
   acc+=sign*(1<<(a+b))*(.5*(u+v)-.25-u*v)
 y=off+(D*w+acc)*2.**(-21-F-10)
 ms=tol-abs(y-g)
 return dict(table=table,raw_delta=np.array(w),approx=y,worst=float((abs(y-g)/tol).max()),margin=float(ms.min()))

def fit():
 opts=[]
 charts=(1,2)
 T=[DEFAULT,((1,3),(-1,6)),((1,3),(-1,7),(-1,9)),((1,3),(-1,7),(-1,8)),((1,3),(-1,8)),((1,3),(-1,6),(1,8)),((1,3),(-1,8),(-1,7)),((1,3),)]
 for r in (5,6,7,8):
  for sl in T:
   vals=[model(j,r,sl,0) for j in charts]; tables=[x['table'] for x in vals]
   if any(abs(x['raw_delta']).max()>=4096 for x in vals):continue
   err=max(x['worst'] for x in vals)
   if err>1:continue
   for cut in (10,11,12,13,0):
    res=[model(j,r,sl,cut,t) for j,t in zip(charts,tables)]
    w=max(x['worst'] for x in res)
    if w<=.98:
     opts.append(dict(charts=charts,r=r,slopes=sl,cut=cut,ratio=w,tables=tables,chart_ratios=[x['worst'] for x in res]))
 if not opts:raise RuntimeError('none')
 opts.sort(key=lambda x:(x['r'],len(x['slopes']),-x['cut'],x['ratio']))
 for q in opts[:8]:print({k:v for k,v in q.items() if k!='tables'},flush=True)
 Path('fit.json').write_text(json.dumps(opts[0],indent=2)+'\n')
if __name__=='__main__':fit()
