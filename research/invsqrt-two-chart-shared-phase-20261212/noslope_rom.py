"""Numerical candidate: common seven-bit midpoint square, no correction ROM."""
import math,json,numpy as np
from pathlib import Path
from fit_shared import I,D,ref
from product_phase import params

def run():
 out=[]
 square=(2*(I>>9)-127)**2
 for j in (1,2):
  v,tol=ref(j)
  _,a=params(1,j)
  true=a[2]*.5
  a0=(a[0]+D*a[1]*2.**-21)/1024
  raw=round(a[3]*1024)*square
  best=None
  for g in range(round(65536*true)-4,round(65536*true)+5):
   for b in (-8192,-4096,0,4096,8192):
    y=(g*D+raw+32768+b)>>16
    if abs(y).max()>=4096:continue
    er=abs(a0+D*y*2.**-51-v)/tol
    if best is None or er.max()<best['ratio']:
      best=dict(chart=j,a=g,bias=b,quad=round(a[3]*1024),ratio=float(er.max()),w=y)
  w=best.pop('w')
  for K in (0,10,11,12,13):
    z=np.zeros(65536)
    for a1 in range(16):
     for a2 in range(min(13,K-a1)):
      e=(D>>a1)&1;f=(w>>a2)&1
      sign=-1 if (a1==15)^(a2==12) else 1
      z+=(.5*(e+f)-.25-e*f)*sign*(1<<(a1+a2))
    r=abs(a0+(D*w+z)*2.**-51-v)/tol
    d=best|dict(cut=K,ratio=float(r.max()),above=int((r>1).sum()))
    out.append(d);print(d)
 Path('table_free.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
