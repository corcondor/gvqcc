"""Numerical only: one common midpoint square over all normalized charts."""
import numpy as np,json
from pathlib import Path
from product_phase import params
b=np.arange(65536,dtype=np.int64)
d=b-32768
h=((2*(b>>9)-127)**2).astype(np.int64)
results=[]
for p in range(2):
 for j in range(32):
    _,a=params(p,j)
    m=1+j/32+b*2.**-21
    truth=1/np.sqrt((1<<p)*m)
    tol=truth*2.**-24
    for F in (20,19):
        L=round(a[2]*2.**(F-5))
        Q=round(a[3]*2.**(F-10))
        w=(L*d+Q*h+32768)>>16
        if int(abs(w).max())<4096:break
    assert int(abs(w).max())<4096
    exact=a[0]+d*a[1]*2.**-21
    row={'parity':p,'chart':j,'F':F,'linear':L,'quadratic':Q,'amplitude':int(abs(w).max())}
    for K in (0,11,12,13):
        adjust=np.zeros(len(b))
        for i in range(K):
            n=min(K-i,13);mask=(1<<n)-1
            z=w&mask;s=mask
            if n==13:
                z=z-2*(w&4096);s-=8192
            x=(d>>i)&1
            adjust+=(1<<i)*((.5*x-.25)*s+(.5-x)*z)
        err=abs(exact+(d*w+adjust)*2.**(-21-F)-truth)/tol
        row[str(K)]={'worst':float(err.max()),'bad':int((err>1).sum())}
    results.append(row)
for K in (0,11,12,13):
 z=max(results,key=lambda r:r[str(K)]['worst'])
 print(K,z['parity'],z['chart'],z[str(K)]['worst'],sum(r[str(K)]['bad'] for r in results))
Path('extension.json').write_text(json.dumps(results,indent=2)+'\n')
