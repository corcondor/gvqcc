"""Tighten the degree test when no post-arithmetic products are shared."""
import numpy as np
import subprocess
x,y=np.loadtxt('points.txt',dtype=int).T
P=[tuple(map(int,l.split()))for l in open('survive.txt')]
early=sorted([(a,b)for a,b in P if (a|b)<256],key=lambda u:(u[0]|u[1]).bit_count())
assert len(early)==288
parity=np.array([i.bit_count()%2 for i in range(256)])
for k,(a,b) in enumerate(early):
    z=(x%16384)*2+y+(parity[(x>>14)&a]<<15)+(parity[(x>>14)&b]<<16)
    z=np.unique(z)
    data=''.join(f'{i>>1} {i&1}\n'for i in z.tolist()).encode()
    p=subprocess.run(['./span','16','7'],input=data,capture_output=True,check=True)
    line=p.stdout.decode().splitlines()[-1].split()
    print(k,a,b,len(z),line[6],line[8],flush=True)
