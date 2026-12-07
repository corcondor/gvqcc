# SPDX-License-Identifier: Apache-2.0
from parent501 import raw
from collections import deque
ls=raw.decode().splitlines()
q={i:1<<j for j,i in enumerate(list(range(6))+list(range(13,19))+list(range(6,12)))}
prods=[]
for line in ls[82:343]:
    p=line.split();op=p[0];w=[int(x[1:]) for x in p[1:] if x.startswith('q')]
    if op=='CX':q[w[1]]^=q[w[0]]
    elif op=='X':q[w[0]]^=1<<28
    elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
    elif op=='CCX':
        a,b=[q[i] for i in w[:2]]
        assert not (a|b)&(((1<<28)-1)^4095)
        prods.append((a,b));q[w[2]]^=1<<(18+len(prods)-1)
    else:raise ValueError(line)
assert len(prods)==10
assert all(q[i]==1<<j for j,i in enumerate(list(range(6))+list(range(13,19))))
outs=[q[i]^(1<<(12+i-6)) for i in range(6,12)]
assert all(not t&(((1<<18)-1)^4095) for t in outs)
prodout=[sum(((t>>(18+j))&1)<<i for i,t in enumerate(outs)) for j in range(10)]
planes=sorted({tuple(sorted([a,b,a^b])) for a in range(1,8) for b in range(a+1,8)})
coverage=[]
for p in planes:
    cov=sum(1<<i for i,(a,b) in enumerate(prods) if a>>9&7 in (0,)+p and b>>9&7 in (0,)+p)
    coverage.append(cov)
    print('plane',p,'products',[i for i in range(10) if cov>>i&1])
from itertools import permutations
for k in range(1,8):
    sol=[]
    for path in permutations(range(7),k):
        cov=0
        for j in path:cov|=coverage[j]
        if cov==1023 and len(set().union(*(set(planes[j]) for j in path)))==7:sol.append(path)
    if sol:break
assert k==3 and len(sol)==6
print('minimal planes',k,'paths',len(sol),'example',[planes[j] for j in sol[0]])
truth={i:sum(1<<x for x in range(64) if (x>>i)&1) if i<6 else 0 for i in range(19)}
ALL=(1<<64)-1
for line in ls[15:82]:
    p=line.split();op=p[0];w=[int(x[1:]) for x in p[1:] if x.startswith('q')]
    if op=='CX':truth[w[1]]^=truth[w[0]]
    elif op=='X':truth[w[0]]^=ALL
    elif op=='SWAP':truth[w[0]],truth[w[1]]=truth[w[1]],truth[w[0]]
    elif op=='CCX':truth[w[2]]^=truth[w[0]]&truth[w[1]]
    else:raise ValueError(line)
features=[truth[i] for i in list(range(6))+list(range(13,19))]+[ALL]
def val(a):
    t=0
    for i,v in enumerate(features):
        if (a>>i)&1:t^=v
    return t
assert all(a<4096 and b<4096 for a,b in prods)
assert all(t>>28==0 for t in outs)
from pathlib import Path
Path(__file__).with_name('data.txt').write_text(' '.join(str(x) for x in features)+'\n'+'\n'.join(f'{a} {b} {c}' for (a,b),c in zip(prods,prodout))+'\n')
