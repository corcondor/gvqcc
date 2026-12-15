from pathlib import Path
import hashlib
import kickmix as km
import numpy as np
import sys,random
from collections import Counter
N=3133452
mask=(1<<N)-1
def plane(i):
    k=1<<i; u=((1<<k)-1)<<k; k*=2
    while k<N+1: u|=u<<k; k*=2
    return (u>>1)&mask

def run(file,seed=None,out='parent.kmx',log=True):
    expected='05ce165096be21a3f80d7e106eb6595977730f99df17737ebc902c04f9072a36'
    fp=Path(file)
    assert hashlib.sha256(fp.read_bytes()).hexdigest()==expected
    c=km.Circuit.from_file(fp);c.to_file(out,format='kmx')
    lines=Path(out).read_text().splitlines()
    assert len(lines)==20658 and lines[22]=='REGISTER r0 "x"'
    Q=[plane(i) for i in range(22)]+[0]*14
    init=tuple(Q)
    rng=random.Random(seed)
    B=[0]*c.num_bits; conditions=[]; data={}; prod={}; ph={};coin={}; flags=Counter()
    active=1
    for l,line in enumerate(lines,1):
        if l in [4418,4493,13957,14072,14113,14136] or 13957<=l<14072 and line.startswith('CCX'): data[l]=tuple(Q)
        if l<24:continue
        words=line.split(); g=words[0]; condition=1
        if 'if' in words:
            k=words.index('if'); condition=B[int(words[k+1][1:])]; words=words[:k]
        if g=='PUSH_CONDITION': conditions.append(active);active&=condition;continue
        if g=='POP_CONDITION': active=conditions.pop();continue
        a=[int(w[1:]) for w in words if w[0]=='q']
        if 13957<=l<14072 and g in ['CZ','Z','NEG']:
            b=int(line.split('if b')[-1]);v=mask
            for i in a:v&=Q[i]
            ph[b]=ph.get(b,0)^v
        if not (active&condition):continue
        if g=='HMR':
            i=a[0]; j=int(words[2][1:]); B[j]=0 if seed is None else rng.randrange(2)
            if 274<=j<=283 or j in [475,476,477,1407,2124]:coin[j]=Q[i]
            Q[i]=0
        if g=='BIT_INVERT': B[int(words[1][1:])]^=1
        if g=='X': Q[a[0]]^=mask
        if g=='CX': Q[a[1]]^=Q[a[0]]
        if g=='CCX':
            z=Q[a[0]]&Q[a[1]]; Q[a[2]]^=z
            if 4418<=l<4493 or 13957<=l<14072:prod[l]=z
        if g=='SWAP': Q[a[1]],Q[a[0]]=Q[a[0]],Q[a[1]]
        if g=='CSWAP':
            v=(Q[a[1]]^Q[a[2]])&Q[a[0]]; Q[a[1]]^=v; Q[a[2]]^=v
    assert tuple(Q)==init
    if log:print('parent',expected,'shots',N,'seed',seed,'output RESTORED')
    return data,prod,ph,coin
def unpack(x):return np.unpackbits(np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little')[:N]
def word(q,ns):
    return sum((unpack(q[i]).astype('i4')<<j for j,i in enumerate(ns)),np.zeros(N,dtype='i4'))
def audit(d,p,h,c):
    base=[33,12,20,8,24,0]; reg=[3,4,19,2,11]
    Fwd=d[4418]; Phi=d[4493]; Rev=d[13957]; Out=d[14072]
    a,b,cc,dd,e,g=[unpack(Fwd[i]).astype('i4') for i in base]
    f=29+a+4*e+(1+2*dd)*(b+2*cc)+5*dd+g
    hi=word(Fwd,reg); s=hi+f
    print('s',s.min(),s.max(),'base from Fwd to Rev',[(i,(Rev[i]^Fwd[i]).bit_count()) for i in base])
    for t,Q in zip(('phi','rev','out'),(Phi,Rev,Out)):
        rw=word(Q,reg)
        print(t,'XOR s',np.unique(rw^(s&31),return_counts=True),'XOR H',np.unique(rw^hi,return_counts=True)[0][:5])
        print(t,'free wires',[i for i,v in enumerate(Q) if not v])
    R10=word(Fwd,base)+((s&15)<<6)
    reached=np.unique(R10).tolist()
    keys=word(Rev,base)+(((word(Rev,reg)^10)&15)<<6)
    print('logical vs physical^10',len(reached),np.count_nonzero(R10!=keys),'different counts',np.unique(keys[R10!=keys]).size)
    if list(Path('.').glob('reach.txt')):
        assert reached==[int(s.split()[1]) for s in Path('reach.txt').read_text().splitlines() if s.startswith('R10 ')]
    Path('reach.txt').write_text(''.join('R10 %d\n'%m for m in reached))
    print('deferred coin residual bit counts',[(k,(h[k]^c[k]).bit_count()) for k in h.keys()&c.keys()])
    print('physical/product windows',[(i,(p[i]).bit_count()) for i in p])
