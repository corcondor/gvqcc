import sys,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=1<<16
rng=np.random.default_rng(5)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
tape=read(sys.argv[1]); a,b,c=19419,19440,19445
s.apply(tape[:a])
W=[2,5,8,9,10,11,12,20,26,33]
print('coin-dependent wires at entry:',[i for i in range(36) if any(k for k in s.q[i] if k)])
print('q23,q15,q30 entry zero:',[s.q[i]=={} or s.q[i].get(frozenset(),0)==0 for i in (23,15,30)])
X=[s.q[i].get(frozenset(),0) for i in W]
s.apply(tape[a:b]); u=s.q[15]; s.apply(tape[b:c]); v=s.q[30]
print('c1 coin terms',[k for k in u if k],'c2 coin terms',[k for k in v if k])
u=u.get(frozenset(),0); v=v.get(frozenset(),0)
bits=lambda z: np.unpackbits(np.frombuffer(z.to_bytes(S//8,'little'),dtype=np.uint8),bitorder='little')
M=np.stack([bits(z) for z in X],1); cu=bits(u); cv=bits(v)
key=(M*(1<<np.arange(10))).sum(1)
tab={}
bad=0
for k,a1,a2 in zip(key,cu,cv):
    if k in tab and tab[k]!=(a1,a2): bad+=1
    tab[k]=(a1,a2)
print('distinct tuples',len(tab),'inconsistent',bad)
with open('/tmp/r10tab.txt','w') as f:
    for k,(a1,a2) in sorted(tab.items()): f.write(f'{k} {a1} {a2}\n')
