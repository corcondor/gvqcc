"""Extract local truth tables for a CSWAP group window: variables = data wires of the group + control value at each CSWAP.
Writes /tmp/cs_<a>.txt rows: varbits outbits (over distinct reachable tuples)."""
import sys,re,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=1<<16
rng=np.random.default_rng(9)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
tape=read(sys.argv[1]); a,b=int(sys.argv[2]),int(sys.argv[3])
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
s.apply(tape[:a])
g=lambda i: s.q[i].get(frozenset(),0)
data=sorted({int(x) for t in tape[a:b] if t.startswith('CSWAP') for x in re.findall(r'q(\d+)',t)[1:]})
# check data wires untouched by non-CSWAP gates except as linear (we take outputs at end)
touched=sorted({int(x) for t in tape[a:b] for x in re.findall(r'q(\d+)',t)})
other=[i for i in touched if i not in data]
pre=[g(i) for i in data]+[g(i) for i in other]; ctrls=[]
for j in range(a,b):
    if tape[j].startswith('CSWAP'):
        c=int(re.findall(r'q(\d+)',tape[j])[0]); ctrls.append(g(c))
    s.apply(tape[j:j+1])
post=[g(i) for i in data]
print('data',data,'ncsw',len(ctrls))
bits=lambda z: np.unpackbits(np.frombuffer(z.to_bytes(S//8,'little'),dtype=np.uint8),bitorder='little')
V=np.stack([bits(z) for z in pre],1)
print('other',other); O=np.stack([bits(z) for z in post],1)
kv=(V*(1<<np.arange(V.shape[1]))).sum(1); ko=(O*(1<<np.arange(O.shape[1]))).sum(1)
tab={}; bad=0
for x,y in zip(kv,ko):
    if x in tab and tab[x]!=y: bad+=1
    tab[x]=y
print('vars',V.shape[1],'distinct',len(tab),'inconsistent',bad)
with open(f'/tmp/csw_{a}.txt','w') as f:
    f.write(f'{V.shape[1]} {O.shape[1]} {len(tab)}\n')
    for x,y in sorted(tab.items()): f.write(f'{x} {y}\n')
