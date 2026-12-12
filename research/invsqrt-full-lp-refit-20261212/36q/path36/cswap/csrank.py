"""Linear-span lower bound k >= rank[X,O]-rank X with X = ALL 36 wires at block entry, O = touched wires at exit."""
import sys,re,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N, insert
import sym
S=8192
rng=np.random.default_rng(2)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
tape=read(sys.argv[1])
blocks=[tuple(map(int,b.split('-'))) for b in sys.argv[2:]]
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
p=0
for a,b in blocks:
    s.apply(tape[p:a]); X=[q.get(frozenset(),0) for q in s.q]+[sym.ALL]
    s.apply(tape[a:b]); p=b
    T=sorted({int(m) for t in tape[a:b] for m in re.findall(r'q(\d+)',t)})
    O=[s.q[i].get(frozenset(),0) for i in T]
    B={}
    for v in X: insert(B,v,0)
    r=len(B)
    for v in O: insert(B,v,0)
    k=sum(1 for t in tape[a:b] if t.split()[0] in ('CCX','CSWAP','CCZ') and ' if ' not in t)
    kc=sum(1 for t in tape[a:b] if t.split()[0] in ('CCX','CSWAP','CCZ') and ' if ' in t)
    print(f'[{a},{b}) paid_uncond={k} cond={kc} lb0_allwires={len(B)-r}',flush=True)
