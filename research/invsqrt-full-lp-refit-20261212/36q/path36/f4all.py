import sys,struct,subprocess,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=1<<16; W=S//64
rng=np.random.default_rng(4)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
tape=read(sys.argv[1]); H=16068; t=int(sys.argv[2])
s.apply(tape[:H]); f=s.q[23].get(frozenset(),0)
if t>H: s.apply(tape[H:t])
X=[q.get(frozenset(),0) for q in s.q]
live=[i for i in range(36) if X[i] not in (0,sym.ALL) and (t>H or i!=23)]
print('t',t,'live',len(live),live,flush=True)
with open('/tmp/f4all.bin','wb') as fh:
    fh.write(struct.pack('<iii',W,len(live),1))
    for z in [X[i] for i in live]+[f]: fh.write(z.to_bytes(W*8,'little'))
print(subprocess.run(['./deg4','/tmp/f4all.bin','4'],capture_output=True,text=True).stdout.strip(),flush=True)
