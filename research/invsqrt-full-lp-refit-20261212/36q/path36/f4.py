import sys,struct,subprocess,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=16384; W=S//64
rng=np.random.default_rng(3)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
tape=read(sys.argv[1]); H=16068
s.apply(tape[:H]); f=s.q[23].get(frozenset(),0)
X=[q.get(frozenset(),0) for q in s.q]
live=[i for i in range(36) if X[i] not in (0,sym.ALL) and i!=23]
print('live',live)
g=[6,5,10,26,24]
others=[i for i in live if i not in g]
def test(idx,d):
    with open('/tmp/f4.bin','wb') as fh:
        fh.write(struct.pack('<iii',W,len(idx),1))
        for z in [X[i] for i in idx]+[f]: fh.write(z.to_bytes(W*8,'little'))
    return subprocess.run(['./deg4','/tmp/f4.bin',str(d)],capture_output=True,text=True).stdout.strip()
print('g only D4',test(g,4)); print('g only D5',test(g,5))
r=np.random.default_rng(1)
for trial in range(int(sys.argv[2])):
    sub=g+sorted(r.choice(others,15,replace=False).tolist())
    o=test(sub,4); print(trial,sub,o,flush=True)
