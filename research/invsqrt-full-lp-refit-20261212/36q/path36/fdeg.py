"""Degree of the b1403 erased value f (q23 at HMR) over all live wires, at several times."""
import sys,struct,subprocess,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=int(sys.argv[2]); W=S//64
rng=np.random.default_rng(3)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
tape=read(sys.argv[1]); H=16068
times=sorted(set(int(t) for t in sys.argv[3].split(',')))
s.apply(tape[:min(times[0],H)]); p=min(times[0],H)
s.apply(tape[p:H]); f=s.q[23]
print('f coin terms',[k for k in f if k]); f=f.get(frozenset(),0)
# replay again for each time (cheap enough)
for t in times:
    s2=State()
    for i in range(22): s2.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
    s2.apply(tape[:t])
    X=[q.get(frozenset(),0) for q in s2.q]+[sym.ALL]
    if t>H: X=[x for i,x in enumerate(X)]  # f no longer stored after HMR
    with open('/tmp/f.bin','wb') as fh:
        fh.write(struct.pack('<iii',W,len(X),1))
        for z in X+[f]: fh.write(z.to_bytes(W*8,'little'))
    o=subprocess.run(['./deg','/tmp/f.bin','3'],capture_output=True,text=True).stdout
    print('t',t,o.replace('\n',' | '),flush=True)
