"""Degree certificate for the true output of each carry row. Original InvSqrt builder Syed Asad Ali.
Each row computes t=MAJ, c1=MAJ(.,.,t), c2=MAJ(.,.,c1) and only c2 (q15) survives into q24.
Test: is c2 in the span of degree<=d products of all live wires at row entry (Schnorr: MC>=deg-1)."""
import sys,struct,subprocess,numpy as np
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=int(sys.argv[2]) if len(sys.argv)>2 else 32768
rng=np.random.default_rng(11)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22):
    s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
tape=read(sys.argv[1]); off=int(sys.argv[3]) if len(sys.argv)>3 else 94
rows=[(18308,18322,18326,7,15),(18349,18360,18364,7,15),(18388,18399,18403,7,15),(18427,18438,18442,7,15),
      (18466,18477,18481,7,15),(18505,18517,18521,7,15),(18915,18934,18939,7,15),(19032,19050,19055,7,30),
      (19167,19187,19192,7,15),(19325,19346,19351,15,30)]
W=S//64; p=0
def dump(X,T,fn):
    with open(fn,'wb') as f:
        f.write(struct.pack('<iii',W,len(X),len(T)))
        for v in X+T: f.write(v.to_bytes(W*8,'little'))
for a,b,c,i,j in rows:
    a+=off;b+=off;c+=off
    s.apply(tape[p:a]); assert tape[a].startswith('CCX ') and tape[a].endswith(' q23'),tape[a]
    X=[q.get(frozenset(),0) for q in s.q]+[sym.ALL]
    s.apply(tape[a:b]); u=s.q[i].get(frozenset(),0)
    s.apply(tape[b:c]); v=s.q[j].get(frozenset(),0)
    dump(X,[u,v,u^v],'/tmp/row.bin')
    out=subprocess.run(['./deg','/tmp/row.bin','3'],capture_output=True,text=True).stdout
    print('row',a-off,'path36@',a,out.replace('\n',' | '),flush=True)
    p=c
