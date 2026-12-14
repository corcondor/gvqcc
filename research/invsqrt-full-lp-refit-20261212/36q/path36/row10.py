import sys,struct,subprocess,numpy as np, re
L='/home/claude/path/research/invsqrt36-conditional-arithmetic-20261212/late'
sys.path.insert(0,L)
from cert import State, read
from search import N
import sym
S=16384
rng=np.random.default_rng(11)
xs=np.concatenate([np.arange(1,S//2+1),rng.integers(S//2+1,N+1,S-S//2)]).astype(np.uint32)
sym.N=S; sym.ALL=(1<<S)-1; sym.ONE=sym.scalar(sym.ALL)
s=State()
for i in range(22): s.q[i]=sym.scalar(int.from_bytes(np.packbits((xs>>i)&1,bitorder='little'),'little'))
tape=read(sys.argv[1]); a,b,c=19419,19440,19445
s.apply(tape[:a])
X=[q.get(frozenset(),0) for q in s.q]
s.apply(tape[a:b]); u=s.q[15].get(frozenset(),0)
s.apply(tape[b:c]); v=s.q[30].get(frozenset(),0)
W=S//64
def run(idx,T,d=3):
    with open('/tmp/r10.bin','wb') as f:
        Xs=[X[i] for i in idx]+[sym.ALL]
        f.write(struct.pack('<iii',W,len(Xs),len(T)))
        for z in Xs+T: f.write(z.to_bytes(W*8,'little'))
    return subprocess.run(['./deg','/tmp/r10.bin',str(d)],capture_output=True,text=True).stdout.replace('\n',' | ')
touched=sorted({int(m) for t in tape[a:c] for m in re.findall(r'q(\d+)',t)})
print('touched',touched)
print('touched-only', run(touched,[u,v]))
# which extra wire makes v drop into D3? greedy
rest=[i for i in range(36) if i not in touched]
for i in []:
    o=run(touched+[i],[v]);
    if 'D3 rank' in o and o.split('D3')[1].find('t0:in')>=0: print('adds',i,o)
# value equalities: is any wire equal (as function) to a product/affine of touched?
np.save('/tmp/r10X.npy',np.array([0]))
cur=list(range(36))
def inD3(idx): o=run(idx,[v]); return o.split('D3')[1].find('t0:in')>=0
print('all',inD3(cur))
for i in list(cur):
    t=[j for j in cur if j!=i]
    if inD3(t): cur=t
print('minimal set for v in D3:',cur)
print(run(cur,[u,v]))
