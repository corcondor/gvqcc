# signatures: per pattern, 64 random samples; wire values at LO and HI
import sys;sys.path.insert(0,'/home/claude/deg');sys.path.insert(0,'/home/claude/q23')
import fsim,numpy as np
K=fsim.load('/home/claude/q23/candb.kmb');ops=K[-1]
LO,HI=int(sys.argv[1]),int(sys.argv[2]); wires=[int(a) for a in sys.argv[3].split(',')]
pid=np.load('/home/claude/bs/pid.npy'); P=int(pid.max()+1)
rng=np.random.default_rng(7)
sel=[]
for p in range(P):
    m=np.nonzero(pid==p)[0]; sel.append(rng.choice(m,64,replace=len(m)<64))
idx=np.concatenate(sel); xs=(idx+1).astype(np.uint32)
NS=len(xs)
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
qa=fsim.run(ops[:LO],None,xs=xs)[0]; qb=fsim.run(ops[:HI],None,xs=xs)[0]
print(P,len(wires))
for q in (qa,qb):
    for p in range(P):
        row=[]
        for w in wires:
            b=unpack(q[w])[p*64:(p+1)*64].astype(np.uint64)
            row.append(int((b<<np.arange(64,dtype=np.uint64)).sum()))
        print(' '.join(str(v) for v in row))
