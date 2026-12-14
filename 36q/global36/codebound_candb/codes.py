# actual codewords: q23 value per pattern at each paid op in [LO,HI)
import sys;sys.path.insert(0,'/home/claude/deg');sys.path.insert(0,'/home/claude/q23')
import fsim,numpy as np
K=fsim.load('/home/claude/q23/candb.kmb');ops=K[-1]
LO,HI=int(sys.argv[1]),int(sys.argv[2])
pid=np.load('/home/claude/bs/pid.npy'); P=int(pid.max()+1)
rng=np.random.default_rng(7); sel=[]
for p in range(P):
    m=np.nonzero(pid==p)[0]; sel.append(rng.choice(m,64,replace=len(m)<64))
xs=(np.concatenate(sel)+1).astype(np.uint32); NS=len(xs)
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes((NS+7)//8,'little'),dtype=np.uint8),bitorder='little')[:NS]
paid=[i for i in range(LO,HI) if ops[i][0]&127 in (48,49,50)]
cols=[]
for i in paid:
    q=fsim.run(ops[:i],None,xs=xs)[0]; c=list(ops[i][1])[0]; b=unpack(q[c])
    cols.append([int(b[p*64:(p+1)*64].mean()>0.5) if b[p*64:(p+1)*64].min()==b[p*64:(p+1)*64].max() else 9 for p in range(P)])
print(' '.join(''.join(str(cols[k][p]) for k in range(len(paid))) for p in range(P)))
