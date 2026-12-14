# gen.py LO HI indwires groupwires garbage_wires(comma) N seed
# outputs: n N ; A rows (n wires x N bits as hex words) ; targets for data group wires; E basis (all wires at HI except garbage) ; ops converted ; Lf,kf
import sys;sys.path.insert(0,'/home/claude/deg');sys.path.insert(0,'/home/claude/q23')
import fsim,numpy as np
K=fsim.load('/home/claude/q23/candb.kmb');ops=K[-1]
LO,HI=int(sys.argv[1]),int(sys.argv[2])
IND=[int(a) for a in sys.argv[3].split(',')]; GRP=[int(a) for a in sys.argv[4].split(',')]; GAR=[int(a) for a in sys.argv[5].split(',')]
N=int(sys.argv[6]); rng=np.random.default_rng(int(sys.argv[7]))
pid=np.load('/home/claude/bs/pid.npy'); P=int(pid.max()+1)
sel=[]; per=N//P
for p in range(P):
    m=np.nonzero(pid==p)[0]; sel.append(rng.choice(m,per,replace=len(m)<per))
rest=N-per*P; sel.append(rng.choice(np.nonzero(pid==4)[0],rest))
xs=(np.concatenate(sel)+1).astype(np.uint32)
W=IND+GRP; n=len(W); idx={w:i for i,w in enumerate(W)}
qa=fsim.run(ops[:LO],None,xs=xs)[0]; qb=fsim.run(ops[:HI],None,xs=xs)[0]
HE=int(sys.argv[8]) if len(sys.argv)>8 else HI
qe=fsim.run(ops[:HE],None,xs=xs)[0]
mask=(1<<N)-1
def hx(v): return ' '.join('%016x'%((v>>(64*j))&0xffffffffffffffff) for j in range(N//64))
out=[f"{n} {N} {len(IND)}"]
out.append(' '.join(map(str,W)))
for w in W: out.append(hx(qa[w]&mask))
for w in W: out.append(hx(qb[w]&mask))   # targets (ind ignored, garbage ignored)
Ew=[w for w in range(len(qe)) if w not in GAR]
out.append(str(len(Ew)))
for w in Ew: out.append(hx(qe[w]&mask))
# convert ops
L=[1<<i for i in range(n)]; k=[0]*n
def inv(M):
    A=list(M); I=[1<<i for i in range(n)]
    for c in range(n):
        p=next(r for r in range(c,n) if A[r]>>c&1); A[c],A[p]=A[p],A[c]; I[c],I[p]=I[p],I[c]
        for r in range(n):
            if r!=c and A[r]>>c&1: A[r]^=A[c]; I[r]^=I[c]
    return I
cops=[]
def cx(c,t): L[t]^=L[c]; k[t]^=k[c]
def ccx(c1,c2,t):
    Li=inv(L); u=0
    for i in range(n):
        if Li[i]>>t&1: u|=1<<i
    cops.append((u,L[c1],k[c1],L[c2],k[c2]))
for i in range(LO,HI):
    v,w,m,c=ops[i]; v&=127; q=list(w)
    assert c is None or c==0, i
    if v==33: cx(idx[q[0]],idx[q[1]])
    elif v==17: k[idx[q[0]]]^=1
    elif v==34: a,b=idx[q[0]],idx[q[1]]; L[a],L[b]=L[b],L[a]; k[a],k[b]=k[b],k[a]
    elif v==49: ccx(idx[q[0]],idx[q[1]],idx[q[2]])
    elif v==50: c0,a,b=idx[q[0]],idx[q[1]],idx[q[2]]; cx(b,a); ccx(c0,a,b); cx(b,a)
    else: raise Exception(f"op {v} at {i}")
out.append(str(len(cops)))
for o in cops: out.append(' '.join(map(str,o)))
out.append(' '.join(map(str,L))); out.append(' '.join(map(str,k)))
print('\n'.join(out))
