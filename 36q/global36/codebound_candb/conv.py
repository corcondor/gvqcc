# convert actual ops in [LO,HI) to G (matrix rows) + conjugated transvections in wire basis
import sys;sys.path.insert(0,'/home/claude/deg');sys.path.insert(0,'/home/claude/q23')
import fsim
K=fsim.load('/home/claude/q23/candb.kmb');ops=K[-1]
LO,HI=int(sys.argv[1]),int(sys.argv[2]); wires=[int(a) for a in sys.argv[3].split(',')]; CTLS=set(int(a) for a in (sys.argv[4] if len(sys.argv)>4 else "23").split(","))
idx={w:i for i,w in enumerate(wires)}; n=len(wires)
# matrices as list of row bitmasks; state x' = M x ; row i = which old wires XOR into new wire i
def ident(): return [1<<i for i in range(n)]
def mul(A,B): # A*B
    out=[]
    for i in range(n):
        r=0
        for j in range(n):
            if A[i]>>j&1: r^=B[j]
        out.append(r)
    return out
def inv(M):
    A=list(M); I=ident()
    for c in range(n):
        p=next(r for r in range(c,n) if A[r]>>c&1)
        A[c],A[p]=A[p],A[c]; I[c],I[p]=I[p],I[c]
        for r in range(n):
            if r!=c and A[r]>>c&1: A[r]^=A[c]; I[r]^=I[c]
    return I
seq=[] # list of ('F',M) or ('T',u,w)
def fmt(o): return f"{o[0]&127} {o[1]}"
for i in range(LO,HI):
    v,w,m,c=ops[i]; v&=127; q=list(w) if isinstance(w,(list,tuple)) else w
    if v==33: a,b=q[0],q[1]  # CX a->b
    if v==33:
        if b in CTLS or a in CTLS: continue
        if a not in idx or b not in idx: raise SystemExit(f'CX outside wires at {i}: {q}')
        M=ident(); M[idx[b]]^=1<<idx[a]; seq.append(('F',M))
    elif v==17: continue
    elif v==34:
        a,b=q; M=ident(); M[idx[a]],M[idx[b]]=M[idx[b]],M[idx[a]]; seq.append(('F',M))
    elif v==50:
        ctl,a,b=q; assert ctl in CTLS; u=(1<<idx[a])|(1<<idx[b]); seq.append(('T',u,u))
    elif v==49:
        c1,c2,t=q
        if c1 in CTLS: cc=c2
        elif c2 in CTLS: cc=c1
        else: raise SystemExit(f'CCX without ctl at {i}')
        seq.append(('T',1<<idx[t],1<<idx[cc]))
    else: raise SystemExit(f'unexpected op {v} at {i} {q}')
# total = F_n T_n ... ; compute suffix products
Mtot=ident(); Ts=[]
for item in reversed(seq):
    if item[0]=='F': Mtot=mul(Mtot,item[1])
    else:
        # T' = Mtot T Mtot^-1 : u' = Mtot u ; w'^T = w^T Mtot^-1
        u,w=item[1],item[2]; Mi=inv(Mtot)
        up=0
        for i in range(n):
            # (Mtot u)_i = parity(row_i & u)
            if bin(Mtot[i]&u).count('1')&1: up|=1<<i
        wp=0
        for j in range(n):
            # (w^T Mi)_j = parity over i in w of Mi[i]_j
            s=0
            for i in range(n):
                if w>>i&1: s^=Mi[i]>>j&1
            if s: wp|=1<<j
        Ts.append((up,wp))
Ts.reverse(); G=Mtot
print(' '.join(str(r) for r in G)); print(' '.join(f'{u} {w}' for u,w in Ts))
