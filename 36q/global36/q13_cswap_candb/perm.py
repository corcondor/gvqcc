import itertools,collections,sys
# 4x4 GF(2) matrices as tuples of 4 row-ints (bit k = coefficient of basis k: A=1,B=2,hA=4,hB=8)
I=(1,2,4,8)
def mul(L,R):  # rows of L*R
    out=[]
    for li in L:
        r=0
        for k in range(4):
            if li>>k&1: r^=R[k]
        out.append(r)
    return tuple(out)
def vrow(v,R):
    r=0
    for k in range(4):
        if v>>k&1: r^=R[k]
    return r
T=[]
for u in range(1,16):
    for v in range(1,16):
        if bin(u&v).count('1')%2==0:
            # T = I + u v^T ; acting on rows: row_i ^= u_i*(v . rows)
            T.append((u,v))
def applyT(t,M):
    u,v=t; s=vrow(v,M)
    return tuple(M[i]^(s if u>>i&1 else 0) for i in range(4))
SUBS=[(1,),(2,),(3,),(1,2),(1,3),(2,3),(1,2,3)]  # case idx 1=01,2=10,3=11
LIN={(2,3):'s',(1,3):'t',(1,2):'s^t'}
def nbrs(st):
    for t in T:
        for S in SUBS:
            yield tuple(applyT(t,st[c-1]) if c in S else st[c-1] for c in (1,2,3)),(t,S)
def bfs(src,depth,allowed=None):
    dist={src:0};front=[src]
    for d in range(1,depth+1):
        nf=[]
        for s in front:
            for n,(t,S) in nbrs(s):
                if allowed is not None and S not in allowed: continue
                if n not in dist: dist[n]=d; nf.append(n)
        front=nf
    return dist
# configs per case 00,01,10,11 : rows (X,Y,U,V)
A,B,hA,hB=1,2,4,8;U=A|hA;V=B|hB
C1={0:(hA,hB,U,V),1:(B,hA,U,V),2:(A,B,U,V),3:(hB,A,U,V)}
C2X={0:(A,B),1:(hB,A),2:(hA,hB),3:(B,hA)}
def inv(M):
    # gaussian
    rows=[ (M[i], 1<<i) for i in range(4)]
    for col in range(4):
        p=next(i for i in range(col,4) if rows[i][0]>>col&1)
        rows[col],rows[p]=rows[p],rows[col]
        for i in range(4):
            if i!=col and rows[i][0]>>col&1: rows[i]=(rows[i][0]^rows[col][0],rows[i][1]^rows[col][1])
    return tuple(r[1] for r in rows)
def norm(Ms):
    Li=inv(Ms[0]); return tuple(mul(Ms[c],Li) for c in (1,2,3))
# careful: M_c are matrices whose rows are wire values in terms of original basis.
# free ops: L*M_c. normalize by right? We need common LEFT freedom: M_c -> L M_c. Normal form: L = M_0^{-1}: R_c = M_0^{-1} M_c.
def normL(Ms):
    Li=inv(Ms[0]); return tuple(mul(Li,Ms[c]) for c in (1,2,3))
# ops act on left: M_c -> T M_c for c in S. With R_c = M_0^{-1} M_c and M_0 untouched (S excludes 0):
# R_c -> M_0^{-1} T M_0 R_c = T' R_c where T' is conjugate transvection (also a transvection). So acting with all transvections on R is equivalent.
c1=normL(C1); start=(I,I,I)
DEP=int(sys.argv[1]) if len(sys.argv)>1 else 2
dS=bfs(start,DEP)
print('states within',DEP,'of start:',len(dS),' C1 dist:',dS.get(c1))
def isC2(st):
    R=(I,)+st  # M_0 = I after normalization (up to L)
    for which in (0,1):
        lam=C2X[0][which]   # lam * R_0 = lam
        for c in (1,2,3):
            if vrow(lam,R[c])!=C2X[c][which]: return False
    return True
d1=bfs(c1,DEP)
cands=[(d,s) for s,d in d1.items() if isC2(s)]
print('C2 states within',DEP,'of C1:',collections.Counter(d for d,s in cands))
best=None
for d,s in cands:
    e=dS.get(s)
    if e is not None:
        tot=d+e
        if best is None or tot<best[0]: best=(tot,d,e)
print('best C1->C2->end within depth:',best)
# check C1 at distance 3 from start, and min total C1->C2->end
def within3(s):
    if s in dS: return dS[s]
    for n,_ in nbrs(s):
        if n in dS and dS[n]==2: return 3
    return None
print('dist(start,C1) =',within3(c1))
tot=collections.Counter()
for d,s in cands:
    e=within3(s)
    tot[(d,e)]+=1
print('C2 candidates (dist from C1, dist to end):',dict(tot))
