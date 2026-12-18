"""Complete characterisation of the single extra generators U (wire-affine) that can bring
min deg f below 4.  f = p0 ^ U*p1 with deg p0<=3, deg p1<=2  =>  U must be entry-determined on
supp(p1); the space of such U is (sum of Delta_t over t in supp p1)^perp."""
import sys, json, itertools
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
DT=json.load(open('DT.json'))
DT={int(k):[int(v) for v in vs] for k,vs in DT.items()}
care=sorted(DT.keys())
rank={t:len(DT[t]) for t in care}
TOT=[]
def span_add(piv,v):
    x=int(v)
    for p in piv:
        h=p.bit_length()-1
        if (x>>h)&1: x^=p
    if x:
        piv.append(x); piv.sort(key=lambda z:-z.bit_length()); return True
    return False
for t in care:
    for v in DT[t]: span_add(TOT,v)
RTOT=len(TOT)
R29=[t for t in care if rank[t]==RTOT]
print('total rank %d ; fibers whose Delta alone already spans it: %s'%(RTOT,R29))

# p1: degree<=2 polynomials over (a,b,c,e,m), must vanish on every t in R29
pts=np.arange(32); vv=[((pts>>k)&1).astype(np.uint8) for k in range(5)]
masks2=[mk for mk in range(32) if bin(mk).count('1')<=2]
def monov(mk):
    v=np.ones(32,dtype=np.uint8)
    for k in range(5):
        if (mk>>k)&1: v&=vv[k]
    return v
MON=[monov(mk) for mk in masks2]
cons=np.array([[int(M[t]) for M in MON] for t in R29],dtype=np.uint8)   # 9 x 16
# nullspace of cons
A=cons.copy(); rows,cols=A.shape; piv=[]; r=0
for ci in range(cols):
    pr=None
    for i in range(r,rows):
        if A[i,ci]: pr=i;break
    if pr is None: continue
    A[[r,pr]]=A[[pr,r]]
    for i in range(rows):
        if i!=r and A[i,ci]: A[i]^=A[r]
    piv.append(ci); r+=1
free=[ci for ci in range(cols) if ci not in piv]
print('rank of the %d vanishing conditions on the 16-dim deg<=2 space = %d  -> %d candidate p1 (incl. 0)'%(len(R29),r,2**len(free)))
nul=[]
for fc in free:
    lam=np.zeros(cols,dtype=np.uint8); lam[fc]=1
    for i,pc in enumerate(piv): lam[pc]=A[i,fc]
    nul.append(lam)
# enumerate all p1 in that nullspace, compute V_T
ENTRYBITS=[1,7,14,15,18,21,27]
triv=[]
for q in ENTRYBITS: span_add(triv,1<<q)
def perp(spanpiv):
    """nullspace over GF(2)^36 of the span"""
    M=np.zeros((len(spanpiv),36),dtype=np.uint8)
    for i,v in enumerate(spanpiv):
        for k in range(36): M[i,k]=(v>>k)&1
    Ar=M.copy(); rows,cols=Ar.shape; pv=[]; rr=0
    for ci in range(cols):
        pr=None
        for i in range(rr,rows):
            if Ar[i,ci]: pr=i;break
        if pr is None: continue
        Ar[[rr,pr]]=Ar[[pr,rr]]
        for i in range(rows):
            if i!=rr and Ar[i,ci]: Ar[i]^=Ar[rr]
        pv.append(ci); rr+=1
    fr=[ci for ci in range(cols) if ci not in pv]
    out=[]
    for fc in fr:
        lam=np.zeros(cols,dtype=np.uint8); lam[fc]=1
        for i,pc in enumerate(pv): lam[pc]=Ar[i,fc]
        out.append(int(''.join(map(str,lam[::-1])),2))
    return out
cosets={}
npoly=0
for sel in range(1<<len(nul)):
    coef=np.zeros(16,dtype=np.uint8)
    for i in range(len(nul)):
        if (sel>>i)&1: coef^=nul[i]
    p1=np.zeros(32,dtype=np.uint8)
    for j,mk in enumerate(masks2):
        if coef[j]: p1^=MON[j]
    T=[t for t in care if p1[t]]
    if not T: continue
    npoly+=1
    sp=[]
    for t in T:
        for v in DT[t]: span_add(sp,v)
    V=perp(sp)                      # basis of entry-determined-on-T wire-linear forms
    # quotient by the trivial part span{q1,q7,q14,q15,q18,q21,q27}
    red=list(triv); newg=[]
    for v in V:
        if span_add(red,v): newg.append(v)
    if newg:
        for s2 in range(1,1<<len(newg)):
            Uv=0
            for i in range(len(newg)):
                if (s2>>i)&1: Uv^=newg[i]
            # canonical coset rep modulo trivial
            x=Uv
            for p in triv:
                h=p.bit_length()-1
                if (x>>h)&1: x^=p
            if x: cosets.setdefault(x,[]).append((sel,tuple(T)))
print('valid nonzero p1 polynomials: %d ; distinct NEW generator cosets U: %d'%(npoly,len(cosets)))
for x,info in sorted(cosets.items()):
    wl=['q%d'%k for k in range(36) if (x>>k)&1]
    print('   U = %s   (arises for %d of the p1, e.g. support %s)'%('^'.join(wl),len(info),info[0][1]))
json.dump({'cosets':[int(x) for x in cosets]},open('cosets.json','w'))
