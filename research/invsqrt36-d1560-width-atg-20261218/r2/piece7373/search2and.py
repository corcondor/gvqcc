import json, itertools, time
import numpy as np
J=json.load(open('care.json')); care=J['care']; fv=np.array(J['f'],dtype=np.uint8); miss=J['miss']
CAREMASK=0
for i in care: CAREMASK |= (1<<i)
def tt2mask(tt):
    v=0
    for i in range(32):
        if tt[i]: v|=(1<<i)
    return v
# ---- affine forms over (a,b,c,e,m) : 64 of them, as 32-bit truth-table masks ----
pts=np.arange(32)
varv=[((pts>>k)&1).astype(np.uint8) for k in range(5)]
AFF=[]
for l0 in range(2):
    for bitsel in range(32):
        v=np.full(32,l0,dtype=np.uint8)
        for k in range(5):
            if (bitsel>>k)&1: v^=varv[k]
        AFF.append(tt2mask(v))
AFF=sorted(set(AFF)); assert len(AFF)==64, len(AFF)
# ---- reduction modulo Aff restricted to the care set ----
basis=[]; piv=[]
for A in AFF:
    r=A & CAREMASK
    for p,bv in zip(piv,basis):
        if (r>>p)&1: r^=bv
    if r:
        h=r.bit_length()-1; piv.append(h); basis.append(r)
print('dim of Aff restricted to care set =',len(basis))
def red(v):
    r=v & CAREMASK
    for p,bv in zip(piv,basis):
        if (r>>p)&1: r^=bv
    return r
F=tt2mask(fv); RF=red(F)
print('red(f) =',hex(RF),'  f in Aff over care:',RF==0)

t0=time.time()
# ---------- COMPLETE enumeration of every 2-AND straight-line program ----------
# P1 = A*B (A,B affine);  C' = L1 ^ g*P1, D' = L2 ^ d*P1 ;  P2 = C'*D' ;  out = affine ^ al*P1 ^ be*P2
P1set={}
for i in range(64):
    for j in range(i,64):
        p=AFF[i]&AFF[j]
        P1set.setdefault(p,(i,j))
print('distinct P1 product functions:',len(P1set),' (from %d unordered (A,B) pairs)'%(64*65//2))
sols=[]
n_triples_brief=0; n_prog=0
for p1,(ia,ib) in P1set.items():
    r1=red(p1)
    # candidate C'/D' values
    cand=[]
    for g in (0,1):
        for li in range(64):
            cand.append((AFF[li]^(p1 if g else 0), li, g))
    # beta = 0 : out = affine ^ al*P1
    for al in (0,1):
        n_prog+=1
        if RF ^ (r1 if al else 0) == 0: sols.append(('1AND',ia,ib,al))
    # beta = 1
    for (cv,li,g) in cand:
        for (dv,lj,d) in cand:
            p2=cv&dv; r2=red(p2)
            for al in (0,1):
                n_prog+=1
                if RF ^ (r1 if al else 0) ^ r2 == 0:
                    sols.append(('2AND',ia,ib,li,g,lj,d,al))
print('complete 2-AND straight-line enumeration: %d programs tested, %d solutions, %.1fs'%(n_prog,len(sols),time.time()-t0))

# ---------- the brief's shape alone, as asked:  f = affine ^ C*(E ^ A*B) ----------
# collapse: for fixed C,A,B need  f ^ C*A*B  in span{C*x_i, C, x_i, 1}
t1=time.time(); nCAB=0; nsol_brief=0
for p1,(ia,ib) in P1set.items():
    for ci in range(64):
        Cv=AFF[ci]; nCAB+=1
        gens=[Cv&AFF[k] for k in range(64)]      # C*E for every affine E  (covers span{C*x_i, C})
        bas2=list(basis); pv2=list(piv)
        for gg in gens:
            r=gg & CAREMASK
            for p,bv in zip(pv2,bas2):
                if (r>>p)&1: r^=bv
            if r:
                h=r.bit_length()-1; pv2.append(h); bas2.append(r)
        tgt=F ^ (Cv&p1)
        r=tgt & CAREMASK
        for p,bv in zip(pv2,bas2):
            if (r>>p)&1: r^=bv
        if r==0: nsol_brief+=1
print("brief shape f = affine ^ C*(E ^ A*B): %d (C,A,B) triples tried (C:64 x unordered{A,B}:%d distinct products), %d solutions, %.1fs"%(nCAB,len(P1set),nsol_brief,time.time()-t1))
print("  (ordered-(A,B) count of the same search: %d)"%(64*64*64))
json.dump(dict(n_prog=n_prog,n_sol=len(sols),n_CAB=nCAB,n_sol_brief=nsol_brief,sols=[list(map(int,s[1:]))+[s[0]] for s in sols[:50]]),open('search2and.json','w'))
