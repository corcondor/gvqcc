# search: merges (x,y at p) -> x^y at p, x*y at p+1 (cost 1 AND; free if y==const1), then assign to 2 adders.
import itertools, sys
NB=int(sys.argv[1]); MAXAND=int(sys.argv[2]); MOD=1<<NB
V=['q0','q33','q12','q20','q8','q24']
NV=len(V); NT=1<<NV; FULL=(1<<NT)-1
def var(i):
    m=0
    for k in range(NT):
        if (k>>i)&1: m|=1<<k
    return m
q={v:var(i) for i,v in enumerate(V)}
q12p=q['q12']^q['q8']^FULL; q20p=q['q20']^q['q8']^FULL
ONE=FULL
init=[(q['q0'],0),(q['q33'],0),(q12p,0),(q['q12'],1),(q20p,1),(q['q20'],2),(q['q24'],2),(q['q8'],3)]
C0=26
def canon(terms):
    return tuple(sorted(terms))
from functools import lru_cache
def feasible(terms,C):
    cnt=[0]*NB
    for _,p in terms:
        if p<NB-1: cnt[p]+=1
    return feas_counts(tuple(cnt[:NB-1]),C%(MOD//2))
NADD=int(sys.argv[3]) if len(sys.argv)>3 else 2
TOP=NB-1
@lru_cache(maxsize=None)
def feas_counts(cnt,C):
    # cnt: terms per position 0..TOP-1 (top position free). each adder: start s (0..TOP-1) or unused; capacity 2 at s, 1 above, 0 below; cost TOP-s
    best=None
    M=1<<TOP
    for starts in itertools.product(list(range(TOP))+[None],repeat=NADD):
        caps=[[0 if s is None or p<s else (2 if p==s else 1) for p in range(TOP)] for s in starts]
        if any(sum(caps[a][p] for a in range(NADD))<cnt[p] for p in range(TOP)): continue
        cost=sum(TOP-s for s in starts if s is not None)
        if best is not None and cost>=best[0]: continue
        for signs in itertools.product((1,-1),repeat=NADD):
            ok=False
            # distribute terms per position among adders
            def dists(p):
                for t in itertools.product(*[range(caps[a][p]+1) for a in range(NADD)]):
                    if sum(t)==cnt[p]: yield t
            for split in itertools.product(*[list(dists(p)) for p in range(TOP)]):
                K=C
                for p,t in enumerate(split):
                    for ad,x in enumerate(t):
                        if signs[ad]==-1: K+=x<<p
                K%=M
                # constants in free slots
                reach={0}
                for ad in range(NADD):
                    for p in range(TOP):
                        for _ in range(caps[ad][p]-split[p][ad]):
                            reach=reach|{(r+signs[ad]*(1<<p))%M for r in reach}
                if K in reach:
                    ok=True; break
            if ok:
                best=(cost,starts,signs); break
    return best
seen={}
results=[]
def rec(terms,C,nand,nfree,hist):
    key=(canon(terms),C%MOD)
    if key in seen and seen[key]<=nand: return
    seen[key]=nand
    f=feasible(terms,C)
    if f: results.append((f[0]+nand,nand,f,list(hist)))
    if nfree>=5 and nand>=MAXAND: return
    T=[t for t in terms if t[1]<NB]
    # free const merges: term x at p with constant bit -> ~x at p, x at p+1  (C -= 2^p)
    if nfree<5:
        for i,(x,p) in enumerate(T):
            nt=T[:i]+T[i+1:]+[(x^FULL,p),(x,p+1)]
            rec(nt,(C-(1<<p))%MOD,nand,nfree+1,hist+[('cm',p)])
    if nand<MAXAND:
        for i in range(len(T)):
            for j in range(i+1,len(T)):
                (x,p),(y,r)=T[i],T[j]
                if p!=r: continue
                nt=[T[k] for k in range(len(T)) if k not in(i,j)]+[(x^y,p),(x&y,p+1)]
                rec(nt,C,nand+1,nfree,hist+[('and',p)])
rec(init,C0,0,0,[])
results.sort(key=lambda r:r[0])
print('NB',NB,'best costs',[r[0] for r in results[:10]])
for r in results[:3]: print(r[0],r[1],r[3],r[2])
