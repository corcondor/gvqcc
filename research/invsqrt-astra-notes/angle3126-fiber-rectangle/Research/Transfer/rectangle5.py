"""Exhaust all <=5 terminal product replacements in a fixed head and fixed external contribution model."""
from entry import Base, banks, rx, C, rank, bs, apply, express, delta, mat, XX, ids
from itertools import combinations, combinations_with_replacement
from math import comb
from collections import defaultdict, Counter
import json
def test(k):
    p=Base(k)
    n=len(p.M)-p.h
    G=p.G
    F=[m[3] for m in p.M[p.h:]]
    B=bs(G+F)
    assert len(B)==len(G)+n
    S=mat([express(B,q)>>len(G) for q in delta(k)],n)
    assert S==p.S[p.h:] and 0 not in S and len(set(S))==n
    def rect(v):
        a=rx(v,p.good[0])
        return [(q^(q&1)*C)&C for i in p.good[1:] for q in [rx(v,i)^a]]
    assert len(p.good)==13 and all(not any(rect(v)) for v in G)
    D=[rect(t) for t in F]
    assert max(map(rank,D))<=2
    def d(mask):
        row=[0]*12
        for j in ids(mask):
            for i,a in enumerate(D[j]):row[i]^=a
        return rank(row)
    def low(mask):
        # Detect rank above two without completing Gaussian elimination.
        cols=[D[i] for i in ids(mask)]
        x=y=0
        for t in zip(*cols):
            v=0
            for a in t:v^=a
            if v==0 or v==x or v==y or v==x^y:continue
            if not x:x=v
            elif not y:y=v
            else:return False
        return True
    # All relations of size at most 5 arise from a pair and a disjoint singleton, pair or triple.
    def by(m):return combinations(range(n),m)
    P=defaultdict(list)
    for a,b in by(2):P[S[a]^S[b]].append((1<<a)|(1<<b))
    Z={s:set()for s in [3,4,5]}
    for m in [1,2,3]:
        for js in by(m):
            t=XX(S[a] for a in js)
            if t not in P:continue
            x=sum(1<<i for i in js)
            Z[m+2].update(x|y for y in P[t]if not x&y)
    multi={a|b for a,b in combinations(Z[3],2) if a&b}
    assert all(m.bit_count()==5 for m in multi)
    # Nullity 1. Test all combinations containing an even nonzero subset
    # of the relation and any number of additional factors, total support <=5.
    found=[]
    hist=Counter()
    remain=[]
    singles=[1<<j for j in range(n)]
    for r in Z:
        for mask in sorted(Z[r]):
            candidates=[]
            sub=mask
            while sub:
                if sub.bit_count()%2==0:
                    for i in range(6-r):
                        for a in combinations([b for b in singles if not b&mask],i):
                            z=sub|sum(a)
                            if low(z):
                                found.append((mask,z))
                                candidates.append(z)
                sub=(sub-1)&mask
            v=rank([m&mask for m in candidates])
            hist[(r,v)]+=1
            if v<r-1:continue
            for extras in combinations([b for b in singles if not b&mask],5-r):
                allowed=mask|sum(extras)
                if allowed in multi:continue
                if rank([m&mask for m in candidates if not m&~allowed])>=r-1:
                    remain.append(allowed)
    # Nullity 2. All two independent relations of support <=5 give
    # two intersecting triples. Test every choice of up to 4 output masks.
    bad=[]
    for mask in sorted(multi):
        arr=list(ids(mask))
        assert rank([S[i]for i in arr])==3
        rows=bs([sum(((S[x]>>j)&1)<<x for x in arr) for j in range(30)])
        X=[q for q,m in rows.values()]
        lower=[(d(apply(X,m))+1)//2 for m in range(1,8)]
        if sum(lower)>16:continue
        for ctrl in combinations_with_replacement(range(1,8),4):
            if all(sum((u&j).bit_count()%2 for u in ctrl)>=v for j,v in enumerate(lower,1)):
                bad.append((mask,ctrl,lower))
                break
    return dict(bank=k,tail=n,groups=sum(comb(n,i)for i in range(1,6)),relations={r:len(Z[r])for r in Z},two_relations=len(multi),rank_counts={str(t):v for t,v in sorted(hist.items())},low=len(found),remaining1=sorted(remain),remaining2=bad)
from entry import null,red,mx,vals
def targets(k,out):
 p=Base(k);n=len(p.M)-p.h
 G=p.G
 F=[m[3] for m in p.M[p.h:]]
 S=p.S[p.h:]
 def rect(v):
  a=rx(v,p.good[0])
  return [(q^(q&1)*C)&C for i in p.good[1:] for q in [rx(v,i)^a]]

 Z=set()
 for m in out['remaining1']:
  rows=bs([sum(((S[x]>>j)&1)<<x for x in ids(m)) for j in range(30)])
  assert len(rows)==4
  for z in vals([v for v,c in rows.values()]):
   if z.bit_count()<2:continue
   if rank(rect(apply(F,z)))<=2:Z.add(z)
 B=bs(G); R=sum(mx[i] for i in p.good)&((1<<1216)-1)
 N=null([g&R for g in G])
 QR=bs([g&R for g in G])
 assert len(N)<=9
 def good(z):
  y=apply(F,z)
  A=rect(y);bb=bs(A)
  if not bb:return 'rank0'
  hh=[w for w,i in bb.values()]
  bc=bs(hh); coeff=[express(bc,v)for v in A]
  def low(bit):return sum(((r>>bit)&1)<<x for x,r in zip(p.good[1:],coeff))*(((1<<1216)-1)//65535)
  def hi(bit):return sum(65535<<(16*j)for j in ids(hh[bit]))
  if len(hh)==1:
   for t0 in [hi(0),low(0)]:
    a,u=red(QR,t0&R)
    if a:continue
    f0=apply(G,u)
    if red(bs([a&R for a in G]+[f0&a&R for a in G]),y&R)[0]:continue
    for t in vals([apply(G,j)for j in N]):
     f=f0^t
     a,u=red(bs(G+[f&g for g in G]),y)
     if not a:return 'possible'
   return 'rank1 ruled out'
  a,u=red(QR,(hi(0)^low(1))&R)
  b,w=red(QR,(hi(1)^low(0))&R)
  if a or b:return 'lift'
  f0=apply(G,u)
  g0=apply(G,w)
  assert rect(f0&g0)==A
  if red(QR,((f0&g0)^y)&R)[0]:return 'normal'
  V=[apply(G,j) for j in N]
  for t in vals(V):
   f=f0^t
   a,u=red(bs(G+[f&g for g in V]),y^(f&g0))
   if not a:
    v=g0^apply(V,u>>len(G))
    assert not red(B,(v&f)^y)[0]
    return 'possible'
  return 'exception'
 counts=Counter(good(z)for z in sorted(Z))
 assert not counts['rank0'] and not counts['possible']
 out.update(tested_combinations=len(Z),lift_rejections=dict(sorted(counts.items())),remaining=0)
 return out

def run(k):
    from pathlib import Path
    from hashlib import sha256
    folder=Path(__file__).resolve().parents[2]/'History'/'Parent'
    original=json.loads((folder/'exact.json').read_text())['banks'][k]
    assert sha256(Path(f'parent/angle_k_{k}.kmb').read_bytes()).hexdigest()==original['sha256']
    out=test(k)
    assert not out['remaining2']
    return targets(k,out)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    import argparse
    from multiprocessing import Pool
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=2)
    args=parser.parse_args()
    with Pool(args.jobs)as pool:
        results=pool.map(run,banks)
    print(json.dumps(dict(parent=3127,banks=results,groups=sum(q['groups'] for q in results),
        tested_combinations=sum(q['tested_combinations']for q in results),
        passed_necessary_tests=sum(q['remaining']for q in results)),indent=2))
