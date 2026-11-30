"""Joint tensor circuit elimination: for sum-zero output directions,
remove a pivot product by adding it to all other products. A 3->2 or
4->3 is valid when every resulting scalar quadratic has rank <=2.
Exact in common-coordinate formal Boolean algebra; verify tagged values.
"""
from tail_dictionary import *
from collections import defaultdict

def scan(k):
    row=tail(k)
    if row is None:return None
    E,x,y,ps,F,lin,pm,cols=model2(row)
    ctr=row[-1];K=Basis([FULL]+[v for ab in ctr for v in ab]);pqs=[]
    for a,b in ctr:
        aa=projection(K,a)[1];bb=projection(K,b)[1]
        pqs.append(poly_mul(aa,bb))
    pos={c:j for j,c in enumerate(cols)};assert len(pos)==len(cols)
    pairs=defaultdict(list);tri=set();quad=set()
    for i,j in itertools.combinations(range(len(cols)),2):
        q=cols[i]^cols[j];pairs[q].append((i,j))
        if q in pos:tri.add(tuple(sorted((i,j,pos[q]))))
    for v in pairs.values():
        for a,b in itertools.combinations(v,2):
            s=tuple(sorted(a+b));assert len(set(s))==4;quad.add(s)
    cache={};wins=[];pairs_rank2=0
    def factor(i,j):
        nonlocal pairs_rank2
        ij=tuple(sorted((i,j)))
        if ij not in cache:
            prod,linear=symplectic(pqs[i]^pqs[j],len(K))
            if len(prod)==1:
                a,b=prod[0];aa=xorvs(K.v,a);bb=xorvs(K.v,b);l=xorvs(K.v,linear)
                assert aa&bb^l==ps[i]^ps[j]
                cache[ij]=(aa,bb,l);pairs_rank2+=1
            else:cache[ij]=None
        return cache[ij]
    for rel in sorted(tri|quad):
        assert xorvs(cols,sum(1<<j for j in rel))==0
        for j in rel:
            factors=[factor(i,j) for i in rel if i!=j]
            if all(f is not None for f in factors):wins.append((rel,j,factors))
    rec=dict(bank=k,paid=len(cols),rank=len(K)-1,triangles=len(tri),quadrilaterals=len(quad),pair_tests=len(cache),rank2_pairs=pairs_rank2,admitted=len(wins))
    if wins:
        rel,j,factors=wins[0];repl=dict(zip([i for i in rel if i!=j],factors));new=[]
        for i,(a,b) in enumerate(ctr):
            if i==j:continue
            if i in repl:a,b,l=repl[i]
            new.append((a,b,cols[i]))
        # Derive the exact affine remainder. Use the same dirty-target frame
        # synthesis as the joint fixed-left solver, if admitted.
        for h in range(len(y)):
            z=y[h]^lin[h]
            for a,b,c in new:
                if c>>h&1:z^=a&b
            assert not E.red(z)
        rec['witness']=[list(rel),j]
    return rec

if __name__=='__main__':
    rs=[]
    for k in range(15):
        r=scan(k);rs.append(r);print(r,flush=True)
    Path('output_circuit_receipt.json').write_text(json.dumps(rs,indent=2))
