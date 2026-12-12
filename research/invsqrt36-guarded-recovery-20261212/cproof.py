"""Finite witnesses for selector-controlled rank-one update costs at final CSWAP bank.
Original InvSqrt circuit builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
from pathlib import Path
import hashlib,sys,json
import numpy as np,kickmix,sym
from itertools import combinations
PIN='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
LO,HI=21550,21748
G=[[4,6,2,10],[0,22],[12,26,16,21],[19,5,11,33],[3,32],[20,35,34,18]]
def basis(rows):
    b={}
    for x in rows:
        while x:
            k=x.bit_length()
            if k not in b:b[k]=x;break
            x ^= b[k]
    return b
def audit(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PIN
    r=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
    assert sum(z.startswith('CSWAP ') for z in r[LO:HI])==28
    xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(516).integers(1,3133453,size=32768)]).astype(np.uint32)
    old=sym.N,sym.ALL,sym.ONE
    sym.N=len(xs)
    sym.ALL=(1<<len(xs))-1
    sym.ONE=sym.scalar(sym.ALL)
    st=sym.State()
    st.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j & 1,bitorder='little'),'little'))for j in range(22)]+[{}for _ in range(14)]
    st.apply(r[:LO])
    def extract(st):
        assert all(not k for p in st.q for k in p)
        return [p.get(frozenset(),0) for p in st.q]
    x=extract(st)
    st.apply(r[LO:HI])
    y=extract(st)
    cells=[sym.ALL]
    for i in [13,17,28,29]:cells=[v&~x[i]for v in cells]+[v&x[i]for v in cells]
    assert sum(bool(t) for t in cells)==11
    def record(w,n):
        # Graph rank identity over admissible input differences. No assumption
        # that all 2^len(w) words are possible on any selector branch.
        l=len(w)
        graphs=[]
        for mask in cells[:n]:
            cols=[mask] + [x[i]&mask for i in w]+[y[i]&mask for i in w]
            rows=[]
            # Extract independent graph rows as pivots, using column reduction.
            pivots=basis(cols)
            for b in pivots:
                rows.append(sum(((c>>(b-1))&1)<<j for j,c in enumerate(cols)))
            base=rows[0]
            v=[(z^base)>>1 for z in rows[1:]]
            assert len(basis(v))==len(basis([u&((1<<l)-1) for u in v]))
            graphs.append(v)
        def d(a,b):
            h=a+b
            return len(basis(h))-len(basis([z&((1<<l)-1)for z in h]))
        ranks=[d(a,b) for a,b in combinations(graphs,2)]
        den=n*n//4
        return dict(wires=w,branches=n,dimensions=list(map(len,graphs)),ranks=ranks,lower_bound=(sum(ranks)+den-1)//den)
    local=[record(w,n) for w,n in zip(G,[4,3,5]*2)]
    joint=[record(sum(g,[]),3) for g in (G[:3],G[3:],G)]
    assert [v['lower_bound']for v in local]==[4,3,7]*2
    assert [v['lower_bound']for v in joint]==[13,13,26]
    sym.N,sym.ALL,sym.ONE=old
    return dict(parent=PIN,interval=[LO,HI],sample=len(xs),paid=28,separate=local,joint=joint)
if __name__=='__main__':
    print(json.dumps(audit(Path(sys.argv[1] if len(sys.argv)>1 else 'combined36.kmb')),indent=2))
