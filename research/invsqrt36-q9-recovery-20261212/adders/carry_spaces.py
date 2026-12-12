"""Audit all 7D hyperplanes of eight fixed adder signals including the final carry.
No hardware changes. The GF(2) test uses input restrictions, hence failed membership
is decisive within this model. Surviving candidates would require full verification.
Run from a directory one level under the reconstructed q9 project.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import sys, json, hashlib
import kickmix, numpy as np
ROOT=next(p for parent in Path(__file__).resolve().parents for p in (parent,parent/'result')
          if (p/'base'/'sym.py').exists() and (p/'projection'/'early36.kmb').exists())
sys.path.insert(0,str(ROOT/'base'))
import sym
EARLY=ROOT/'projection'/'early36.kmb'
SHA='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
M=8192
R=np.random.default_rng(4321).choice(sym.N,M,replace=False)
ONE=(1<<M)-1
CASES=[(14004,[24,9,23,7],14031,23,14073,1423),
       (14098,[24,9,23,7],14121,23,14170,1465),
       (14257,[9,23,24,7],14281,24,14369,1507)]
def sample(a):
    assert all(not x for x in a)
    z=a.get(frozenset(),0)
    raw=np.frombuffer(z.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8)
    return int.from_bytes(np.packbits(np.unpackbits(raw,bitorder='little')[R],bitorder='little'),'little')
class GF:
    def __init__(self,values=()):
        self.p={}
        for v in values:self.add(v)
    def red(self,v):
        while v and (k:=v.bit_length()) in self.p:v^=self.p[k]
        return v
    def add(self,v):
        v=self.red(v)
        if v:self.p[v.bit_length()]=v
        return v
    def canonical(self,v):
        for k,x in sorted(self.p.items(),reverse=True):
            if v>>(k-1)&1:v^=x
        return v
def span(V):
    r=[0]
    for v in V:r+=[x^v for x in r]
    return r
def flags(base,signals,free):
    # Project products of every signal with base or another signal onto
    # the quotient by all later free Z and CZ corrections.
    q=free.canonical
    basis=[q(x) for x in signals]
    lin=span(basis)
    cross=[span([q(x&b) for x in signals]) for b in base]
    pair=[span([q(x&b) for x in signals]) for b in signals]
    raw=span(signals)
    vals=[span([c[i] for c in pair]) for i in range(256)]
    def depth(W):
        H=GF();U=[]
        while True:
            # Every new direction obtainable by free HMR in reverse order
            # is adjoined. This relaxes time constraints between erasures.
            y=next((v for v in W if v not in span(U) and not H.red(lin[v])),None)
            if y is None:return len(U)
            for c in cross:H.add(c[y])
            for z in U:H.add(vals[z][y])
            U.append(y)
    assert len(set(raw))==256
    out={}
    for m in range(1,128):
        W=[j for j in range(1,256) if (m&j).bit_count()%2==0]
        out[m]=depth(W)
    return dict(hyperplanes=len(out),max_free_erasures=max(out.values()),survivors=[i for i,k in out.items() if k==7],
                counts={str(i):list(out.values()).count(i) for i in sorted(set(out.values()))})
def row(s,idx,end):
    cut,anc,peak,wire,finish,coin=CASES[idx]
    w=sym.State();w.apply(s[:cut]);sig=[sample(w.q[i]) for i in anc]
    # On the middle row the live q24 must be unshifted to recover the product.
    if idx==1:sig[0]^=sample(w.q[5])^sample(w.q[10])^sample(w.q[6])
    w.apply(s[cut:peak]);sig.extend(sample(w.q[i]) for i in (wire,15,30,14))
    w.apply(s[peak:finish]);X=[sample(x) for x in w.q]
    base=[ONE]+[x for x in X if x]
    assert len(base)==30
    assert len(GF(base+sig).p)==38
    B=GF(a&b for a,b in combinations_with_replacement(base,2))
    skip=0
    for t in range(finish,end):
        line,_,bit=s[t].partition(' if ')
        g,*args=line.split()
        if g=='PUSH_CONDITION':skip+=1;continue
        if g=='POP_CONDITION':skip-=1;continue
        if skip or g in {'Z','CZ','NEG','Z_POW','BIT_INVERT','CCZ'}:continue
        assert not bit
        ids=[int(a[1:]) for a in args if a.startswith('q')]
        if g=='HMR':
            X[ids[0]]=0
        elif g in {'X','CX','CCX'}:
            p=ONE
            for j in ids[:-1]:p&=X[j]
            X[ids[-1]]^=p
            if g=='CCX':
                v=X[ids[-1]];B.add(v)
                for r in X:B.add(v&r)
        else:raise ValueError(s[t])
    assert not skip
    return dict(cut=cut,wires=anc,peak=peak,peak_wires=[wire,15,30,14],finish=finish,coin=coin,end=end,
                first_signal_xor_wires=([5,10,6] if idx==1 else []),
                future_free_rank=len(B.p),**flags(base,sig,B))
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    return dict(early_sha256=SHA,restriction_size=M,sample_seed=4321,
                model='Fixed 8 signals. Seven-dimensional live subspace containing final carry. Common output wires and free phase terms through op 16067 on the all-zero branch of subsequent conditional recomputations.',
                cases=[row(s,i,16068) for i in range(3)])
if __name__=='__main__':print(json.dumps(run(),indent=2))
