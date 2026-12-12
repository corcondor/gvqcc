"""Check all x and all coin assignments. Syed Asad Ali, original builder. See NOTICE."""
from sym import State,N
import kickmix, re, sys
def read(p):return str(kickmix.Circuit.from_file(str(p))).splitlines()[23:]
def certify(parent,child):
    A=read(parent)
    B=read(child)
    lo,hi=19502,19955
    bi=hi+len(B)-len(A)
    assert A[:lo]==B[:lo] and A[hi:]==B[bi:]
    s=State()
    s.apply(A[:lo])
    print("prefix",lo,"qubit_terms",sum(map(len,s.q)),flush=True)
    a,b=s.fork(),s.fork()
    a.apply(A[lo:hi],edited=True)
    b.apply(B[lo:bi],edited=True)
    for f in [a,b]:
        assert len(set(f.hmr))==len(f.hmr)
        assert not any(isinstance(symbol,str) and symbol.startswith("coin_")
                       for poly in f.q+[f.sign] for term in poly for symbol in term)
    assert a.q==b.q and a.stack==b.stack and a.sign==b.sign and a.rot==b.rot
    changed={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
    assert not (changed & set(re.findall(r'\bb\d+\b','\n'.join(A[hi:]))))
    print('verified_x',N,'coin_polynomials_match',True,'hmr_counts',len(a.hmr),len(b.hmr),'dead_bits',sorted(changed))
if __name__=='__main__':certify(sys.argv[1],sys.argv[2])
