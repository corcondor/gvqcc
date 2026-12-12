"""Exact symbolic check of the algebraic replacement. Original InvSqrt builder Syed Asad Ali."""
from build import *
import sym
def check():
    h,r=load()
    lo,hi=15750,15984
    s=sym.State()
    s.apply(r[:lo])
    assert all(not k for z in s.q for k in z)
    a,b=s.fork(),s.fork()
    a.apply(r[lo:hi],True)
    b.apply(replace(r),True)
    assert a.q==b.q and a.rot==b.rot==[]
    assert a.sign==b.sign,[(repr(t),v.bit_count()) for t,v in sym.add(a.sign,b.sign).items()]
    assert a.stack==b.stack==[sym.ONE]
    assert len(set(a.hmr))==len(a.hmr) and len(set(b.hmr))==len(b.hmr)
    touched={z.split(' if ')[0].split()[-1] for z in r[lo:hi]+replace(r) if z.startswith(('BIT_INVERT','HMR'))}
    diff=sorted(k for k in touched if a.bits.get(k,{})!=b.bits.get(k,{}))
    later=set(' '.join(r[hi:]).split())
    assert not set(diff)&later
    assert 'b1385' in later and a.bits['b1385']==b.bits['b1385']
    assert sorted(set(a.hmr)-set(b.hmr))==['b1776']
    return dict(inputs=sym.N,window=[lo,hi],all_coins_symbolic=True,old_hmr=len(a.hmr),new_hmr=len(b.hmr),
          differing_dead_classical_bits=diff,suffix_reads_of_differences=0,common_sign_terms=len(a.sign),
          same_pending_b1385=True,changed_wires=0,sign_difference_terms=0,changed_rotations=0)
if __name__=='__main__':print(json.dumps(check(),indent=2))
