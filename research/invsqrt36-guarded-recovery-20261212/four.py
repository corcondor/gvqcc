"""Exact 36-wire test of the 4-scratch kernel. Not a KMB candidate.
Original InvSqrt builder Syed Asad Ali. See NOTICE.
Start with q9 measured. End before its reconstruction. Carry the outstanding
measurement sign symbolically to prove a Z controlled by the outcome at
reconstruction suffices. No credit for the unknown restoration circuit.
"""
from build import *
from kmb import read
from cost import cost
from fractions import Fraction
import sym, json,tempfile
def emit4(z):
    # Retain c1 on q9, replacing the premature HMR of c1. Shift the
    # c5 calculation to q15 and keep c3 on q30.
    x=emit(z)
    b=2200+12*z
    j=x.index('HMR q15 b%d'%(b+1))
    k=x.index('HMR q30 b%d'%(b+3))
    R=x[:j]+['SWAP q9 q15']+x[j+1:k]+[x[k]]
    c1=9
    lo,_=window(z)
    d=[int(g.split()[2][1:]) for g in r[lo:lo+75] if g.startswith('CCX')]
    p=int(r[lo+1].split()[1][1:])
    # c3 = A3*d3 + (1+d3)*(c1 + (c1+A2)*d2).
    R+=f"""PUSH_CONDITION if b{b+3}
CZ q21 q{d[3]}
X q{d[3]}
CZ q{d[3]} q9
CX q9 q34
CCZ q34 q{d[2]} q{d[3]}
CX q9 q34
X q{d[3]}
POP_CONDITION
HMR q9 b{b+1}
PUSH_CONDITION if b{b+1}
CZ q16 q{d[1]}
X q{d[1]}
CZ q{d[1]} q{p}""".splitlines()
    if z:R+=[f'Z q{d[1]}']
    R+=[f'CCZ q35 q{d[0]} q{d[1]}',f'X q{d[1]}','POP_CONDITION']
    return R+x[-6:]
def check():
    start,end=9289,13152
    new=r[start:end]
    for z in reversed(range(12)):
        lo,hi=window(z)
        new[lo-start:hi-start]=emit4(z)
    old=r[start:end]
    b9='b2501'
    block=['HMR q9 '+b9]+new
    st=sym.State();st.apply(r[:start])
    a=st.fork();b=st.fork()
    a.apply(old,True);b.apply(block,True)
    assert a.q[9]==st.q[9] and not b.q[9] and not a.rot and not b.rot
    assert all(a.q[k]==b.q[k]for k in range(36)if k!=9)
    assert sym.add(a.sign,b.sign)==sym.mul(st.q[9],b.bits[b9])
    changed={z for z in set(a.bits)|set(b.bits) if a.bits.get(z,{})!=b.bits.get(z,{})}
    assert not changed.intersection(' '.join(r[end:]).split())
    with tempfile.TemporaryDirectory() as tmp:
        f=tmp+'/block.kmb'
        save(block,f)
        p=Fraction(cost(read(Path(f).read_bytes())[2])['paid'])
    assert p==114
    return dict(status='INCOMPLETE_KERNEL_ONLY',window=[start,end],inputs=sym.N,rows=12,paid_before=123,
                paid_without_reconstruction=int(p),known_non_q9_differences=0,
                unfulfilled_output='q9',unfulfilled_sign='b2501 * original_q9',
                break_even_reconstruction_including_cleanup=9)
if __name__=='__main__':print(json.dumps(check(),indent=2))
