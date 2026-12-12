"""Open 36Q windows with explicit differences. These are NOT submission KMBs.
Original builder Syed Asad Ali. See NOTICE. Read ../README_ja.md from windows/.
"""
from budgets import *
import re
def check(loan):
    text=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()
    a,b=9829,11217
    base=text[23:]
    extra=len(loan)
    r=change(base,extra)
    loans={f'q{36+i}':f'q{q}' for i,q in enumerate(loan)}
    rp=lambda row:' '.join(loans.get(w,w) for w in row.split())
    body=[f'HMR q{q} b{2715+j}' for j,q in enumerate(loan)]+list(map(rp,r[a:b+len(r)-len(base)]))
    tag='q'+'_q'.join(map(str,loan))
    Path(f'windows/{tag}.ops').write_text('\n'.join(body)+'\n')
    # Roundtrip a complete temporary container to check KMB parsing and cost.
    # It intentionally lacks restoration, so only compare the window.
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        f=td+'/window.kmb';e=a+len(body)
        kickmix.Circuit('\n'.join(text[:23+a]+body+base[b:])+'\n').to_file(f,format='kmb')
        raw=str(kickmix.Circuit.from_file(f)).splitlines()
        assert raw[23+a:23+e]==body
        window_paid=counts(f,a,e)
        assert count(f)['qubits']==36
    st=sym.State();st.apply(base[:a]);L=st.fork();R=st.fork()
    L.apply(base[a:b],True);R.apply(body,True)
    assert all(len(x.hmr)==len(set(x.hmr)) for x in (L,R))
    diff=[i for i in range(36) if L.q[i]!=R.q[i]]
    assert diff==loan and all(not R.q[q] and L.q[q]==st.q[q] for q in loan)
    expected={}
    for i,q in enumerate(loan):
        expected=sym.add(expected,sym.mul(st.q[q],sym.unknown('coin_b'+str(2715+i))))
    sign=sym.add(L.sign,R.sign)
    assert sign==expected
    bits={i for i in L.bits.keys()|R.bits.keys() if L.bits.get(i)!=R.bits.get(i)}
    live=bits.intersection(' '.join(base[b:]).split())
    assert not live and L.rot==R.rot and L.stack==R.stack
    return dict(loan=loan,qubits=36,parent_cut=[a,b],ops=len(body),parent_window_paid=counts('early36.kmb',a,b),
        before_restoration_paid=window_paid,inputs=sym.N,all_coins=True,missing_outputs=diff,
        remaining_sign=[dict(measurement=2715+i,coefficient=f'entry_q{q}',weight=st.q[q][frozenset()].bit_count()) for i,q in enumerate(loan)],
        other_sign_differences=0,live_classical_differences=sorted(live),
        rotations_and_stack_match=True,status='OPEN_RESTORATION_REQUIRED',adopted=False)
if __name__=='__main__':
    Path('windows').mkdir(exist_ok=True)
    print(json.dumps([check(q) for q in [[24],[31],[24,31]]],indent=2))
