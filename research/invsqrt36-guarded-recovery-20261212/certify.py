"""Exact parent-to-child comparison. Original InvSqrt builder Syed Asad Ali. See NOTICE."""
from build import *
import sym,cut7,json
from fractions import Fraction
from cost import cost
from kmb import read
from verify_submission_invsqrt import rotation_t_count

def statistics(name):
    file=Path(name+'.kmb')
    data=file.read_bytes()
    head,_,rows=read(data)
    k=kickmix.Circuit.from_file(str(file))
    eps=json.loads(Path('combined_default64.json').read_text())['rotation_eps']
    expected=cost(rows)
    value=36*(float(Fraction(expected['paid']))+(5.5+33*rotation_t_count(eps))/4)
    assert head[2]==36
    static=k.operation_statistics()
    return dict(sha256=hashlib.sha256(data).hexdigest(),ops=len(rows),reaction_depth=k.reaction_depth(),
                static_paid=static.num_toffoli_like,counts=expected,expected_cost_fixed_eps=value)
def check(parent,child,offset):
    oldsrc=str(kickmix.Circuit.from_file(parent+'.kmb')).splitlines()
    newsrc=str(kickmix.Circuit.from_file(child+'.kmb')).splitlines()
    assert oldsrc[:23]==newsrc[:23]==raw[:23]
    a=oldsrc[23:]
    b=newsrc[23:]
    assert b==(assemble() if offset==0 else final())
    assert not set(f'b{i}' for i in range(2146,2400)).intersection(' '.join(a).split())
    assert a[9290-offset:15591-offset]==r[9290:15591]
    assert [v for v in a if v.startswith('Z_POW')]==[v for v in b if v.startswith('Z_POW')]
    st=sym.State()
    i=j=0
    def check_segment(lo,hi,part):
        nonlocal i,j
        start=lo-offset
        end=hi-offset
        assert a[i:start]==b[j:j+start-i]
        st.apply(a[i:start])
        j+=start-i
        assert b[j:j+len(part)]==part
        x=st.fork();y=st.fork()
        x.apply(a[start:end],True)
        y.apply(part,True)
        assert x.q==y.q and x.rot==y.rot==[] and x.sign==y.sign
        assert len(set(x.hmr))==len(x.hmr) and len(set(y.hmr))==len(y.hmr)
        assert x.stack==y.stack==[sym.ONE]
        changed={z for z in set(x.bits)|set(y.bits) if x.bits.get(z,{})!=y.bits.get(z,{})}
        assert not changed.intersection(' '.join(a[end:]+b[j+len(part):]).split())
        assert all(not any(v for v in m if isinstance(v,str) and v.startswith('coin_')) for m in x.sign)
        receipt=dict(old=[start,end],new=[j,j+len(part)],dead_classical_differences=len(changed),
                     old_hmr=len(x.hmr),new_hmr=len(y.hmr),common_phase_terms=len(x.sign))
        i=end;j+=len(part)
        st.apply(a[start:end])
        return receipt
    intervals=[check_segment(*window(z),emit(z)) for z in range(14)]
    mid=cut7.patch(r)[15416:-len(r[15591:])]
    intervals.append(check_segment(15416,15591,mid))
    assert a[i:]==b[j:]
    return dict(parent=parent,child=child,valid_inputs=sym.N,all_measurement_coins_symbolic=True,
                wire_mismatches=0,phase_mismatches=0,rotations_changed=0,changed_classical_bits_read_later=0,
                matched_suffix=len(a)-i,windows=intervals)
def main():
    names=['combined36','branch36','rank36','joint14']
    stats={k:statistics(k) for k in names}
    assert [stats[k]['counts']['paid']for k in names]==['22877/16','22875/16','5719/4','11437/8']
    print(json.dumps(dict(stats=stats,proofs=[check(*names[:2],0),check(*names[2:],55)]),indent=2))
if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    main()
