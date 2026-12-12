"""A new width-for-carry comparison on 14 neighbouring additions. No submission.
Original builder Syed Asad Ali. See NOTICE. Positions refer to early36."""
import sys,hashlib,json,kickmix
from pathlib import Path
sys.path.insert(0,'base')
from expected import count
import sym
def generate(s):
    v=s.copy()
    # Row 14 has three ancillas. Hold c2 instead of measuring it
    # before c5, and use a cubic for c4's erase while c2 survives.
    assert s[11122]=='HMR q15 b2357' and s[11164]=='HMR q30 b2359'
    v[11122:11199]=['SWAP q15 q36']+s[11123:11165]+[
        'PUSH_CONDITION if b2359','CZ q21 q12','X q12','CZ q12 q36',
        'CX q36 q34','CCZ q34 q33 q12','CX q36 q34','X q12','POP_CONDITION',
        'HMR q36 b2357','PUSH_CONDITION if b2357','CZ q16 q10','CZ q6 q10',
        'CCZ q35 q5 q10','Z q6','CZ q35 q5','Z q10','NEG','POP_CONDITION']
    for j in reversed(range(13)):
        m=2200+12*j
        i=s.index(f'HMR q14 b{m}')-(1 if j==0 else 2)
        e=s.index(f'HMR q9 b{m+1}')
        end=s.index('POP_CONDITION',e)+1
        z=s[e+2].split()[-1]
        assert s[e+2]=='CZ q16 '+z
        u=s.index(f'CZ q35 '+s[e+4].split()[2]+f' if b{m}',i)+1
        v[i:end]=['SWAP q14 q36']+s[u:e]+[
           f'HMR q9 b{m+1}',f'Z q36 if b{m+1}',f'CZ q16 {z} if b{m+1}',
           f'CZ q36 {z} if b{m+1}','SWAP q14 q36']+s[i:u]
    return v
def run():
    path='early36.kmb'
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
    raw=str(kickmix.Circuit.from_file(path)).splitlines()
    s=raw[23:];v=generate(s)
    fn='reference14_37.kmb'
    kickmix.Circuit('\n'.join(raw[:23]+v)+'\n').to_file(fn,format='kmb')
    r=str(kickmix.Circuit.from_file(fn)).splitlines()
    assert r[:23]==raw[:23];y=r[23:]
    a,b=9216,11217;e=b+len(y)-len(s)
    assert y[e:]==s[b:] and y[:a]==s[:a]
    L=sym.State();L.apply(s[:a]);R=L.fork();R.q.append({})
    L.apply(s[a:b],True);R.apply(y[a:e],True)
    for st in (L,R):assert len(st.hmr)==len(set(st.hmr))
    diff={i for i in L.bits.keys()|R.bits.keys() if L.bits.get(i)!=R.bits.get(i)}
    live=sorted(diff.intersection(' '.join(s[b:]).split()))
    assert L.q+[{}]==R.q and not sym.add(L.sign,R.sign) and not live
    assert L.stack==R.stack and L.rot==R.rot
    child=count(fn);parent=count(path)
    assert child['mean_paid']==parent['mean_paid']-7.25 and child['qubits']==37
    print(json.dumps(dict(parent=parent,reference=child,paid_saved=7.25,windows=14,
        parent_cut=[a,b],child_cut=[a,e],inputs=sym.N,sign_differences=0,data_differences=0,
        all_measurements_symbolic=True,parent_HMR=len(L.hmr),reference_HMR=len(R.hmr),
        extra_qubit_restored=True,live_classical_diffs=live,status='PASS',adopted=False),indent=2))
if __name__=='__main__':run()
