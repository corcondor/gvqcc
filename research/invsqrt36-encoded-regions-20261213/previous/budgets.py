"""Matched controls for 1 extra and 2 extra lines only over [9829,11217).
Original builder Syed Asad Ali. See NOTICE. These are full, wider reference circuits.
"""
from reference37 import *
from native_kmb import NativeKMB
from inv_guard import audit
def counts(file,l,h):
    k=NativeKMB.read(file);B,G,*_=audit(k)
    return sum(B.prob(G[i]) for i in range(l,h) if (k.ops[i].raw&127) in (48,49,50))
def free(i,j,t,m):
    return [f'HMR q{i} b{m}',f'Z q{j} if b{m}',f'CZ q16 q{t} if b{m}',f'CZ q{j} q{t} if b{m}']
def change(s,extra):
    t=s.copy()
    # Row 14 uses q36 to hold c2. When q37 is available retain c1 too.
    a=['SWAP q15 q36']+s[11123:11165]+[
        'PUSH_CONDITION if b2359','CZ q21 q12','X q12','CZ q12 q36',
        'CX q36 q34','CCZ q34 q33 q12','CX q36 q34','X q12','POP_CONDITION']
    if extra==1:
        t[11122:11199]=a+['HMR q36 b2357','PUSH_CONDITION if b2357','CZ q16 q10','CZ q6 q10',
            'CCZ q35 q5 q10','Z q6','CZ q35 q5','Z q10','NEG','POP_CONDITION']
    else:
        t[11102:11199]=['SWAP q14 q37']+s[11106:11122]+a+free(36,37,10,2357)+['SWAP q14 q37']+s[11102:11106]
    for j in reversed(range(8)):
        i=9844+125*j
        r=s[i:i+92]
        m=2260+12*j
        assert r[12]==f'HMR q14 b{m}' and r[82]==f'HMR q9 b{m+1}'
        c=int(r[6].split()[2][1:]);y=int(r[22].split()[2][1:])
        v=['SWAP q14 q36']+r[14:26]
        if extra==1:v+=r[26:82]
        else:
            v+=['SWAP q14 q37']+r[30:72]+[
                f'HMR q30 b{m+3}',f'Z q37 if b{m+3}',f'CZ q21 q{y} if b{m+3}',
                f'CZ q37 q{y} if b{m+3}','SWAP q14 q37']+[z.replace('q15 ','q9 ') for z in r[26:30]]
        v+=free(9,36,c,m+1)+['SWAP q14 q36']+r[10:14]
        t[i+10:i+92]=v
    return t
def run(extra):
    path='early36.kmb'
    raw=str(kickmix.Circuit.from_file(path)).splitlines()
    s=raw[23:];v=change(s,extra)
    fn=f'rows6_14_{36+extra}.kmb'
    kickmix.Circuit('\n'.join(raw[:23]+v)+'\n').to_file(fn,format='kmb')
    r=str(kickmix.Circuit.from_file(fn)).splitlines()
    assert r[:23]==raw[:23];y=r[23:]
    a,b=9829,11217;e=b+len(y)-len(s)
    assert y[e:]==s[b:] and y[:a]==s[:a]
    L=sym.State();L.apply(s[:a]);R=L.fork();R.q.extend({} for _ in range(extra))
    L.apply(s[a:b],True);R.apply(y[a:e],True)
    for st in (L,R):assert len(st.hmr)==len(set(st.hmr))
    diff={i for i in L.bits.keys()|R.bits.keys() if L.bits.get(i)!=R.bits.get(i)}
    live=sorted(diff.intersection(' '.join(s[b:]).split()))
    assert L.q+[{}]*extra==R.q and not sym.add(L.sign,R.sign) and not live
    assert L.stack==R.stack and L.rot==R.rot
    child=count(fn);parent=count(path)
    saved=parent['mean_paid']-child['mean_paid']
    assert saved==[0,4.75,9.25][extra] and child['qubits']==36+extra
    assert not any(set(x.split())&{'q24','q31'} for x in s[a:b]+y[a:e])
    return dict(reference=child,paid_saved=saved,rows=[6,14],count=9,
        parent_cut=[a,b],child_cut=[a,e],inputs=sym.N,sign_differences=0,data_differences=0,
        parent_window_paid=counts(path,a,b),child_window_paid=counts(fn,a,e),
        all_measurements_symbolic=True,parent_HMR=len(L.hmr),reference_HMR=len(R.hmr),
        extra_qubits_restored=True,live_classical_diffs=live,status='PASS',adopted=False)
if __name__=='__main__':print(json.dumps([run(1),run(2)],indent=2))
