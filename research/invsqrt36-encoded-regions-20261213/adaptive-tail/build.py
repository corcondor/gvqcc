"""Original circuit by Syed Asad Ali. Adaptive threshold decoding for early36."""
import sys,hashlib,json,kickmix
from pathlib import Path
sys.path.insert(0,'base')
import sym
from expected import count,NativeKMB,audit
from samplelev import thresholds
fn='early36.kmb'
SHA='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==SHA
orig=str(kickmix.Circuit.from_file(fn)).splitlines()
s=orig[23:]
def cond(i,seq):return [f'PUSH_CONDITION if b{i}']+seq+['POP_CONDITION']
def neg(i,seq):return [f'BIT_INVERT b{i}']+cond(i,seq)+[f'BIT_INVERT b{i}']
def basis(a):
    # Row reduce physical wires. The unique reduced matrix depends on the span only.
    steps=[];a=a.copy();keys=sorted(a);k=0
    for bit in reversed(range(10)):
        j=next((q for q in keys[k:] if a[q]>>bit&1),None)
        if j is None:continue
        p=keys[k];k+=1
        if p!=j:
            steps.append(f'SWAP q{p} q{j}');a[p],a[j]=a[j],a[p]
        for q in keys:
            if q!=p and a[q]>>bit&1:
                steps.append(f'CX q{p} q{q}');a[q]^=a[p]
    return a,steps
def recode(a,b):
    x,f=basis(a);y,g=basis(b)
    assert x==y,(x,y)
    return f+g[::-1]
raw={13:1023,17:341,28:68,25:809,9:60,29:4,31:0,30:0,8:0}
encoded={13:512,17:273,28:144,31:56,9:2,30:4,8:64,25:0,29:0}
# T5 = T7 (1+D) and T4 = C (1+D).
five=['Z q8','CZ q8 q28']
gen5=['X q28','CCX q8 q28 q25','X q28','CX q25 q28']
def first():
    return ['CX q25 q13','CX q28 q13','CCX q29 q13 q31','CX q28 q13','CX q25 q13']+[s[i].replace('q30 ','q31 ') for i in range(19928,20078) if i not in (19931,19946)]+recode({**raw,31:2},encoded)
def phases():
    out=[]
    for i in range(20106,20157):
        if i in (20106,20108,20111):
            out+=[s[i]]+[z+' if '+s[i].split()[-1] for z in five]
        elif i in (20131,20135,20139):continue
        elif 20142<=i and s[i]=='Z q31':out+=five+['CZ q31 q28']
        elif i>=20142 and s[i] in ('Z q25','CZ q25 q31'):continue
        else:out.append(s[i])
    return out
def core():
    out=s[20157:20158]+[z+' if b2410' for z in five]+s[20158:20170]
    # If the T3 outcome is 1, expose T4 AND T6. Otherwise measure C directly.
    out+=cond(2412,['X q28','CCX q31 q28 q29','X q28']+s[20174:20179]+gen5+['CX q25 q31','CX q29 q31','SWAP q29 q31'])
    out+=['HMR q31 b2413']
    out+=neg(2412,[z+' if b2413' for z in five]+gen5)
    return out+s[20183:20293]
def tariff(path):
    net=NativeKMB.read(path); B,G,*_=audit(net)
    return [B.prob(G[i]) if op.raw&127 in {48,49,50} else 0 for i,op in enumerate(net.ops)]
def vals(q):
    return sym.scalar((1<<(4**q-1))-1)
def check(st,j):
    for i,v in j.items():
        got={}
        for u in thresholds(v):got=sym.add(got,vals(u))
        assert st.q[i]==got,(i,v)
def certify(name,seq,start=19919,end=20293):
    path=name+'.kmb'
    r=s[:start]+seq+s[end:]
    kickmix.Circuit('\n'.join(orig[:23]+r)+'\n').to_file(path,format='kmb')
    reread=str(kickmix.Circuit.from_file(path)).splitlines()
    assert reread==orig[:23]+r
    parent=count(fn);child=count(path)
    print(name,parent,child,flush=True)
    assert child['qubits']==36
    st=sym.State();st.apply(s[:start])
    if start==19919:
        check(st,raw)
        z=st.fork();z.apply(first(),True);check(z,encoded)
    left,right=st.fork(),st.fork()
    left.apply(s[start:end],True);right.apply(reread[23+start:23+start+len(seq)],True)
    for w in (left,right):assert len(w.hmr)==len(set(w.hmr))
    diff=[i for i in range(36) if left.q[i]!=right.q[i]]
    sign=sym.add(left.sign,right.sign)
    live={k for k in left.bits.keys()|right.bits.keys() if left.bits.get(k,{})!=right.bits.get(k,{})}.intersection(' '.join(s[end:]).split())
    print(diff,[(list(m),v.bit_count()) for m,v in list(sign.items())[:8]],live,flush=True)
    assert not (live or sign or diff) and left.rot==right.rot and left.stack==right.stack==[sym.ONE]
    proof=dict(parent=parent,child=child,delta_paid=child['mean_paid']-parent['mean_paid'],inputs=sym.N,
        measurement='Boolean polynomials for every HMR history, per-input bitsets',
        parent_range=[start,end],child_range=[start,start+len(seq)],before=sum(tariff(fn)[start:end]),after=sum(tariff(path)[start:start+len(seq)]),
        qdiff=diff,phase_terms=len(sign),live_bit_mismatches=sorted(live),matched_rotations=len(left.rot),
        suffix_unchanged=True,all_36_wires_match=True)
    Path(name+'.json').write_text(json.dumps(proof,indent=2)+'\n')
if __name__=='__main__':certify('adaptive_tail36',first()+phases()+core())
