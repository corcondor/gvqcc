"""36-wire schedule keeping first-row p1 through second-row r5."""
import sys
from pathlib import Path
sys.path.insert(0,str(next(q for p in Path(__file__).resolve().parents for q in (p,p/'longadder',p/'paper'/'longadder') if (q/'long.py').exists())))
from long import *
def windows(s):
    # The old p1 payment at 9426 is postponed to the middle of the next row.
    g=s[9313:9426]+s[9436:9479]
    a=[35,16,34,21,18,1,27]
    d=[25,31,22,32,0,3,4,19]
    h=[14,15,30,14,15,14,9]
    def create(i):
        u=h[i-1];t=h[i];v=a[i];b=d[i]
        g.extend([cx(u,b),cx(u,v),ccx(v,b,t),cx(u,v),cx(u,t),f'Z q{t} if b{424+i}'])
    def clear(i):
        u=h[i-1];t=h[i];v=a[i];b=d[i];coin=2224+i
        if i==0:
            g.extend([cx(29,t),xx(t),f'HMR q{t} b{coin}',cz(35,25)+f' if b{coin}'])
        else:
            g.extend([cx(u,t),f'HMR q{t} b{coin}',cz(v,b)+f' if b{coin}',cz(u,b)+f' if b{coin}'])
    create(2);clear(1);clear(0)
    create(3);create(4);clear(3);create(5)
    # d1 reconstructed in q25, 1+d1 used for p0's coefficient.
    # q24 becomes 1+original q24, q29 becomes A0+p[-1], q35 becomes d0.
    prep=[cx(16,25),cx(2,25),cx(11,25),cx(29,25),xx(25)]
    forms=[cx(35,29),cx(24,29),cx(2,29),cx(2,24),xx(24),cx(2,35),cx(11,35)]
    g.extend(['HMR q9 b2213']+when(2213,prep+[cz(16,25),xx(25)]+forms+
            [cz(24,25),ccz(29,35,25)]+forms[::-1]+[xx(25)]+prep[::-1]))
    create(6)
    g.extend([cx(9,19),xx(9),ccx(9,19,2),xx(9),cx(9,2)])
    clear(6);clear(5)
    # r4 = A4 z4 + (1+z4)(r2 + (A3+r2)z3)
    g.extend(['HMR q15 b2228']+when(2228,[cz(18,0),xx(0),cz(30,0),cx(30,21),
        ccz(21,32,0),cx(30,21),xx(0)]))
    # r2 = A2 z2 + (1+z2)(r0 + (A1+r0)z1). Regenerate r0 only in the 1 branch.
    g.extend(['HMR q30 b2226']+when(2226,[ccx(35,25,9),cx(29,9),xx(9),
        cz(34,22),xx(22),cz(9,22),cx(9,16),ccz(16,31,22),cx(9,16),xx(22),
        xx(9),cx(29,9),'HMR q9 b2231',cz(35,25)+' if b2231']))
    yield 9313,9561,g
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
    s=orig[23:];r=[];cur=0;cuts=[]
    for a,b,seq in windows(s):
        assert cur<=a
        r+=s[cur:a];cuts.append((a,b,len(r),len(r)+len(seq)));r+=seq;cur=b
    r+=s[cur:]
    child=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
    child.to_file('wave36.kmb',format='kmb')
    reread=str(kickmix.Circuit.from_file('wave36.kmb')).splitlines()
    assert orig[:23]+r==reread
    P=segment_cost(NativeKMB.read(EARLY));C=segment_cost(NativeKMB.read('wave36.kmb'))
    proof=[];cur=0;prev=0;state=sym.State()
    for a,b,x,y in cuts:
        assert s[cur:a]==r[prev:x]
        state.apply(s[cur:a])
        left=state.fork();right=state.fork()
        symbolic(left,s[a:b]);symbolic(right,r[x:y])
        assert all(len(w.hmr)==len(set(w.hmr)) for w in (left,right))
        diff=[i for i in range(36) if left.q[i]!=right.q[i]]
        sign=sym.add(left.sign,right.sign)
        live={k for k in left.bits.keys()|right.bits.keys() if left.bits.get(k,{})!=right.bits.get(k,{})}.intersection(' '.join(s[b:]+r[y:]).split())
        assert not (live or sign or diff) and left.rot==right.rot and left.stack==right.stack==[sym.ONE],(a,live,list(sign)[:3],diff)
        proof.append(dict(parent=[a,b],child=[x,y],before=P[b]-P[a],after=C[y]-C[x],delta=C[y]-C[x]-P[b]+P[a],qdiff=diff,phase_terms=len(sign),live_bit_mismatches=sorted(live),matched_rotations=len(left.rot)))
        state.apply(s[a:b]);cur=b;prev=y
    assert s[cur:]==r[prev:]
    p=count(str(EARLY));k=count('wave36.kmb')
    assert p['mean_paid']+sum(x['delta'] for x in proof)==k['mean_paid']
    return dict(parent=p,child=k,reaction_depth=child.reaction_depth(),inputs=sym.N,scope='All inputs. Arbitrary HMR outcomes checked separately per edited window by ANF. First-row carry p1 lives through r5.',windows=proof,status='PASS',submission_candidate=False)
if __name__=='__main__':print(json.dumps(run(),indent=2))
