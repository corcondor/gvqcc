"""Two sets of nonuniform carry schedules on one reusable wire.
Original circuit Syed Asad Ali. See NOTICE. Research only, 37Q.
Run with working directory set to this directory.
"""
import long as late
from long import sym,EARLY,SHA,kickmix,hashlib,segment_cost,NativeKMB,symbolic,count,json
import reference37

def windows(s):
    earlier=reference37.generate(s)
    start=0
    for j in range(14):
        if j<13:
            m=2200+12*j
            a=s.index(f'HMR q14 b{m}')-(1 if j==0 else 2)
            b=s.index('POP_CONDITION',s.index(f'HMR q9 b{m+1}'))+1
        else:a,b=11122,11199
        i=a+start
        # Split at the next unchanged block by matching surrounding operations.
        end=next(k for k in range(i+1,i+b-a+100) if earlier[k:k+20]==s[b:b+20])
        yield a,b,earlier[i:end]
        start=end-b
    assert earlier[end:]==s[b:]
    yield from late.windows(s)
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
    s=orig[23:];r=[];cur=0;cuts=[]
    for a,b,seq in windows(s):
        assert cur<=a
        r+=s[cur:a];cuts.append((a,b,len(r),len(r)+len(seq)));r+=seq;cur=b
    r+=s[cur:]
    assert len(cuts)==24 and r[:11217-65]==reference37.generate(s)[:11217-65]
    child=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
    child.to_file('union24_37.kmb',format='kmb')
    reread=str(kickmix.Circuit.from_file('union24_37.kmb')).splitlines()
    assert orig[:23]+r==reread
    P=segment_cost(NativeKMB.read(EARLY));C=segment_cost(NativeKMB.read('union24_37.kmb'))
    proof=[];cur=0;prev=0;state=sym.State();state.q.append({})
    for a,b,x,y in cuts:
        assert s[cur:a]==r[prev:x]
        state.apply(s[cur:a]);assert not state.q[36]
        left=state.fork();right=state.fork()
        symbolic(left,s[a:b]);symbolic(right,r[x:y])
        assert all(len(w.hmr)==len(set(w.hmr)) for w in (left,right))
        diff=[i for i in range(37) if left.q[i]!=right.q[i]]
        sign=sym.add(left.sign,right.sign)
        live={k for k in left.bits.keys()|right.bits.keys() if left.bits.get(k,{})!=right.bits.get(k,{})}.intersection(' '.join(s[b:]+r[y:]).split())
        assert not (live or sign or diff) and left.rot==right.rot and left.stack==right.stack==[sym.ONE],(a,live,list(sign)[:3],diff)
        proof.append(dict(parent=[a,b],child=[x,y],before=P[b]-P[a],after=C[y]-C[x],delta=C[y]-C[x]-P[b]+P[a],qdiff=diff,phase_terms=len(sign),live_bit_mismatches=sorted(live),matched_rotations=len(left.rot)))
        state.apply(s[a:b]);cur=b;prev=y
    assert s[cur:]==r[prev:]
    p=count(str(EARLY));k=count('union24_37.kmb')
    assert p['mean_paid']+sum(x['delta'] for x in proof)==k['mean_paid']
    return dict(parent=p,child=k,reaction_depth=child.reaction_depth(),inputs=sym.N,scope='All inputs. Arbitrary HMR outcomes checked separately per edited window by ANF. Fresh 37th line starts and ends at zero.',windows=proof,status='PASS',submission_candidate=False)
if __name__=='__main__':print(json.dumps(run(),indent=2))

