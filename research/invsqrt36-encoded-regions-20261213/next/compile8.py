"""Compile from a quadratic certificate. Original builder Syed Asad Ali.
No wire is privileged. All 8 uses are individually more expensive than early36."""
from union24 import *
from decode import radical,rank
from itertools import combinations

def fact(t,d):
    t=set(map(tuple,t));w=d[0]
    assert rank(t)==2 and radical(t,d)
    # Set erased coordinate to zero. Other coordinates are now coded values.
    m,n=next((a,b) for a,b in sorted(t) if b<36 and w not in (a,b))
    h=[0]*36
    for i,j in t:
        if j<36 and w not in (i,j):h[i]|=1<<j;h[j]|=1<<i
    # Two row vectors of the polar matrix give the product factors.
    u,v=h[m],h[n]
    def bit(vec,k):return (vec>>k)&1
    for a,b in combinations(range(36),2):
        assert bit(h[a],b)==(bit(u,a)&bit(v,b))^(bit(u,b)&bit(v,a))
    lin=(u&v)^sum(1<<a for a,b in t if a!=w and b==36)
    return (u,v,lin)
def patch(r,desc,key):
    d=desc['direction'];w=d[0]
    A,B,L=fact(desc['identity'],d)
    def cx(i,j):return f'CX q{i} q{j}'
    def sel(mask):return [i for i in range(36) if mask>>i&1]
    mix=[cx(w,j) for j in d[1:]]
    before=mix+[f'HMR q{w} b{key}']
    body=[g.replace('q36',f'q{w}') for g in r]
    # Implement a pair of independent parities reversibly. A unique pivot
    # of A permits B to be computed without disturbing A, after swapping if needed.
    if not (A&~B):A,B=B,A
    i=sel(A&~B)[0];j=sel(B)[0]
    pre=[cx(k,i) for k in sel(A) if k!=i]+[cx(k,j) for k in sel(B) if k!=j]
    after=pre+[f'CCX q{i} q{j} q{w}']+pre[::-1]+[cx(k,w) for k in sel(L) if k!=36]
    if L>>36&1:after+=[f'X q{w}']
    return before+body+after+[f'Z q{w} if b{key}']+mix[::-1]
def go(s):
    data=json.load(open('decode.json'))
    assert data['sha256']==SHA
    for z in data['quadratic_possible']:
        j,k=z['span'];assert j==k and z['min_polar_rank']==2
        a,b,r=list(windows(s))[j-1]
        assert [a,b]==z['cut'] and not {f'q{w}' for w in z['direction']}.intersection(' '.join(s[a:b]+r).split())
        assert f'b{6000+j}' not in ' '.join(s+r).split()
        yield a,b,patch(r,z,6000+j)
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
    s=orig[23:];r=[];cur=0;cuts=[]
    for a,b,seq in go(s):
        assert cur<=a
        r+=s[cur:a];cuts.append((a,b,len(r),len(r)+len(seq)));r+=seq;cur=b
    r+=s[cur:]
    assert len(cuts)==8
    child=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
    child.to_file('decoded8_36.kmb',format='kmb')
    reread=str(kickmix.Circuit.from_file('decoded8_36.kmb')).splitlines()
    assert orig[:23]+r==reread
    P=segment_cost(NativeKMB.read(EARLY));C=segment_cost(NativeKMB.read('decoded8_36.kmb'))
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
    p=count(str(EARLY));k=count('decoded8_36.kmb')
    assert p['mean_paid']+sum(x['delta'] for x in proof)==k['mean_paid']
    return dict(parent=p,child=k,reaction_depth=child.reaction_depth(),inputs=sym.N,scope='All inputs. Arbitrary HMR outcomes checked separately per edited window by ANF. Each affine direction restored in 36 wires.',windows=proof,status='PASS',submission_candidate=False)
if __name__=='__main__':print(json.dumps(run(),indent=2))

