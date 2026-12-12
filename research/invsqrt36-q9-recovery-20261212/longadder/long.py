"""Counterfactual 37-wire circuit, derived from Syed Asad Ali's InvSqrt circuit.
Run inside this directory. Zero-based instructions exclude registers.
"""
from pathlib import Path
import hashlib,json,sys,kickmix
ROOT=next(p for parent in Path(__file__).resolve().parents for p in (parent,parent/'result')
          if (p/'base'/'sym.py').exists() and (p/'projection'/'early36.kmb').exists())
sys.path.insert(0,str(ROOT/'base'))
from expected import count
from native_kmb import NativeKMB
from inv_guard import audit
import sym
EARLY=ROOT/'projection'/'early36.kmb'
SHA='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
def cx(x,y):return f'CX q{x} q{y}'
def ccz(x,y,z):return f'CCZ q{x} q{y} q{z}'
def ccx(x,y,z):return f'CCX q{x} q{y} q{z}'
def cz(x,y):return f'CZ q{x} q{y}'
def xx(t):return f'X q{t}'
def when(b,seq):return [f'PUSH_CONDITION if b{b}']+seq+['POP_CONDITION']
def swap(t):return f'SWAP q{t} q36'
# first op, exclusive end, seed, additive controls, target data, final XOR, scratch, old-phase base
rows=[
 (16698,16783,23,[16,34,21,18,1,27],[8,9,24,25,31,22,32],0,[7,15,30,14],121),
 (16814,16918,23,[35,16,34,21,18,1,27],[8,9,24,25,31,22,32,0],3,[7,15,30,14],114),
 (16951,17075,23,[26,35,16,34,21,18,1,27],[8,9,24,25,31,22,32,0,3],4,[7,15,30,14],106),
 (17110,17253,23,[20,26,35,16,34,21,18,1,27],[8,9,24,25,31,22,32,0,3,4],19,[7,15,30,14],97),
 (17438,17526,15,[16,34,21,18,1,27],[31,22,32,0,3,4,19],2,[14,7,30,8],91),
 (17818,17912,14,[35,16,34,21,18,1,27],[31,22,32,0,3,4,19,2],11,[30,15,25,24,9],80),
]
def ripple(j,c,seed,A,D,target,scratch,old):
    gates=[];wires=scratch+[36];live={-1:seed}
    coin=2800+20*old
    skip=set(range(0,2*(len(A)-len(wires)),2))
    if j==17818:skip={1}
    assert max(skip,default=-1)<len(A)-1
    def clear(i):
        nonlocal coin
        dest=live.pop(i);u=live.get(i-1);a=A[i];d=D[i]
        h=f'HMR q{dest} b{coin}'
        if u is not None:
            gates.extend([cx(u,dest),h,cz(a,d)+f' if b{coin}',cz(u,d)+f' if b{coin}'])
        else:
            p=live[i-2];v=A[i-1]
            gates.extend([h]+when(coin,[cz(a,d),xx(d),cz(d,p),cx(p,v),ccz(v,D[i-1],d),cx(p,v),xx(d)]))
        coin+=1;wires.append(dest)
    for i,a in enumerate(A):
        p=live[i-1];d=D[i];t=wires.pop(0)
        if i or j not in {17438,17818}:gates.append(cx(p,d))
        gates.extend([cx(p,a),ccx(a,d,t),cx(p,a),cx(p,t),f'Z q{t} if b{old+i}'])
        live[i]=t
        if i-1 in skip:clear(i-1)
    p=live[len(A)-1]
    gates.extend([cx(p,D[-1]),xx(p),ccx(p,D[-1],target),xx(p),cx(p,target)])
    for i in reversed(range(len(A))):
        if i in live and (i or j!=17818):clear(i)
    gates.extend(cx(a,D[i]) for i,a in enumerate(A) if i or j!=17818)
    return j,c,gates
def windows(s):
    for a,p,k,w in [(14004,14053,14063,23),(14098,14141,14151,23),(14257,14302,14312,24)]:
        assert s[a+1].startswith('HMR ') and s[p+1].startswith('CCX ')
        yield a,k,[swap(w)]+s[a+3:p]+[swap(w),s[p]]+s[p+3:p+6]+['POP_CONDITION']+s[a:a+3]
    yield 16415,16465,[swap(23)]+s[16417:16464]+[swap(23)]
    for r in rows:yield ripple(*r)
def segment_cost(k):
    B,G,*_=audit(k)
    S=[0]
    for i,op in enumerate(k.ops):S.append(S[-1]+(B.prob(G[i]) if op.raw&127 in {48,49,50} else 0))
    return S
def symbolic(w,seq):
    cur=0
    for t,row in enumerate(seq):
        if not row.startswith("Z_POW "):continue
        w.apply(seq[cur:t],True)
        op,qubit,angle,keyword,bit=row.split()
        assert keyword=="if" and bit=="b2124"
        w.rot.append((angle,sym.mul(w.bits[bit],w.q[int(qubit[1:])])))
        cur=t+1
    w.apply(seq[cur:],True)
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
    s=orig[23:];r=[];cur=0;cuts=[]
    for a,b,seq in windows(s):
        assert cur<=a
        r+=s[cur:a];cuts.append((a,b,len(r),len(r)+len(seq)));r+=seq;cur=b
    r+=s[cur:]
    child=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
    child.to_file('long37.kmb',format='kmb')
    reread=str(kickmix.Circuit.from_file('long37.kmb')).splitlines()
    assert orig[:23]+r==reread
    P=segment_cost(NativeKMB.read(EARLY));C=segment_cost(NativeKMB.read('long37.kmb'))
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
    p=count(str(EARLY));k=count('long37.kmb')
    assert p['mean_paid']+sum(x['delta'] for x in proof)==k['mean_paid']
    return dict(parent=p,child=k,reaction_depth=child.reaction_depth(),inputs=sym.N,scope='All inputs. Arbitrary HMR outcomes checked separately per edited window by ANF. Fresh 37th line starts and ends at zero.',windows=proof,status='PASS',submission_candidate=False)
if __name__=='__main__':print(json.dumps(run(),indent=2))
