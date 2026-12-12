"""Eight-product selector circuit with early and late phase interpolation."""
from pathlib import Path
import sys
import json
from collections import defaultdict
import kickmix

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT / "base"), str(ROOT / "windows")]
import sym
from expected import count
from borrow import borrow
import b534

def lookup(rows, target):
    B = b534.GF2()
    for i,row in enumerate(rows):
        assert row
        B.add(row, (i, None))
    x,y = B.reduce(target)
    assert not x, (rows,target)
    assert len(B.b) == len(rows)
    return y

def cx(i,j):
    return f"CX q{i} q{j}"

def pivot(wires, masks):
    """Temporarily put independent XORs on the first physical wires."""
    steps = []
    masks = masks.copy()
    for i in range(len(masks)):
        k = next(j for j in range(i,len(wires)) if (masks[i]>>j)&1)
        if k!=i:
            steps.append(f"SWAP q{wires[i]} q{wires[k]}")
            for j,t in enumerate(masks):
                if ((t>>i)^(t>>k))&1:
                    masks[j] ^= (1<<i)|(1<<k)
        x=masks[i]^(1<<i)
        steps.extend(cx(q,wires[i]) for j,q in enumerate(wires) if (x>>j)&1)
        for j,t in enumerate(masks):
            if (t>>i)&1:masks[j]^=x
        assert masks[i]==1<<i
    return steps

def gate(wires, a,b,q):
    steps=pivot(wires,[a,b])
    return steps+[f'CCX q{wires[0]} q{wires[1]} q{q}']+steps[::-1]

CONST=1<<13
SPLIT=1<<14
SELECTOR=1<<15
controls=[35,16,21,18,1,27,34]
axes=[1,2,4,8,16,32,SELECTOR]
work=[9,14,15,30]

def rebase(current, desired):
    assert len(current)==len(desired)<=4
    coeff=[lookup(axes+current+[CONST],v) for v in desired]
    rows=pivot(work[:len(current)],[r>>7&((1<<len(current))-1) for r in coeff])
    for i,r in enumerate(coeff):
        rows.extend(cx(q,work[i]) for j,q in enumerate(controls) if (r>>j)&1)
        if r>>(7+len(current)):rows.append(f'X q{work[i]}')
    return rows

def mask6(v):
    def label(w):
        s=(w^(w>>7))&127
        if s&4:s^=5
        return (s&3)|((s>>3)<<2)
    return sum(((v>>label(w))&1)<<j for j,w in enumerate(b534.W))

def cond(bit,seq):
    return [f'PUSH_CONDITION if b{bit}']+seq+['POP_CONDITION'] if seq else []

def restore():
    plan=json.loads((HERE/'d5plan.json').read_text())
    p=plan['P']
    vals=[0]
    for x in p:vals+=[v^x for v in vals]
    X={q:mask6(sum(((j>>i)&1)<<j for j in range(64))) for i,q in enumerate(controls[:6])}
    late=defaultdict(list)
    def phase(bit, debt, extra):
        b=b534.GF2()
        b.extend(0, X|extra)
        for i,row in b534.T.items():
            if 11034<=i<11978:b.extend(i,row)
        answer=b.answer(debt)
        assert answer is not None,bit
        for i,gates in answer.items():
            if i:late[i].extend(cond(bit,gates))
        return cond(bit,answer.get(0,[]))
    seq=[cx(7,35),cx(34,35)]
    current=[]
    for (a,b,g),V,t,hm,new in plan['steps']:
        stay=[v<<6 for v in V]
        seq.extend(rebase(current,stay+([t<<6] if t else [])))
        q=work[len(stay)]
        if hm:
            assert t==33
            seq.append(f'HMR q{q} b2711')
            seq.extend(phase(2711,mask6(vals[t]),{q:mask6(vals[v]) for q,v in zip(work,V)}))
        active=controls+work[:len(stay)]
        u,v=(lookup(axes+stay,z&~CONST) for z in (a,b))
        seq.extend(gate(active,u,v,q))
        # Compensate a constant in either multiplicand.
        full=g
        if a&CONST:full^=b&~CONST
        if b&CONST:full^=a&~CONST
        if a&b&CONST:full^=CONST
        if t and not hm:full^=t<<6
        current=stay+[full]
    w1,w2,w3=plan['cleanup'][1]
    seq.extend(rebase(current,[plan['output'],w1<<6,w2<<6,w3<<6]))
    seq+=['HMR q14 b2712']
    seq+=phase(2712,mask6(vals[w1]),{15:mask6(vals[w2]),30:mask6(vals[w3])})
    seq+=['HMR q15 b2713','HMR q30 b2714']
    seq+=phase(2714,mask6(vals[w3]),{})
    assert plan['cleanup'][2:]==[[1,60],[66,10]]
    m=X[35]&(X[21]^X[18]^X[1]^X[27])
    n=(m^X[16])&(X[16]^X[18])
    assert n
    # n=(m+X[1])*X[3]+(m+X[1])*X[1].
    seq+=cond(2713,gate(controls[:6],1,60,14)+gate(controls[:6]+[14],66,10,15))
    seq+=phase(2713,mask6(vals[w2]),{14:m,15:n})
    seq+=cond(2713,[
        'HMR q15 b2715',
        'CZ q14 q16 if b2715','CZ q14 q18 if b2715','Z q16 if b2715','CZ q16 q18 if b2715',
        'HMR q14 b2716',
        'CZ q35 q21 if b2716','CZ q35 q18 if b2716',
        'CZ q35 q1 if b2716','CZ q35 q27 if b2716'])
    seq+=[cx(34,35),'CCX q7 q35 q9',cx(7,35),'Z q9 if b2710']
    return seq,late

def build(s):
    r,late=restore()
    b=b534.available(r)
    patch=b.answer(b534.CCZ)
    assert patch
    prefix=s[:8735].copy()
    suffix=s[11034:].copy()
    for cut,gates in sorted(patch.items(),key=lambda z:abs(z[0]),reverse=True):
        extra=cond(534,gates)
        if cut>=11034:late[cut].extend(extra)
        elif cut>0:prefix[cut:cut]=extra
        else:r[-cut:-cut]=extra
    prefix.remove(s[8702])
    for cut in sorted(late,reverse=True):
        suffix[cut-11034:cut-11034]=late[cut]
    return prefix+['HMR q9 b2710']+borrow(s)+r+suffix

def check(s,y):
    x=sym.State()
    x.apply(s[:8696]);z=x.fork()
    end=11952
    assert s[end:]==y[len(y)-(len(s)-end):]
    assert s[:8696]==y[:8696]
    x.apply(s[8696:end],True);z.apply(y[8696:len(y)-(len(s)-end)],True)
    sig=sym.add(x.sign,z.sign)
    print('different data',[i for i,(a,b) in enumerate(zip(x.q,z.q)) if a!=b],
          'sign terms',len(sig), list(sig)[:8],flush=True)
    assert (x.sign,x.q,x.rot,x.stack)==(z.sign,z.q,z.rot,z.stack)
    assert len(x.hmr)==len(set(x.hmr)) and len(z.hmr)==len(set(z.hmr))
    diff={b for b in x.bits.keys()|z.bits.keys() if x.bits.get(b)!=z.bits.get(b)}
    assert not diff.intersection(' '.join(s[end:]).split())
    print('PASS',sym.N,'all measurements')

if __name__=='__main__':
    src=ROOT/'compact36.kmb'
    if len(sys.argv)>1:src=Path(sys.argv[1])
    raw=str(kickmix.Circuit.from_file(str(src))).splitlines()
    s=raw[23:]
    y=build(s)
    fn='d5_36.kmb'
    kickmix.Circuit('\n'.join(raw[:23]+y)+'\n').to_file(fn,format='kmb')
    print(count(fn),flush=True)
    check(s,str(kickmix.Circuit.from_file(fn)).splitlines()[23:])
