"""Specialize the verified 8-product plan for d=64 to physical KickMix gates."""
from pathlib import Path
from itertools import combinations
import json,sys,hashlib
import kickmix
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'base'))
from expected import count
from windows.borrow import T0,T1,borrow
from projection.b534 import solve,GF2
ONE=(1<<64)-1
X=[sum(((x>>j)&1)<<x for x in range(64)) for j in range(6)]
Q=[35,16,34,21,18,1]
T=[14,15,30,9]
def lin(L,m):
    s=0
    for i,v in enumerate(L):
        if m>>i&1:s^=v
    return s
def encode(L,v):
    for i in range(1<<len(L)):
        if lin(L,i)==v:return i
    raise ValueError((L,v))
def cx(a,b):
    assert a!=b
    return f'CX q{a} q{b}'
def switch(u,v):
    # Row-reduce two sets of GF(2) vectors on the scratch register.
    assert len(u)==len(v)
    def reduce(w):
        w=list(w);seq=[];k=0
        for bit in reversed(range(8)):
            choices=[i for i in range(k,len(w)) if w[i]>>bit&1]
            if not choices:continue
            j=choices[0]
            if j!=k:
                w[k],w[j]=w[j],w[k];seq.append(f'SWAP q{T[k]} q{T[j]}')
            for j in range(len(w)):
                if j!=k and w[j]>>bit&1:
                    w[j]^=w[k];seq.append(cx(T[k],T[j]))
            k+=1
        return w,seq
    a,x=reduce(u);b,y=reduce(v);assert a==b
    while x and y and x[-1]==y[-1]:x.pop();y.pop()
    return x+y[::-1]
def product(lines,a,b,t):
    # Compute the two parity controls on existing wires, then undo.
    assert t not in lines and a and b and a!=b
    assert a|b<1<<len(lines)
    i=(a&-a).bit_length()-1
    w=[cx(q,lines[i]) for k,q in enumerate(lines) if i!=k and a>>k&1]
    if b>>i&1:b^=a^(1<<i)
    u=b&~(1<<i);assert u
    j=(u&-u).bit_length()-1
    w+=[cx(q,lines[j]) for k,q in enumerate(lines) if j!=k and b>>k&1]
    return w+[f'CCX q{lines[i]} q{lines[j]} q{t}']+w[::-1]
def add(lines,m,t):
    return [cx(q,t) for j,q in enumerate(lines) if m>>j&1]
def when(b,rows):return [f'PUSH_CONDITION if b{b}']+rows+['POP_CONDITION']
def phase(wires,target):
    # Express target as a linear combination of free quadratic phases.
    m=GF2();m.add(ONE,(0,'NEG'))
    for q,u in wires.items():m.add(u,(0,f'Z q{q}'))
    for i,j in combinations(wires,2):m.add(wires[i]&wires[j],(0,f'CZ q{i} q{j}'))
    return m.answer(target)[0]
def erase(q,b,wires,target):
    return [f'HMR q{q} b{b}']+when(b,phase(wires,target))
def restore(plan):
    P=plan['P'];U=[];seq=[cx(7,35)]
    Xq=dict(zip(Q,X));coin=2704
    for (a,b,p),V,t,hm,new in plan['steps']:
        # Basis bits 0..6 correspond to P1..P7, bit 7 to selector product.
        seq+=switch(U,V+([t] if t else []));r=len(V);dst=T[r]
        if hm:
            assert t<128
            keep={T[i]:lin(P,v) for i,v in enumerate(V) if v<128}
            seq+=erase(dst,coin,Xq|keep,lin(P,t));coin+=1;t=0
        def local(m):
            return (m&63)|((m>>15)<<6)|(encode(V,((m>>6)&127)|((m>>14&1)<<7))<<7)
        lines=Q+[27]+T[:r]
        seq+=product(lines,local(a),local(b),dst)
        post=t^((p>>6)&127)^((p>>14&1)<<7)
        seq+=add(Q,p&63,dst)
        if p>>13&1:seq.append(f'X q{dst}')
        U=V+[post]
        assert all(encode(U,v)>=0 for v in new)
    o=plan['output'];cost,abc,mm,nn=plan['cleanup']
    seq+=switch(U,abc+[((o>>6)&127)|128])
    seq+=add(Q,o&63,9)
    if o>>13&1:seq.append('X q9')
    a,b,c=[lin(P,x) for x in abc]
    assert cost==1.25 and max(mm+nn)<64
    m=lin(X,mm[0])&lin(X,mm[1]);n=lin(X,nn[0])&lin(X,nn[1])
    # q14=a (quadratic), q15=b, q30=c. Reuse q30 as m, q15 as n.
    # c=1: pay once for m. b=1: make m only if missing, then n.
    gen=product(Q,*mm,30)
    seq+=['HMR q30 b2706']+when(2706,gen+phase(Xq|{14:a,15:b,30:m},c))
    seq+=['HMR q15 b2707']
    seq+=when(2707,['BIT_INVERT b2706']+when(2706,gen)+['BIT_INVERT b2706']+
              product(Q,*nn,15)+phase(Xq|{14:a,30:m,15:n},b)+erase(15,2708,Xq,n))
    # Compute OR in a fresh classical bit by a disjoint sum.
    seq+=['BIT_INVERT b2709 if b2706','BIT_INVERT b2706']+when(2706,['BIT_INVERT b2709 if b2707'])+['BIT_INVERT b2706']
    seq+=when(2709,erase(30,2710,Xq,m))+erase(14,2711,Xq,a)
    seq+=['CCX q7 q35 q9',cx(7,35),'Z q9 if b2703']
    return seq
def build(out):
    parent=ROOT/'compact36.kmb'
    assert hashlib.sha256(parent.read_bytes()).hexdigest()=='c7fbfac212cd998601fd70254e136e982a336b12158038b637e7e70b5990ca82'
    raw=str(kickmix.Circuit.from_file(str(parent))).splitlines()
    s=raw[23:];R=restore(json.loads((ROOT/'plan.json').read_text()))
    pre,R,post=solve(s,R)
    rows=pre+['HMR q9 b2703']+borrow(s)+R+post
    k=kickmix.Circuit('\n'.join(raw[:23]+rows)+'\n')
    k.to_file(str(out),format='kmb')
    assert str(kickmix.Circuit.from_file(str(out))).splitlines()==raw[:23]+rows
    res=count(str(out));res.update(reaction_depth=k.reaction_depth(),restoration_rows=len(R))
    assert res['mean_paid']==1422.9375 and res['mean_rot']==33 and res['qubits']==36
    return res
if __name__=='__main__':print(json.dumps(build(Path(sys.argv[1] if len(sys.argv)>1 else 'q9_36.kmb')),indent=2))
