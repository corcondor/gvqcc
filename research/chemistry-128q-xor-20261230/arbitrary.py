"""Convert a 16-column ANGLE bank to XOR on an arbitrary 35-bit input register."""
import argparse
from itertools import combinations
from pathlib import Path
from random import Random
import json
import kickmix as km
import numpy as np

N=1219
C=(1<<N)-1
PAIRS=list(combinations(range(1,5),2))
LOW=[a for n in range(2,5)for a in combinations(range(1,5),n)]
BANKS=[2,3,4,6,8,9,10,12,13,14]

def ids(x):
    while x:
        i=x&-x
        yield i.bit_length()-1
        x-=i

def add(b,v,m=0,insert=True):
    while v:
        j=v.bit_length()
        if j not in b:
            if insert:b[j]=v,m
            break
        w,q=b[j]
        v^=w
        m^=q
    return v,m

def addr():
    return [C]+[sum((j>>i&1)<<j for j in range(N))for i in range(11)]

def load(folder,k):
    z=np.load(Path(folder)/'submission.npz',allow_pickle=False)['angle_words'].astype(int)
    if z.shape!=(1219,75)or z.max()>127 or z.min()<0:raise ValueError('bad table')
    def words(j):
        return [int.from_bytes(np.packbits((z[:,5*j+i//7]>>(i%7))&1,bitorder='little').tobytes(),'little') for i in range(35)]
    rows=addr()
    for term in LOW:
        v=C
        for i in term:v&=rows[i]
        rows.append(v)
    B={}
    for i,x in enumerate(rows):assert add(B,x,1<<i)[0]
    q=rows[1:12]+words(k-1)+[0]*82
    source=km.Circuit.from_file(str(Path(folder)/f'angle_k_{k}.kmb'))
    code=str(source).splitlines()
    header=[s for s in code if s.startswith(('REGISTER ','APPEND_TO_REGISTER '))]
    assert len(header)==52
    pairs=[]
    for line in code:
        op,*a=line.split()
        if op not in ('X','CX','CCX','HMR'):continue
        assert 'if' not in a
        w=[int(x[1:])for x in a]
        if op=='X':q[w[0]]^=C
        elif op=='CX':q[w[1]]^=q[w[0]]
        elif op=='CCX':
            x,y=q[w[0]],q[w[1]]
            pairs.append((x,y))
            q[w[2]]^=x&y
        else:q[w[0]]=0
    assert q[11:46]==words(k)
    # Detect the independent suffix by its last dependency on an older CCX.
    H=[];T=[]
    def coord(x):
        r,w=add(B,x,0,False)
        if r:raise ValueError('unknown control')
        return w
    for x,y in pairs:
        u,v=coord(x),coord(y)
        if add(B,x&y,1<<len(rows))[0]:
            H.append((u,v));rows.append(x&y)
    assert len(pairs)-len(H)==6
    end=max(max(u,v).bit_length() for u,v in H)
    assert end>=95 and end<=97
    # Final prefix directions can be absent from tail controls only for
    # other models, in which case the output reconstruction is checked below.
    out=[coord(x^y)for x,y in zip(words(k-1),words(k))]
    for i,(u,v) in enumerate(H[end-23:]):
        w=sum(((m>>(i+end))&1)<<j for j,m in enumerate(out))
        assert w
        T.append((u,v,w))
    head=H[:end-23]
    lin=[sum(((m>>i)&1)<<j for j,m in enumerate(out))for i in range(end)]
    assert len(T)+len(head)+6==len(pairs)
    return header,head,T,lin

def solve(hole,free,controls):
    # An omitted quadratic is regenerated in one CCX. A survivor i stores
    # its canonical value XOR the omitted values listed in solution[i].
    b={}
    for v in controls:
        r,t=add(b,v&free,sum((v>>p&1)<<j for j,p in enumerate(hole)))
        if not r and t:return None
    sol={}
    for j,(v,t) in sorted(b.items()):
        for i in ids(v^(1<<(j-1))):t^=sol.get(i,0)
        if t:sol[j-1]=t
    return sol

def plan(head,T,k):
    n=23+len(head)
    d=n-94
    free=((1<<n)-1)^((1<<18)-1)
    A=tuple([13,14,15][:d])
    B=tuple([12,17,16][:d])
    init=solve(A,free&((1<<23)-1),[z for uv in head for z in uv])
    assert init is not None
    def fit(term,hole,sol):
        for v in term[:2]:
            r=sum((v>>p&1)<<j for j,p in enumerate(hole))
            for i,t in sol.items():
                if v>>i&1:r^=t
            if r:return False
        return True
    # All low-only lifts of the same initial hole, preserving the prefix.
    constraints=[z for uv in head for z in uv]
    alt=[x<<18 for x in range(32) if all((v&(x<<18)).bit_count()%2==0 for v in constraints)]
    from itertools import product
    def shifted(z):
        s=init.copy()
        for j,x in enumerate(z):
            for i in ids(x):s[i]=s.get(i,0)^(1<<j)
        return s
    opts=[]
    for A in combinations(range(12,18),d):
        B=next((p for p in [(12,17),(13,16),(14,15)] if set(p).isdisjoint(A)),None)
        if B is None: continue
        B=B+tuple(i for i in range(12,18)if i not in B+A)
        init=solve(A,free&((1<<23)-1),constraints)
        for z in product(alt,repeat=d):
            s=shifted(z)
            opts.append((sum(fit(t,A,s) for t in T),A,B[:d],s,B[:2]))
    _,A,B,init,anchor=max(opts,key=lambda a:a[0])
    pre=[t for t in T if fit(t,A,init)]
    rest=[t for t in T if not fit(t,A,init)]
    rng=Random(k)
    def build(hole,terms):
        return solve(hole,free,[x for t in terms for x in t[:2]])
    for count in ((2,3,5) if d==1 else (3,5)):
        holes=[B if i%2==0 else A for i in range(count)]
        if count==2:holes=[(anchor[0],),(anchor[1],)]
        for trial in range(15):
            rng.shuffle(rest)
            sets=[[]for i in holes]
            for t in rest:
                options=list(range(count))
                rng.shuffle(options)
                options.sort(key=lambda i:len(sets[i]))
                for i in options:
                    if build(holes[i],sets[i]+[t]) is not None:
                        sets[i].append(t)
                        break
                else:break
            else:
                return [(A,init,pre)]+[(h,build(h,S),S)for h,S in zip(holes,sets)]+[(A,init,[])]
    raise ValueError('no covering found')

def emit(folder,k):
    header,H,T,L=load(folder,k)
    n=len(L)
    A=plan(H,T,k)
    ops=header[:]
    def cx(a,b):
        if a==b or b is None:raise ValueError((a,b))
        ops.append(f'X q{b}' if a is None else f'CX q{a} q{b}')
    def ccx(a,b,c):
        if len({a,b,c})!=3:raise ValueError((a,b,c))
        ops.append(f'CCX q{a} q{b} q{c}')
    def cz(a,b):
        if a is None: a,b=b,a
        g='NEG' if a is None else f'Z q{a}' if b is None or a==b else f'CZ q{a} q{b}'
        ops.append(g+' if b0')
    def kill(a):ops.append(f'HMR q{a} b0')
    def cross(i,j):return 12+PAIRS.index(tuple(sorted([i,j])))
    wires={0:None,**{j+1:j for j in range(11)}}
    empty=list(range(127,45,-1))
    for j,term in enumerate(LOW,12):
        wires[j]=empty.pop()
        a,b=(term if len(term)==2 else (cross(*term[:2]),term[2]) if len(term)==3 else (cross(*term[:2]),cross(*term[2:])))
        ccx(wires[a],wires[b],wires[j])
    def hide(hole,sol):
        for i,t in sorted(sol.items()):
            for j in ids(t):cx(wires[hole[j]],wires[i])
        for h in hole:
            q=wires.pop(h)
            kill(q)
            a,b=LOW[h-12]
            cz(wires[a],wires[b])
            empty.append(q)
    def restore(hole,sol):
        for h in hole:
            a,b=LOW[h-12]
            wires[h]=empty.pop()
            ccx(wires[a],wires[b],wires[h])
        for i,t in sorted(sol.items()):
            for j in ids(t):cx(wires[hole[j]],wires[i])
    def mask(w,hole,sol):
        z=w
        for i,t in sol.items():
            if w>>i&1:
                for j in ids(t):z^=1<<hole[j]
        assert not any(z>>h&1 for h in hole)
        return z
    def compute(x,y):
        # Two Gaussian pivots realize any independent pair in place.
        p=next(ids(x&~1))
        for j in ids(x^(1<<p)):cx(wires[j],wires[p])
        if y>>p&1:y^=x^(1<<p)
        q=next(ids(y&~1&~(1<<p)))
        for j in ids(y^(1<<q)):cx(wires[j],wires[q])
        return wires[p],wires[q]
    hole,sol,_=A[0]
    hide(hole,sol)
    for j,(x,y) in enumerate(H,23):
        wires[j]=empty.pop()
        pos=len(ops)
        a,b=compute(mask(x,hole,sol),mask(y,hole,sol))
        rev=ops[pos:][::-1]
        ccx(a,b,wires[j])
        ops.extend(rev)
    assert not empty
    def linear(j):
        for s in ids(L[j]):cx(wires[j],11+s)
    for j in sorted(wires):linear(j)
    # Initially these are shifted basis vectors. Add back the missing
    # contribution the first time that their exact values are recovered.
    missing=hole
    for j,h in enumerate(hole):
        for i,t in sol.items():
            if t>>j&1:L[h]^=L[i]
    for hi,si,terms in A:
        if hi!=hole:
            hide(hi,si)
            restore(hole,sol)
            for h in missing:linear(h)
            missing=()
            hole,sol=hi,si
        for x,y,w in terms:
            pos=len(ops)
            a,b=compute(mask(x,hole,sol),mask(y,hole,sol))
            t=next(ids(w))
            for j in ids(w^(1<<t)):cx(11+t,11+j)
            rev=ops[pos:][::-1]
            ccx(a,b,11+t)
            ops.extend(rev)
    for j in reversed(range(len(H))):
        x,y=H[j]
        pos=len(ops)
        a,b=compute(mask(x,hole,sol),mask(y,hole,sol))
        rev=ops[pos:][::-1]
        kill(wires[23+j]);cz(a,b)
        ops.extend(rev)
    # q12 and q17 represent the disjoint address pairs (1,2), (3,4).
    aa,bb=next(p for p in [(12,17),(13,16),(14,15)] if set(p).isdisjoint(hole))
    for i in reversed(range(18,23)):
        kill(wires[i])
        z=LOW[i-12]
        if len(z)==4:cz(wires[aa],wires[bb])
        else:
            a=aa if set(LOW[aa-12]).issubset(z) else bb
            b=next(iter(set(z)-set(LOW[a-12])))
            cz(wires[a],wires[b])
        for j in ids(sol.get(i,0)):
            a,b=LOW[hole[j]-12]
            cz(wires[a],wires[b])
    for i in range(12,18):
        if i in hole:continue
        a,b=LOW[i-12]
        kill(wires[i]);cz(wires[a],wires[b])
    circuit=km.Circuit('\n'.join(ops))
    return circuit,dict(bank=k,dimension=n,windows=[len(tt) for _,_,tt in A],paid=sum(x.startswith('CCX ')for x in ops),ops=len(circuit),depth=circuit.reaction_depth(),width=circuit.num_qubits)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--banks',type=int,nargs='+',default=BANKS)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True)
    records=[]
    for k in a.banks:
        c,r=emit(a.source,k)
        c.to_file(str(a.output/f'angle_k_{k}.kmb'),format='kmb')
        print(r,flush=True)
        records.append(r)
    (a.output/'light.json').write_text(json.dumps(records,indent=2)+'\n')
