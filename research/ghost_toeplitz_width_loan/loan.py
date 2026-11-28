"""Exact recurrence-coordinate loan, research only. Requires certified entry invariant
and certified zero scratch on exit. Not a Gray128 splice."""
import itertools, json, random, hashlib, sys
from pathlib import Path
D=Path(__file__).parent
G2=(2602,1301)
G3=(7,1,0) # example only, not a physical ghost
N=896
S=tuple(range(N,N+4))

def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z

def rows(g,j,words):
    """Target bit -> source parity, g low-to-high, leading coefficient 1."""
    assert len(set(itertools.chain.from_iterable(words)))==12*len(words)
    assert len(g)<=j<len(words) and all(len(w)==12 for w in words)
    return {t:{words[j-len(g)+k][u] for k,c in enumerate(g)
               for u in range(12) if (mul(c,1<<u)>>v)&1}
            for v,t in enumerate(words[j])}

def px(a,b):return a^b

def sub(p,t,replacement):
    out=set()
    for m in p:
        if t not in m:out^={m}
        else:
            for r in replacement:out^={frozenset((m-{t})|r)}
    if len(out)>100000 or any(len(m)>4 for m in out):raise ValueError('ANF cap')
    return out

def transport(p,body,scratch):
    # Forward propagation of inverse-coordinate formula under reversible gates.
    for op,*a in body:
        if op in ('X','CX','CCX'):
            t=a[-1]; p=sub(p,t,{frozenset([t]),frozenset(a[:-1])})
        elif op=='SWAP':
            x,y=a;p={frozenset(y if i==x else x if i==y else i for i in m) for m in p}
        elif op=='HMR':
            if any(a[0] in m for m in p):raise ValueError('measurement hits transported support')
        elif op not in ('Z','CZ','CCZ','CZ_IF'):raise ValueError('unsupported gate')
    # Scratch=0 at exit is a required independently proved premise.
    return {m for m in p if not m.intersection(scratch)}

def gates(p,t):
    result=[]
    for m in sorted(p,key=lambda m:(len(m),sorted(m))):
        a=sorted(m)
        if len(a)>2 or t in a:raise ValueError('return needs additional synthesis')
        result.append((('X','CX','CCX')[len(a)],*a,t))
    return result

def qargs(op,a):return a[:-1] if op in ('HMR','CZ_IF') else a

def loan(rel,body,scratch=S,max_extra=0):
    """Caller must certify entry rel and baseline scratch clean at both endpoints.
    Fail closed on live target access, unsupported transport, nonzero extra paid.
    Returns replacement tape with no references to scratch labels."""
    touched={q for op,*a in body for q in qargs(op,a)}
    choices=[(len(src),t) for t,src in rel.items() if t not in touched and t not in scratch]
    if len(choices)<len(scratch):raise ValueError('too few loan targets')
    targets=[t for _,t in sorted(choices)[:len(scratch)]];T=set(targets)
    enter=[];leave=[];mapping=dict(zip(scratch,targets))
    for t in targets:
        if rel[t]&(T|set(scratch)):raise ValueError('dependent loan targets')
        p={frozenset([q]) for q in rel[t]};enter+=gates(p,t)
        r=transport(p,body,set(scratch))
        if any(m&T for m in r):raise ValueError('return reads loan target')
        leave+=gates(r,t)
    if sum(g[0]=='CCX' for g in enter+leave)>max_extra:raise ValueError('paid cap')
    mapped=[]
    for op,*a in body:
        q=qargs(op,a);mapped.append((op,*(mapping.get(i,i) for i in q),*a[len(q):]))
    return enter+mapped+leave,targets,enter,leave

def simulate(tape,x,coins):
    x=list(x);phase=0
    for op,*a in tape:
        if op in ('X','CX','CCX'):x[a[-1]]^=int(all(x[i] for i in a[:-1]))
        elif op=='SWAP':x[a[0]],x[a[1]]=x[a[1]],x[a[0]]
        elif op in ('Z','CZ','CCZ'):phase^=int(all(x[i] for i in a))
        elif op=='HMR':phase^=coins[a[1]]&x[a[0]];x[a[0]]=0
        elif op=='CZ_IF':phase^=coins[a[-1]]&int(all(x[i] for i in a[:-1]))
        else:raise ValueError(op)
    return x,phase

def sequence(g,seed):
    w=list(seed)
    while len(w)<70:
        y=0
        for c,x in zip(g,w[-len(g):]):y^=mul(c,x)
        w.append(y)
    return [(v>>b)&1 for v in w for b in range(12)]

def fixture(g,hmr):
    w=[list(range(i*12,(i+1)*12)) for i in range(70)]
    rel=rows(g,69,w)
    # Peak body: four simultaneous products, observer phase, return,
    # then change a live source coordinate so the exit chart must transport.
    body=[('CCX',840+2*i,841+2*i,s) for i,s in enumerate(S)]
    body += [('CZ',s,848+i) for i,s in enumerate(S)]
    for i,s in enumerate(S):
        if hmr:body += [('HMR',s,i),('CZ_IF',840+2*i,841+2*i,i)]
        else:body += [('CCX',840+2*i,841+2*i,s)]
    p=next(iter(rel.values()));t=min(p)
    body += [('CX',855,t)]
    tape,targets,entry,exit=loan(rel,body)
    # Exercise nonlinear inverse substitution with exact cancellation separately.
    c=('CCX',856,857,t)
    assert transport({frozenset([t])},[c,c],set())=={frozenset([t])}
    assert transport({frozenset([t])},[c],set())=={frozenset([t]),frozenset([856,857])}
    return body,tape,targets,entry,exit

def fixtures(g):
    rng=random.Random(896+len(g));seeds=[[0]*len(g)]
    seeds += [[(1<<(i%12)) if j==i//12 else 0 for j in range(len(g))] for i in range(12*len(g))]
    seeds += [[rng.randrange(4096) for _ in g] for _ in range(4096)]
    return [sequence(g,s)+[rng.randrange(2) for _ in range(56)] for s in seeds]

def paid(tape):return sum(op in ('CCX','CCZ','CSWAP') for op,*_ in tape)

def test():
    results=[]
    for g in (G2,G3):
        X=fixtures(g)
        for hmr in (False,True):
            body,tape,T,E,L=fixture(g,hmr)
            for n,x in enumerate(X):
                assert all(simulate(E,x,[0]*4)[0][t]==0 for t in T)
                # Every HMR history for every test input (unitary case once).
                for coin in (itertools.product(range(2),repeat=4) if hmr else [(0,)*4]):
                    y,p=simulate(body,x+[0]*4,coin);z,q=simulate(tape,x,coin)
                    assert y[:N]==z and not any(y[N:]) and p==q,(n,coin)
            # Negative case: a generic non-ghost input must not be admitted.
            bad=X[0].copy();bad[T[0]]^=1
            assert simulate(E,bad,[0]*4)[0][T[0]]==1
            results.append(dict(degree=len(g),hmr=hmr,inputs=len(X),checks=len(X)*(16 if hmr else 1),
              targets=T,base_Q=900,new_Q=896,base_paid=paid(body),new_paid=paid(tape),
              entry_CX=len(E),return_CX=len(L),base_ops=len(body),new_ops=len(tape)))
    print(json.dumps(results,indent=2));return results

def native():
    import kickmix as km
    import numpy as np
    out=[]
    for g in (G2,G3):
        X=fixtures(g)
        for hmr in (False,True):
            body,tape,T,E,L=fixture(g,hmr);circs=[]
            for n,ops in [(900,body),(896,tape)]:
                b=km.CircuitBuilder();b.set_max_qubits(n);q=list(b.create_quantum_register(n,'W'));m=list(b.alloc_bits(4)) if hmr else []
                for op,*a in ops:
                    if op=='HMR':b.hmr(q[a[0]],m[a[1]])
                    elif op=='CZ_IF':b.ccz(q[a[0]],q[a[1]],m[a[2]])
                    else:getattr(b,op.lower())(*(q[i] for i in a))
                c=b.finish_circuit();path=D/f'ghost{len(g)}_{int(hmr)}_{n}.kmb';c.to_file(str(path),format='kmb');c=km.Circuit.from_file(str(path),format='kmb')
                assert c.num_qubits==n
                circs.append((n,c,hashlib.sha256(path.read_bytes()).hexdigest()))
            for seed in (19,97):
                for start in range(0,len(X),64):
                    batch=X[start:start+64];results=[]
                    for n,c,h in circs:
                        sim=km.Simulator(batch_size=len(batch),seed=seed+start,debug_print=False,counting_operations=True)
                        sim.use_same_registers_as(c);q=km.array([km.q(i) for i in range(n)])
                        A=np.array([x+[0]*(n-N) for x in batch],dtype=bool).T.copy();sim.write_across_shots(q,A);sim.do(c)
                        Y=sim.read_across_shots(q);P=sim.read_phase_flipped_across_shots();assert not Y[N:].any()
                        results.append((Y[:N].copy(),P.copy()))
                    assert all(np.array_equal(a,b) for a,b in zip(*results))
            out.append(dict(degree=len(g),hmr=hmr,paired_shots=2*len(X),sha256=[h for _,_,h in circs],native_paid=[int(c.operation_statistics().num_toffoli_like) for _,c,_ in circs]))
    (D/'native_receipt.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))

if __name__=='__main__':
    if '--native' in sys.argv:native()
    else:test()
