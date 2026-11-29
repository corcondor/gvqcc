"""Retained-value GF4096^2 bilinear maps with three clean work qubits.

Y ^= AB, lower Toeplitz, cyclic convolution and Hankel correlation. Output
registers may be dirty. Interpolation uses reversible frames on retained input
and output registers; no full product or evaluation registers are allocated.
"""
from functools import lru_cache
from tensor_observers import base_reference as mul,ext_reference,tensor,encode
from toeplitz_pipeline import bits

DEL=3169


@lru_cache(None)
def power(a,k):
    z=1
    while k:
        if k&1:z=mul(z,a)
        a=mul(a,a);k>>=1
    return z


@lru_cache(None)
def tensor126():
    out=[]
    for l,r,z in tensor(12):
        out.append((l,r,z|(z<<12)))
        out.append((l<<12,r<<12,mul(DEL,z)))
        out.append((l|(l<<12),r|(r<<12),z<<12))
    for i in range(24):
        for j in range(24):
            got=0
            for l,r,z in out:
                if l>>i&1 and r>>j&1:got^=z
            assert got==ext_reference(1<<i,1<<j)
    return tuple(out)


@lru_cache(None)
def operand_route(terms):
    todo=set(range(len(terms)));prev=(0,0);out=[]
    while todo:
        i=min(todo,key=lambda i:(((terms[i][0]^prev[0]).bit_count()+
                                  (terms[i][1]^prev[1]).bit_count()),i))
        todo.remove(i);out.append(terms[i]);prev=terms[i][:2]
    return tuple(out)


def dimensions(kind,n):
    if kind in ('lower','cyclic'):return n,n,n
    if kind=='hankel':return 2*n-1,n,n
    raise ValueError('kind must be lower, cyclic or hankel')


def pairs(kind,n):
    if kind=='lower':return [(i,j,i+j) for i in range(n) for j in range(n-i)]
    if kind=='cyclic':return [(i,j,(i+j)%n) for i in range(n) for j in range(n)]
    if kind=='hankel':return [(k+j,j,k) for k in range(n) for j in range(n)]
    raise ValueError(kind)


@lru_cache(None)
def interpolation(kind,n):
    m,b,o=dimensions(kind,n);count=m+b-1;points=list(range(count));lagrange=[]
    powers=[tuple(power(t,j) for j in range(count)) for t in points]
    for t in points:
        poly=[1];den=1
        for q in points:
            if q==t:continue
            new=[0]*(len(poly)+1)
            for j,c in enumerate(poly):new[j]^=mul(c,q);new[j+1]^=c
            poly=new;den=mul(den,t^q)
        inverse=power(den,4094);assert mul(den,inverse)==1
        lagrange.append([mul(x,inverse) for x in poly])
    if kind=='lower':weights=[row[:n] for row in lagrange]
    elif kind=='cyclic':weights=[[row[k]^(row[k+n] if k+n<count else 0) for k in range(n)] for row in lagrange]
    else:weights=[row[n-1:n-1+n] for row in lagrange]
    # All word-level bilinear coefficients, including selected/folded outputs.
    wanted=set(pairs(kind,n))
    for i in range(m):
        for j in range(b):
            for k in range(o):
                got=0
                for t in points:
                    exponent=i+(b-1-j if kind=='hankel' else j)
                    got^=mul(powers[t][exponent],weights[t][k])
                assert got==int((i,j,k) in wanted)
    return tuple(powers),tuple(tuple(w) for w in weights)


@lru_cache(None)
def scalar_edges(c):
    """Base-field scalar multiplication acts independently on both halves."""
    return tuple((half+i,half+j) for half in (0,12) for i in range(12) for j in bits(mul(c,1<<i)))


def compile_value(kind='lower',n=12,mode='interpolated',*,instrument=True,qubit_map=None,bit_ids=(0,1,2)):
    if mode not in ('base126','rank99','interpolated'):raise ValueError('unknown synthesis mode')
    m,b,o=dimensions(kind,n)
    if n<1 or 24*(m+b+o)>876:raise ValueError('live registers do not fit below the three clean work qubits')
    A=[list(range(24*i,24*(i+1))) for i in range(m)]
    B=[list(range(24*(m+i),24*(m+i+1))) for i in range(b)]
    Y=[list(range(24*(m+b+i),24*(m+b+i+1))) for i in range(o)]
    work=(876,877,878);flag,coin,probe=0,1,2;g=[(129,(),0,flag)]
    def emit(op,*qs,bit=0,cond=0):g.append((op,qs,bit,cond))
    def scatter(src,dst,c):
        if src==dst:raise ValueError('aliased scalar shear')
        for i,j in scalar_edges(c):emit(33,src[i],dst[j])
    terms=operand_route(tensor126() if mode=='base126' else tensor(24))
    count_hmr=0;product_calls=0
    def product(a,b,y,weight=1):
        nonlocal count_hmr,product_calls
        product_calls+=1;prev=(0,0)
        for l,r,z in terms:
            for j in bits(prev[0]^l):emit(33,a[j],work[0])
            for j in bits(prev[1]^r):emit(33,b[j],work[1])
            emit(49,*work)
            scaled=mul(weight,z&4095)|(mul(weight,z>>12)<<12)
            for j in bits(scaled):emit(33,work[2],y[j])
            emit(80,work[2],bit=coin);emit(160,work[0],work[1],cond=coin)
            count_hmr+=1;prev=(l,r)
        for j in bits(prev[1]):emit(33,b[j],work[1])
        for j in bits(prev[0]):emit(33,a[j],work[0])
    plans=[]
    if mode!='interpolated':
        for i,j,k in pairs(kind,n):product(A[i],B[j],Y[k])
    else:
        powers,weights=interpolation(kind,n)
        # Use the output word with most nonzero weights as a shared pivot.
        preferred=max(range(o),key=lambda k:(sum(bool(w[k]) for w in weights),-k))
        for t,w in enumerate(weights):
            candidates=[k for k,x in enumerate(w) if x]
            if not candidates:continue
            p=preferred if w[preferred] else candidates[0]
            inverse=power(w[p],4094)
            ratios=tuple(mul(x,inverse) if k!=p else 0 for k,x in enumerate(w))
            plans.append((t,p,w[p],ratios))
        current_a=(0,)*m;current_b=(0,)*b;current_frame=None
        # Evaluation points are grouped by output pivot to share reversible
        # dirty-target fanout frames. No quantum output is measured.
        plans.sort(key=lambda x:(x[1],x[0]))
        bank_b=list(reversed(B)) if kind=='hankel' else B
        def input_frame(bank,old,new):
            for j in range(1,len(bank)):scatter(bank[j],bank[0],old[j]^new[j])
        def target_frame(old,new):
            if old is not None and new is not None and old[0]==new[0]:
                p=old[0]
                for k in range(o):
                    if k!=p:scatter(Y[p],Y[k],old[1][k]^new[1][k])
                return
            for frame in (old,new):
                if frame is None:continue
                p,ratios=frame
                for k in range(o):
                    if k!=p:scatter(Y[p],Y[k],ratios[k])
        for t,p,w,ratios in plans:
            va=powers[t][:m];vb=powers[t][:b]
            input_frame(A,current_a,va);input_frame(bank_b,current_b,vb)
            target_frame(current_frame,(p,ratios))
            product(A[0],bank_b[0],Y[p],w)
            current_a,current_b,current_frame=va,vb,(p,ratios)
        target_frame(current_frame,None)
        input_frame(bank_b,current_b,(0,)*b);input_frame(A,current_a,(0,)*m)
    # Match the largest baseline's private RNG sites under exactly the same flag.
    target_hmr=126*len(pairs(kind,n))
    assert count_hmr<=target_hmr
    for _ in range(target_hmr-count_hmr):emit(80,work[2],bit=coin)
    emit(64,bit=coin);emit(1)
    if instrument:
        # A subsequent value consumer distinguishes this API from phase-only.
        emit(32,Y[0][0],A[0][0]);emit(80,899,bit=probe)
    else:
        # KMB requires the declared width to equal the largest mentioned index.
        # This identity keeps an arbitrary q899 unchanged in the public program.
        emit(17,899);emit(17,899)
    if len(bit_ids)!=3 or len(set(bit_ids))!=3 or min(bit_ids)<0:
        raise ValueError('flag, private coin and optional probe must have distinct nonnegative bit ids')
    mapping=list(range(900)) if qubit_map is None else list(qubit_map)
    if len(mapping)!=900 or set(mapping)!=set(range(900)):
        raise ValueError('quantum layout must be a permutation of all 900 physical wires')
    remapped=[]
    for op,qs,bit,cond in g:
        remapped.append((op,tuple(mapping[q] for q in qs),bit_ids[bit] if op&64 else 0,
                         bit_ids[cond] if op&128 else 0))
    if not any(899 in qs for op,qs,bit,cond in remapped):
        remapped.extend([(17,(899,),0,0),(17,(899,),0,0)])
    extent=max(bit_ids if instrument else bit_ids[:2])+1
    c,info,raw=encode(remapped,extent)
    info.update(kind=kind,n=n,mode=mode,input_words=m+b,output_words=o,
        live_bits=24*(m+b+o),clean_work_qubits=3,output_may_be_dirty=True,
        multiplication_calls=product_calls,meaningful_hmr=count_hmr,
        private_rng_sites=target_hmr,interpolation_points=len(plans),
        word_tensor_coefficients=(m*b*o if mode=='interpolated' else 0),instrumented=instrument,
        canonical_layout=qubit_map is None and tuple(bit_ids)==(0,1,2))
    def mapped(bank):return [[mapping[q] for q in word] for word in bank]
    return c,info,raw,dict(a=mapped(A),b=mapped(B),y=mapped(Y),flag=bit_ids[0],
                          coin=bit_ids[1],probe=bit_ids[2],work=[mapping[q] for q in work],probe_qubit=mapping[899])


if __name__=='__main__':
    import argparse,json
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kind',choices=['lower','cyclic','hankel'],default='lower')
    p.add_argument('--n',type=int,default=12);p.add_argument('--mode',choices=['base126','rank99','interpolated'],default='interpolated')
    p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    c,info,raw,layout=compile_value(a.kind,a.n,a.mode,instrument=False)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_bytes(raw);print(json.dumps(info,indent=2))
