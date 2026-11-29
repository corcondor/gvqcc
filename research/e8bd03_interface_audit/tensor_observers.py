"""Retained-input bilinear tensor observers over GF4096 and its quadratic extension.

Quantum masks use CCZ. Classical masks use guarded CZ. Both are exact phase
observers, not substitutes for products that still have value consumers.
"""
from functools import lru_cache
import hashlib
import io
from pathlib import Path
import kickmix as km
from routed_phase import grouped_gates
from sparse_guard import serialize
from toeplitz_pipeline import TERMS as BASE, bits

ROOT=Path(__file__).resolve().parent
DEL=3169


def base_reference(a,b):
    p=0
    for i in range(12):
        if b>>i&1:p^=a<<i
    for i in range(22,11,-1):
        if p>>i&1:p^=0x1053<<(i-12)
    return p


def ext_reference(a,b):
    u,v=a&4095,a>>12;x,y=b&4095,b>>12
    p=base_reference(u,x);q=base_reference(v,y)
    return (p^base_reference(DEL,q))|((base_reference(u,y)^base_reference(v,x)^q)<<12)


@lru_cache(None)
def tensor(width):
    if width==12:terms=BASE;reference=base_reference
    elif width==24:
        data=(ROOT/'fused_residual/rank99.txt').read_bytes()
        assert hashlib.sha256(data).hexdigest()=='9b655d50dbc3870fe1b113459c1d95b67b4eb78f098804edd903a92d23280385'
        terms=[(m,m,z) for m,z in (map(int,s.split()) for s in data.decode().splitlines())]
        reference=ext_reference
    else:raise ValueError('supported field widths: 12, 24')
    for i in range(width):
        for j in range(width):
            got=0
            for l,r,z in terms:
                if l>>i&1 and r>>j&1:got^=z
            assert got==reference(1<<i,1<<j)
    return tuple(terms)


def route(terms):
    """Jointly route operand and quantum-observer forms; restore all three."""
    todo=set(range(len(terms)));prev=(0,0,0);out=[]
    while todo:
        k=min(todo,key=lambda k:(sum((a^b).bit_count() for a,b in zip(prev,terms[k])),k))
        todo.remove(k);out.append(terms[k]);prev=terms[k]
    return out


def quantum_phase(a,b,w,work=None,*,terms):
    width=len(a)
    if len(b)!=width or len(w)!=width or (work is not None and len(work)!=3):
        raise ValueError('three equal width operands; optional three clean work qubits')
    wires=list(a)+list(b)+list(w)+(list(work) if work is not None else [])
    if len(set(wires))!=len(wires):raise ValueError('aliased live or work qubits')
    if not terms or any(not 0<x<1<<width for term in terms for x in term):
        raise ValueError('tensor masks must be nonzero and fit operand width')
    if work is not None:
        g=[];prev=(0,0,0)
        for masks in route(terms):
            for src,old,new,t in zip((a,b,w),prev,masks,work):
                for i in bits(old^new):g.append((33,(src[i],t),0,0))
            g.append((48,tuple(work),0,0));prev=masks
        for src,mask,t in zip((a,b,w),prev,work):
            for i in bits(mask):g.append((33,(src[i],t),0,0))
        return g
    g=[]
    supports=[[sum((1<<i) for i,t in enumerate(terms) if t[d]>>p&1)
               for p in range(width)] for d in range(3)]
    live=(1<<len(terms))-1
    while live:
        _,pa,pb,pw=max(((supports[0][p]&supports[1][q]&supports[2][r]&live).bit_count(),p,q,r)
                      for p in range(width) for q in range(width) for r in range(width))
        group=supports[0][pa]&supports[1][pb]&supports[2][pw]&live
        indexes=list(bits(group));pivots=(pa,pb,pw);start=tuple(1<<p for p in pivots)
        def point(i):return start if i<0 else terms[i]
        def distance(i,j):return sum((a^b).bit_count() for a,b in zip(point(i),point(j)))
        todo=set(indexes);path=[-1]
        while todo:
            i=min(todo,key=lambda i:(distance(path[-1],i),i));todo.remove(i);path.append(i)
        path.append(-1)
        # A deterministic 2-opt pass reduces the CX count while keeping pivots.
        while True:
            best=(0,0,0)
            for i in range(1,len(path)-2):
                for j in range(i+1,len(path)-1):
                    delta=distance(path[i-1],path[j])+distance(path[i],path[j+1])-distance(path[i-1],path[i])-distance(path[j],path[j+1])
                    best=min(best,(delta,i,j))
            if best[0]>=0:break
            _,i,j=best;path[i:j+1]=reversed(path[i:j+1])
        prev=start
        for i in path[1:]:
            masks=point(i)
            for src,old,new,p in zip((a,b,w),prev,masks,pivots):
                assert not (old^new)>>p&1
                for bit in bits(old^new):g.append((33,(src[bit],src[p]),0,0))
            if i>=0:g.append((48,(a[pa],b[pb],w[pw]),0,0))
            prev=masks
        live^=group
    return g


def quantum_extension(*,three_base=False,ancilla_free=False,flag=0):
    a=list(range(24));b=list(range(24,48));w=list(range(48,72));work=[876,877,878]
    g=[(129,(),0,flag)]
    def cx(x,y):g.append((33,(x,y),0,0))
    if not three_base:g+=quantum_phase(a,b,w,None if ancilla_free else work,terms=tensor(24))
    else:
        # <W,AB> = <Wlo+Whi,P> + <DEL^t Wlo,Q> + <Whi,T>.
        for i in range(12):cx(w[12+i],w[i])
        g+=quantum_phase(a[:12],b[:12],w[:12],work,terms=tensor(12))
        for i in range(12):cx(w[12+i],w[i])
        qmask=list(range(840,852));edges=[]
        for j in range(12):
            for i in bits(base_reference(DEL,1<<j)):edges.append((w[i],qmask[j]))
        for x,y in edges:cx(x,y)
        g+=quantum_phase(a[12:],b[12:],qmask,work,terms=tensor(12))
        for x,y in reversed(edges):cx(x,y)
        for i in range(12):cx(a[12+i],a[i]);cx(b[12+i],b[i])
        g+=quantum_phase(a[:12],b[:12],w[12:],work,terms=tensor(12))
        for i in reversed(range(12)):cx(b[12+i],b[i]);cx(a[12+i],a[i])
    g.append((1,(),0,0))
    # Give the observer a real trailing measurement; both programs contain it.
    g.append((80,(899,),1,0))
    return encode(g,2)


def streamed_observer(n,width,*,flag):
    """Exact streamed product->phase->HMR baseline, fitting 900Q at n=17,width=24."""
    terms=tensor(width);g=[];base=n*width
    inner=base+width;parity=inner+1
    left,right,prod=876,877,878;p=list(range(840,840+width))
    def emit(op,*qs,bit=0,cond=0):g.append((op,qs,bit,cond))
    def form(src,mask,t):
        for i in bits(mask):emit(33,src+i,t)
    emit(129,cond=flag)
    for k in range(n):
        for i in range(k+1):
            a=width*i;b=width*(n+k-i)
            prev=(0,0)
            for l,r,z in route(terms):
                form(a,prev[0]^l,left);form(b,prev[1]^r,right);emit(49,left,right,prod)
                for j in bits(z):emit(33,prod,p[j])
                emit(80,prod,bit=inner);emit(160,left,right,cond=inner)
                prev=(l,r)
            form(b,prev[1],right);form(a,prev[0],left)
            for j in range(width):emit(144,p[j],cond=width*k+j)
            for j in range(width):emit(80,p[j],bit=base+j)
            prev=(0,0)
            for l,r,z in route(terms):
                form(a,prev[0]^l,left);form(b,prev[1]^r,right);emit(64,bit=parity)
                for j in bits(z):emit(194,bit=parity,cond=base+j)
                emit(160,left,right,cond=parity);prev=(l,r)
            form(b,prev[1],right);form(a,prev[0],left)
            for j in range(width):emit(64,bit=base+j)
    emit(64,bit=inner);emit(64,bit=parity);emit(1)
    return g,parity+1


def toeplitz_extension(n=17,*,streamed=False,compatible=True):
    width=24
    if not 1<=n<=17:raise ValueError('900Q streamed comparison supports 1..17 words')
    base=n*width;flag=base+width+2;probe=flag+1;B=probe+1
    if streamed:g,_=streamed_observer(n,width,flag=flag)
    else:
        a=[list(range(width*i,width*(i+1))) for i in range(n)]
        b=[list(range(width*(n+i),width*(n+i+1))) for i in range(n)]
        m=[list(range(width*i,width*(i+1))) for i in range(n)]
        parity=base+width+1
        g=[(129,(),0,flag)]
        g+=grouped_gates(a,b,m,parity,routed=True,terms=tensor(width),width=width)
        if compatible:
            # Every replaced coin is private and no later sampler consumes it
            # inside this component. Keep the active scope and total RNG sites.
            for _ in range(n*(n+1)//2*(len(tensor(width))+width)):
                g.append((80,(878,),base+width,0))
            g.append((64,(),base+width,0))
        g.append((1,(),0,0))
    g.append((80,(899,),probe,0))
    return encode(g,B),dict(flag=flag,probe=probe,mask_bits=base,private=list(range(base,flag)))


def encode(g,B):
    raw=serialize(g,900,B)
    return km.Circuit.from_file(io.BytesIO(raw),format='kmb'),dict(
        instructions=len(g),ccx=sum((t&127)==49 for t,*_ in g),ccz=sum((t&127)==48 for t,*_ in g),
        static_paid=sum((t&127) in (48,49) for t,*_ in g),hmr=sum((t&127)==80 for t,*_ in g),
        qubits=900,bits=B,sha256=hashlib.sha256(raw).hexdigest()),raw
