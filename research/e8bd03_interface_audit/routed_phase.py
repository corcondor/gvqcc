# Adapted from pinned parallel branch 3af04472b5f3ad3791cc39f09e17670198cbbc8c.
# Original source and hashes: evidence/parallel-v110/changed_sources.zip.
"""Zero-paid Toeplitz observer with operand frames grouped by binary rank term."""
import hashlib
import io
import kickmix as km
from toeplitz_pipeline import TERMS, bits, serialize

def term_schedule(routed,*,terms=TERMS,width=12):
    residues=set(range(len(terms)))
    if not routed:
        for l,r,v in terms:yield next(bits(l)),next(bits(r)),[(l,r,v)]
        return
    while residues:
        def supports(i,p,q):return (terms[i][0]>>p&1) and (terms[i][1]>>q&1)
        _,lp,rp=max((sum(supports(i,p,q) for i in residues),p,q)
                    for p in range(width) for q in range(width))
        group={i for i in residues if supports(i,lp,rp)}
        base=-1
        def point(i):return terms[i][:2] if i>=0 else (1<<lp,1<<rp)
        def cost(i,j):
            a,b=point(i);c,d=point(j)
            return (a^c).bit_count()+(b^d).bit_count()
        def route(start):
            todo=group-{start}
            p=[base,start]
            while todo:
                u=min(todo,key=lambda j:(cost(p[-1],j),j))
                p.append(u)
                todo.remove(u)
            p.append(base)
            while True:
                best=(0,0,0)
                for i in range(1,len(p)-2):
                    for j in range(i+1,len(p)-1):
                        delta=cost(p[i-1],p[j])+cost(p[i],p[j+1])-cost(p[i-1],p[i])-cost(p[j],p[j+1])
                        best=min(best,(delta,i,j))
                if best[0]>=0:break
                _,i,j=best
                p[i:j+1]=reversed(p[i:j+1])
            return sum(cost(i,j) for i,j in zip(p,p[1:])),p[1:-1]
        picks=min(route(i) for i in sorted(group))[1]
        assert set(picks)==group
        yield lp,rp,[terms[i] for i in picks]
        residues-=group

def grouped_gates(a,b,m,parity,*,routed=False,terms=TERMS,width=12):
    """Return a tape. The caller loans a clean classical parity bit."""
    n=len(a)
    if not (0<n==len(b)==len(m) and all(len(w)==width for w in [*a,*b,*m])):
        raise ValueError("expected matched tensor words")
    if not terms or any(not (0<l<1<<width and 0<r<1<<width and 0<z<1<<width) for l,r,z in terms):
        raise ValueError("tensor masks must be nonzero and fit word width")
    quantum=[q for w in [*a,*b] for q in w]
    classical=[c for w in m for c in w]
    if len(set(quantum))!=len(quantum) or parity in classical:
        raise ValueError("aliased operand wires or parity bit overlaps masks")
    g=[]
    def emit(op,*args,bit=0,cond=0):g.append((op,args,bit,cond))
    # The caller loans an initially clean classical bit, restored to zero.
    for lp,rp,batch in term_schedule(routed,terms=terms,width=width):
        def delta(words,d,p):
            assert not ((d>>p)&1)
            for w in words:
                for j in bits(d):emit(33,w[j],w[p])
        pl,pr=1<<lp,1<<rp
        for l,r,v in batch:
            delta(a,pl^l,lp);delta(b,pr^r,rp)
            pl,pr=l,r
            for k in range(n):
                emit(64,bit=parity)
                for z in bits(v):emit(194,bit=parity,cond=m[k][z])
                for i in range(k+1):emit(160,a[i][lp],b[k-i][rp],cond=parity)
                if not routed:emit(64,bit=parity)
        delta(b,pr^(1<<rp),rp);delta(a,pl^(1<<lp),lp)
    if routed:emit(64,bit=parity)
    return g

def compile_grouped(n=17,*,routed=False):
    a=[list(range(12*j,12*j+12)) for j in range(n)]
    b=[list(range(12*(n+j),12*(n+j)+12)) for j in range(n)]
    m=[list(range(12*j,12*j+12)) for j in range(n)]
    parity=12*n+13
    g=grouped_gates(a,b,m,parity,routed=routed)
    # Keep the externally declared width and classical extent.
    g += [(17,(899,),0,0),(17,(899,),0,0),
          (66,(),parity,0),(66,(),parity,0)]
    raw=serialize(g,900,parity+1)
    c=km.Circuit.from_file(io.BytesIO(raw),format="kmb")
    stats=c.operation_statistics()
    assert len(c)==len(g) and stats.num_toffoli_like==0 and c.num_qubits==900
    return c,dict(mode="routed" if routed else "grouped",instructions=len(c),static_paid=0,
                  cx=sum(op==33 for op,*_ in g),guarded_cz=sum(op==160 for op,*_ in g),
                  classical=sum(op in (64,194) for op,*_ in g),hmr=sum(op==80 for op,*_ in g),
                  raw_sha256=hashlib.sha256(raw).hexdigest())
