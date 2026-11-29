# Adapted from pinned parallel branch 3af04472b5f3ad3791cc39f09e17670198cbbc8c.
# Original source and hashes: evidence/parallel-v110/changed_sources.zip.
"""Native exact compute/observe/uncompute versus routed phase with identical RNG use."""
import io
import hashlib
import kickmix as km
from routed_phase import grouped_gates
from toeplitz_pipeline import compile_map, serialize

def components(n=17):
    m=[list(range(12*j,12*j+12)) for j in range(n)]
    a=[list(range(12*j,12*j+12)) for j in range(n)]
    b=[list(range(12*(n+j),12*(n+j)+12)) for j in range(n)]
    parity=12*n+13; last_coin=parity+1
    donor,_=compile_map(n,"interpolated",raw_tape=True)
    yobs=[(144,(12*(2*n+k)+j,),0,m[k][j]) for k in range(n) for j in range(12)]
    original=donor+yobs+donor
    routed=grouped_gates(a,b,m,parity,routed=True)+yobs
    coins=sum(op==80 for op,*_ in original)
    assert coins==2*(2*n-1)*(42+12)
    # No live consumer of the donor's private R/HMR outcomes. Consume each
    # independent stream word on a private clean line; discard it, while
    # restoring the classical scratch to the old boundary ABI.
    sink=12*n+12
    routed.extend([(80,(878,),sink,0)]*coins)
    routed.append((64,(),sink,0))
    # Observable trailing HMR. If even one private coin is omitted, this
    # branch bit (and associated phase if q899=1) is generally different.
    tail=(80,(899,),last_coin,0)
    def encode(g):
        g=g+[tail]
        raw=serialize(g,900,last_coin+1)
        c=km.Circuit.from_file(io.BytesIO(raw),format="kmb")
        return c,dict(ops=len(c),static_paid=int(c.operation_statistics().num_toffoli_like),
                      hmr=sum(op==80 for op,*_ in g),sha256=hashlib.sha256(raw).hexdigest())
    return encode(original),encode(routed)
