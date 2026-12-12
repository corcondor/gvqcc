"""Parity obstruction to degree two on the slice q29=0."""
import itertools,struct,subprocess
from spans import *
def quad(st,directions):
    v=pack(st);n=16384
    
    sample=v[(v>>29&1)==0];sample=sample[np.random.default_rng(11).choice(len(sample),n,replace=False)]
    one=(1<<n)-1
    Q={j:int.from_bytes(np.packbits((sample>>j)&1,bitorder='little'),'little') for j in range(36) if st.q[j]}
    out=[]
    for w in directions:
        f=Q[w[0]]
        a=[q^(f if i in w else 0) for i,q in Q.items() if i!=w[0]]
        b=[one]+a+[s&t for s,t in itertools.combinations(a,2)]
        buf=struct.pack('<ii',n,len(b))+b''.join(t.to_bytes(n//8,'little')for t in b+[f])
        rank,z,*ids=map(int,subprocess.check_output(['./dual'],input=buf).split())
        if z!=-1:
            mask=sum(1<<i for i in ids)
            assert len(set(ids))==len(ids) and (mask&f).bit_count()%2==1 and all((mask&t).bit_count()%2==0 for t in b)
        out.append(dict(d=w,rank=rank,terms=len(b),parity_witness=len(ids),excluded=(z!=-1)))
    return out
