"""Separate parity obstruction to at most two products, for the surviving directions."""
import itertools,struct,subprocess
from spans import *
def cubic(st,directions):
    v=pack(st);n=16384
    x=np.random.default_rng(122).choice(sym.N,n,replace=False)
    sample=v[x]
    one=(1<<n)-1
    Q={j:int.from_bytes(np.packbits((sample>>j)&1,bitorder='little'),'little') for j in range(36) if st.q[j]}
    out=[]
    for w in directions:
        f=Q[w[0]]
        a=[q^(f if i in w else 0) for i,q in Q.items() if i!=w[0]]
        b=[one]+a+[s&t for s,t in itertools.combinations(a,2)]+[s&t&u for s,t,u in itertools.combinations(a,3)]
        buf=struct.pack('<ii',n,len(b))+b''.join(t.to_bytes(n//8,'little')for t in b+[f])
        rank,z,*ids=map(int,subprocess.check_output(['./dual'],input=buf).split())
        if z!=-1:
            mask=sum(1<<i for i in ids)
            assert len(set(ids))==len(ids) and (mask&f).bit_count()%2==1 and all((mask&t).bit_count()%2==0 for t in b)
        out.append(dict(d=w,rank=rank,terms=len(b),parity_witness=len(ids),excluded=(z!=-1)))
    return out
if __name__=='__main__':
 s,edits,gains=problem();st=sym.State();st.apply(s[:17253]);ans=cubic(st,[[10]+[i for k,i in enumerate([13,17,28]) if d>>k&1] for d in range(8)])
 print(json.dumps(ans,indent=1))
