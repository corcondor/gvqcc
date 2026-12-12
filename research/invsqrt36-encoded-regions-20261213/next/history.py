"""Relax the separate decoder at two endpoints. Lend every intermediate signal
from both arithmetic schedules to the decoder for free. Products among these
historical signals cost one. Sample parity witnesses certify negative results.
"""
from spans import *
from itertools import combinations
import struct,subprocess
def collect(ops,st):
    X=st.fork();history=set()
    for row in ops:
        try:X.apply([row])
        except ValueError as exc:
            if str(exc)!='unclosed condition':raise
        if row.split()[0] in ['CCX','CSWAP']:
            targets=[int(t[1:]) for t in row.split() if t.startswith('q')]
            for w in targets[-(2 if row.startswith('CSWAP') else 1):]:
                history.update(X.q[w].values())
    assert X.stack==[sym.ONE]
    return history
def basis(a):
    d={}
    for v in a:
        while v and v.bit_length() in d:v^=d[v.bit_length()]
        if v:d[v.bit_length()]=v
    return list(d.values())
def probe(cols,f,n):
    buf=struct.pack('<ii',n,len(cols))+b''.join(t.to_bytes(n//8,'little')for t in cols+[f])
    rank,z,*ids=map(int,subprocess.check_output(['./dual'],input=buf).split())
    if z!=-1:
        mask=sum(1<<i for i in ids)
        assert len(set(ids))==len(ids) and (mask&f).bit_count()%2==1 and all((mask&t).bit_count()%2==0 for t in cols)
    return dict(rank=rank,terms=len(cols),parity_witness=len(ids),excluded=z!=-1)
def run():
    s,edits,_=problem();rec=[]
    n=32768;sample=np.random.default_rng(123).choice(sym.N,n,replace=False).astype('u4')+1
    sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
    st=sym.State();st.q=[sym.scalar(int.from_bytes(np.packbits((sample>>i)&1,bitorder='little'),'little')) for i in range(22)]+[{}for _ in range(15)]
    for lo,hi,d0,opt in [(3,14,24,[13,17,28]),(18,22,10,[13,17,28])]:
        a=edits[lo-1][0];b=edits[hi-1][1]
        st.apply(s[st.clock:a]);assert all(not any(p) for p in st.q)
        before=s[a:b];after=before.copy()
        for l,h,r in reversed(edits[lo-1:hi]):after[l-a:h-a]=r
        assert not mask(before+after)&sum(1<<i for i in [d0]+opt)
        q=[p.get(frozenset(),0) for p in st.q];f=q[d0]
        history=collect(before,st)|collect(after,st)
        for u in range(8):
            d=[d0]+[j for k,j in enumerate(opt) if u>>k&1]
            c=basis([sym.ALL]+[p^(f if w in d else 0) for w,p in enumerate(q) if w!=d0]+sorted(history))
            lin=probe(c,f,n)
            quad=probe(c+[x&y for x,y in combinations(c,2)],f,n)
            rec.append(dict(span=[lo,hi],d=d,linear=lin,quadratic=quad))
    return dict(parent=SHA,sample=n,scope='Arbitrary simultaneous use of the two histories, necessary tests only. Positive membership on the sample is inconclusive.',tests=rec)
if __name__=='__main__':print(json.dumps(run(),indent=1))
