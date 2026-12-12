"""Projection and degree certificate for the b2107 cleanup in early36.kmb.
Run: python degree_tail.py /path/to/early36.kmb /path/to/base
The second argument supplies sym.py. No KMB is edited.
"""
from pathlib import Path
import hashlib,itertools,json,sys
import kickmix
import numpy as np

def project(path):
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
    import sym
    ops=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
    assert ops[19307]=='HMR q30 b2100' and ops[19409]=='HMR q14 b2107'
    s=sym.State()
    s.apply(ops[:19307])
    base=[1,12,16,20,21,26,27,31,34,35]
    easy=[7,8,9,18]
    hard=[14,15,23,24,25,30]
    z=np.zeros(sym.N,dtype='u4')
    for j in reversed(base+easy+hard):
        v=s.q[j]
        assert not any(map(len,v))
        data=v.get(frozenset(),0).to_bytes((sym.N+7)//8,'little')
        z=z*2+np.unpackbits(np.frombuffer(data,dtype='u1'),bitorder='little')[:sym.N]
    words=np.unique(z)
    assert len(words)==len(np.unique(words&1023))==768
    out=dict(circuit_sha256=digest,inputs=sym.N,cut=19307,local_words=len(words),
             data=base,easy=easy,hard=hard)
    return out,[(1<<len(words))-1]+[int.from_bytes(np.packbits((words>>i)&1,bitorder='little'),'little') for i in range(20)]

def check(U,A):
    basis={}
    def insert(v,b=0):
        while v:
            i=v.bit_length()
            if i not in basis:
                basis[i]=(v,b)
                return 0
            x,c=basis[i]
            v^=x
            b^=c
        return b
    out=[]
    insert(U[0])
    for d in range(1,7):
        for cols in itertools.combinations(U[1:],d):
            r=U[0]
            for v in cols:r&=v
            insert(r)
        prev=basis.copy()
        kernel=[]
        for i,x in enumerate(A):
            y=insert(x,1<<i)
            if y:kernel.append(y)
        out.append(dict(degree=d,rank=len(prev),kernel_basis=kernel))
        basis=prev
    return out

if __name__=='__main__':
    sys.path.insert(0,str(Path(sys.argv[2]).resolve()))
    out,q=project(Path(sys.argv[1]))
    E,A=q[:15],q[15:]
    out['E']=e=check(E,A)
    out['E_plus_q15']=f=check(E+[A[1]],A)
    assert [x['kernel_basis'] for x in e]==[[],[],[],[2],[2],[1,2,4,8,16,32]]
    assert all(x['kernel_basis']==[2] for x in f[:4])
    print(json.dumps(out,indent=2))
