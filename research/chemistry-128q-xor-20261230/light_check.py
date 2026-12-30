"""Exact arbitrary-input XOR and history check for these unconditional CCX/HMR circuits."""
import argparse,json,hashlib
from pathlib import Path
import kickmix as km
import numpy as np
from arbitrary import addr,BANKS,C,N
def verify(folder,table,k):
    path=Path(folder)/f'angle_k_{k}.kmb'
    c=km.Circuit.from_file(str(path))
    assert c.num_qubits<=128 and c.num_bits==1
    assert {r:[x.id for x in v]for r,v in c.register_data.items()}==dict(selection=list(range(11)),**{f'word_{j}':list(range(11+7*j,18+7*j))for j in range(5)})
    q=addr()[1:]+[1<<(N+i)for i in range(35)]+[0]*82
    goal=q[:]
    z=table[:,5*k:5*k+5]^table[:,5*(k-1):5*k]
    for i in range(35):
        goal[11+i]^=int.from_bytes(np.packbits((z[:,i//7]>>(i%7))&1,bitorder='little').tobytes(),'little')
    phase=cost=hmr=0
    for line in str(c).splitlines():
        op,*a=line.split()
        if op in ('REGISTER','APPEND_TO_REGISTER'):continue
        if op in ('Z','CZ'):
            assert a[-2:]==['if','b0'] and hmr
            r=C
            for arg in a[:-2]:
                t=q[int(arg[1:])]
                assert t<=C
                r &= t
            phase^=r
        elif op=='HMR':
            i=int(a[0][1:]);assert a[1:]==['b0'] and not phase and q[i]<=C
            phase=q[i];q[i]=0;hmr+=1
        else:
            assert 'if' not in a
            w=[int(t[1:])for t in a]
            if op=='X':q[w[0]]^=C
            elif op=='CX':q[w[1]]^=q[w[0]]
            elif op=='CCX':
                x,y,z=w;assert q[x]<=C and q[y]<=C
                q[z]^=q[x]&q[y];cost+=1
            else:raise ValueError(op)
    assert not phase and q==goal,(k,phase,[i for i,j in enumerate(q)if j!=goal[i]])
    return dict(bank=k,status='PASS',paid=cost,hmr=hmr,width=c.num_qubits,depth=c.reaction_depth(),ops=len(c),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise SystemExit('run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--banks',type=int,nargs='+',default=BANKS)
    a=p.parse_args()
    table=np.load(a.source/'submission.npz',allow_pickle=False)['angle_words']
    assert table.shape==(1219,75) and table.dtype.kind in 'ui' and table.min()>=0 and table.max()<=127
    records=[verify(a.output,table,k)for k in a.banks]
    print(json.dumps(dict(addresses=N,arbitrary_word_bits=35,all_histories=True,paid=sum(r['paid']for r in records),banks=records),indent=2))
