#!/usr/bin/env python3
"""Whole-tape lifetime coloring with full-domain zero tests at each write boundary."""
import re,json,hashlib,heapq
from pathlib import Path
from argparse import ArgumentParser
import numpy as np
from trace_kmb import km,replay,N,rotations
from elide import PIN
pat=re.compile(r'\bq(\d+)\b')
def parse(l):
    g,*args=l.split(); q=list(map(int,pat.findall(l)))
    w=q[-1:] if g in ('X','CX','CCX') else q[-2:] if g in ('SWAP','CSWAP') else q[:1] if g in ('HMR','R') else []
    return g,q,w
def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(a.parent));ls=str(c).splitlines()
    meta=[parse(l) for l in ls]
    W=[tuple(q for q in w if q>=22) for _,_,w in meta]
    nonzero=np.zeros((len(ls),14),np.bool_)
    for seed in (-1,17,503):
        v=np.zeros(14,dtype=bool)
        def capture(i,q,stack):
            if i:
                for j in W[i-1]:v[j-22]=q[j].any()
            nonzero[i]|=v
        replay(c,ls,N,seed,[],set(),callback=capture)
    Z=np.r_[nonzero,np.zeros((1,14),bool)]
    highest=max(Z.sum(axis=1))
    # Every ancilla reference and every positive state at either side of a
    # gate requires a physical slot; only all-zero seams may split intervals.
    opens={};intervals=[]
    for i,(g,Q,Wq) in enumerate(meta):
        for q in range(22,36):
            present=bool(Z[i,q-22] or Z[i+1,q-22] or q in Q)
            if present and q not in opens:opens[q]=i
            if q in opens and not Z[i+1,q-22]:
                intervals.append((opens.pop(q),i,q))
    assert not opens
    slots=[];busy=[];rewrites={};peak=0;hot=[]
    for lo,hi,q in sorted(intervals):
        while busy and busy[0][0]<lo:
            _,used=heapq.heappop(busy);heapq.heappush(slots,used)
        if slots:r=heapq.heappop(slots)
        else:r=22+peak;peak+=1;hot.append((lo,q))
        heapq.heappush(busy,(hi,r))
        for k in range(lo,hi+1):rewrites[k,q]=r
    d=dict(parent=PIN,inputs=N,seeds=[-1,17,503],intervals=len(intervals),max_nonzero_ancillae=int(highest),peak_allocated=peak+22,
           peak_witness=hot)
    a.out.mkdir(exist_ok=True,parents=True)
    if peak<14:
        def rewrite(i,l):
            def put(m):
                q=int(m[1]);return f'q{rewrites.get((i,q),q)}'
            return pat.sub(put,l)
        out=a.out/'lifetime.kmb';q=km.Circuit('\n'.join(rewrite(i,l) for i,l in enumerate(ls))+'\n');q.to_file(out,format='kmb')
        assert q.num_qubits==peak+22; d.update(sha256=hashlib.sha256(out.read_bytes()).hexdigest(),checks={})
        for seed in (71,92):
            u,*_,b=replay(c,ls,N,seed,[],set()); v,*_,e=replay(q,str(q).splitlines(),N,seed,[],set())
            assert np.array_equal(u,v) and b==e and e['input_restored'] and e['ancilla_clean']
            d['checks'][seed]=e
    (a.out/'lifetime.json').write_text(json.dumps(d,indent=2)+'\n')
    print(d,flush=True)
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
