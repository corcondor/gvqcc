"""Recover the first bracket from a pool of all native CCX product columns."""
from pathlib import Path
import hashlib,json,sys
from gate_span import native,trace,OUTER
from live_rank import eliminate

def run(path):
    a,b=777600000,777725000
    n=2048;seed=202611290528;hold=(('w17',192),)
    s,y,states=native(path,{a,b},seed,n)
    w=states[a].copy();end=states[b]
    N=(1<<(n+192))-1
    center=lambda z:z^(N if z&1 else 0)
    B=[center(z) for z in y]
    D=[center(i^j) for i,j in zip(s[:48],y[:48],strict=True)]
    p=[];idx=[]
    for (i,op,x,y,t,mb,cond),sc in trace():
        if i<a or i>=b:continue
        assert sc==OUTER and op in (33,49)
        if op==33:w[y]^=w[x]
        else:
            z=w[x]&w[y];w[t]^=z;p.append(center(z));idx.append(i)
    assert w==end
    R=B+[center(z) for z in end]
    base=eliminate(R,D,n,hold)
    full=eliminate(R+p,D,n,hold,want_map=True)
    rows=list(map(lambda x:int(x,16),full.pop('readout')))
    bkeys=[x>>(len(R)) for x in rows]
    used=set(j for x in bkeys for j in range(len(idx)) if x>>j&1)
    pool=[]
    if Path('gate_span.json').stat().st_size>0:
        g=json.loads(Path('gate_span.json').read_text())['windows'][0]['events']
        los={r['gate'] for r in g if r['after']>r['before']}
        pool=[z for j,z in zip(idx,p,strict=True) if j in los]
    reduced=eliminate(R+pool,D,n,hold)
    with path.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='first-bracket historical witness pool, no native added wires admitted',
        sha256=sha,begin=a,end=b,total_historical_products=len(idx),only_locally_positive_count=len(pool),
        without_witness=base,all_products=full,locally_positive_only=reduced,
        selected_raw_products=len(used),selected_gate_indices=[idx[j] for j in sorted(used)],
        total_product_xor_terms=sum(x.bit_count() for x in bkeys))
if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
