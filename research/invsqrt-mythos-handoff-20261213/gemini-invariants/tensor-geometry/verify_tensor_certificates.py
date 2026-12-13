"""Verify finite tensor-geometry certificates against the pinned real KMB.
Original builder Syed Asad Ali (Apache-2.0). Retain upstream NOTICE/LICENSE.
Requires both owner-provided KMBs in the parent gemini-invariants directory.
No new candidate or native/official verification.
"""
import argparse,base64,functools,hashlib,itertools,json,sys,zlib
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D.parent))
from repro import K as OLD,parse,ser,trace,mul,meta,N
raw=(D.parent/'invsqrt36_1420_5000.kmb').read_bytes()
P='be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d'
assert hashlib.sha256(raw).hexdigest()==P
K=parse(raw);assert K[1][:4]==OLD[1][:4] and ser(K,K[-1])==raw
ops=K[-1];assert meta(ops)[-1]==1420.5 and ops[13764]==(80,(23,),1403,None)
doc=json.loads((D/'witnesses.json').read_text());assert doc['parent_sha256']==P
def inputs(k):
    d=doc[k];out=[];x=v=j=0
    for b in zlib.decompress(base64.b64decode(d['payload'])):
        v|=(b&127)<<j
        if b&128:j+=7
        else:x+=v;out.append(x);v=j=0
    assert j==0 and len(out)==d['count'] and len(set(out))==len(out) and all(1<=v<=N for v in out)
    assert hashlib.sha256(','.join(map(str,out)).encode()).hexdigest()==d['sha256_csv']
    return np.array(out,np.uint32)
def data_only(st,t):
    assert all(set(f)<={0} for f in st[t])
    return [f.get(0,0) for f in st[t]]
def selector(xs):
    st,*_=trace(ops,xs,13764,13765);A=(1<<len(xs))-1
    q=data_only(st,13764);r=data_only(st,13765)
    assert q[:23]+[0]+q[24:]==r
    z=q[23];assert z==(A^q[5])&(A^q[6])&(A^q[10])&(A^q[24])&q[26]
    return r,z,z&q[8]
def dual(q,target,n,d):
    A=(1<<n)-1;assert target.bit_count()%2==1
    W=[i for i,v in enumerate(q) if v];terms=0
    for k in range(d+1):
        for ss in itertools.combinations(W,k):
            v=A
            for j in ss:v&=q[j]
            assert v.bit_count()%2==0,(d,ss)
            terms+=1
    return dict(inputs=n,degree=d,nonzero_wires=W,monomials=terms,target_parity=1)
def rank(vs):
    B={}
    for v in vs:
        while v:
            k=v.bit_length()-1
            if k not in B:B[k]=v;break
            v^=B[k]
    return len(B)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');a=ap.parse_args()
    xs=inputs('selector');q,z,h=selector(xs);assert not h and not q[8]
    rec={'selector_dual':dual(q,z,len(xs),4)}
    xs=inputs('c8');st,B,gs,_=trace(ops,xs,13679,13685);A=(1<<len(xs))-1;an=B.anf(gs[13685]);g={m:A for m in an}
    def fixed(f):
        z=mul(f,g)
        if not z:return 0
        assert set(z)==set(an) and len(set(z.values()))==1
        return next(iter(z.values()))
    q=[fixed(f) for f in st[13685]];target=fixed(st[13679][15])
    rec['c8_dual']=dual(q,target,len(xs),3)
    xs=inputs('cache');st,*_=trace(ops,xs,13575,13575);q=data_only(st,13575);A=(1<<len(xs))-1
    factors=[A^q[j] for j in (5,6,10,24)]+[q[26]]
    partial=[functools.reduce(int.__and__,ss,A) for k in (2,3,4) for ss in itertools.combinations(factors,k)]
    r=rank([A]+q);s=rank([A]+q+partial);assert (r,s)==(37,62)
    rec['cache']={'inputs':len(xs),'affine_rank':r,'augmented_rank':s,'independent_partial_directions':s-r}
    if a.full:
        zc=hc=done=0
        for low in range(1,N+1,262144):
            xs=np.arange(low,min(low+262144,N+1),dtype=np.uint32)
            _,z,h=selector(xs);zc+=z.bit_count();hc+=h.bit_count();done+=len(xs)
            print('full',done,flush=True)
        assert (done,zc,hc)==(3133452,91894,21725)
        rec['selector_full']={'inputs':done,'selector_support':zc,'P5_support':hc}
    print(json.dumps(rec,indent=2))
if __name__=='__main__':main()
