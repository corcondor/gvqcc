"""Exact factorization of PR377's cubic chart, keeping all 36 payload bits.

D3(S)[j] = D2(S)[j] + D2(S)[j-1]. D2(S)[2] is restored after
forming the tail, so the first three words have exactly the donor values.
"""
import hashlib
import importlib.util
from pathlib import Path
import zipfile
from sparse_guard import multiply

ROOT=Path(__file__).resolve().parent
DONOR='research/dqi_d10d11_hybrid/native_ghost36.py'


def load_donor():
    archive=ROOT/'evidence/pr377/changed_sources.zip'
    with zipfile.ZipFile(archive) as z:raw=z.read(DONOR)
    assert hashlib.sha256(raw).hexdigest()=='c6402e4c4143c41ff7838c26f87dfdf0cd0a7c35f295d5c4794d5c9497476610'
    target=ROOT/'donor_work/factor377/native_ghost36.py'
    target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw)
    spec=importlib.util.spec_from_file_location('pinned_ghost377',target)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module,dict(pr=377,source=DONOR,sha256=hashlib.sha256(raw).hexdigest())


def quadratic_edges(j):
    out=[]
    for const,source in ((1301,j-1),(2602,j-2)):
        for i in range(12):
            v=multiply(const,1<<i)
            for k in range(12):
                if v>>k&1:out.append((33,12*source+i,12*j+k,0,0,0))
    return out


def factored_edges():
    out=[]
    for j in range(69,1,-1):out+=quadratic_edges(j)
    for j in range(69,2,-1):
        for i in range(12):out.append((33,12*(j-1)+i,12*j+i,0,0,0))
    out+=list(reversed(quadratic_edges(2)))
    assert len(out)==9153
    return out


def components():
    donor,source=load_donor();old=donor.gate_tape();blocks=[];i=0
    while i<len(old):
        if old[i][0]!=33:i+=1;continue
        j=i+1
        while j<len(old) and old[j][0]==33:j+=1
        blocks.append((i,j));i=j
    assert len(blocks)==2 and all(b-a==12596 for a,b in blocks)
    edges=factored_edges();new=old[:]
    for (a,b),replacement in reversed(list(zip(blocks,(edges,list(reversed(edges)))))):
        new[a:b]=replacement
    assert [g for g in new if g[0]!=33]==[g for g in old if g[0]!=33]
    return old,new,source


if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();old,new,source=components();donor,_=load_donor()
    from sparse_guard import serialize
    raw=serialize([(t,(a,b,c)[:(t>>4&3)],m,k) for t,a,b,c,m,k in new],900,donor.B)
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_bytes(raw)
    print(json.dumps(dict(source=source,old_instructions=len(old),instructions=len(new),
        qubits=900,static_paid=34,sha256=hashlib.sha256(raw).hexdigest()),indent=2))
