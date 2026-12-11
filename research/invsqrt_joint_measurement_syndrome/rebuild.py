"""Rebuild the exact paired-HMR basis change on the pinned 36Q circuit.
No competition submission or external writes. This is a score-neutral control,
not a paid reduction. Only stdlib; native binary v2 layout from prior research.
"""
import hashlib,struct,sys
from pathlib import Path
PARENT="f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
CHILD="9b4160450323744787c7b2110904229e7e5f73fe9680b06404d49635a24580ed"
def rewrite(raw):
    assert hashlib.sha256(raw).hexdigest()==PARENT
    header=struct.Struct("<4I9Q"); h=list(header.unpack_from(raw,16))
    sections=[]; pos=16+header.size
    while pos<len(raw):
        t,n=struct.unpack_from("<QQ",raw,pos);pos+=16
        sections.append((t,raw[pos:pos+n]));pos+=n
    cols=dict(sections)
    wirecols={0:(),1:(7,),2:(5,6),3:(2,3,4)}
    ints={i:iter(struct.iter_unpack("<I",cols[i])) for i in range(2,10)}
    ops=[]
    for op in cols[1]:
        w=tuple(next(ints[i])[0] for i in wirecols[(op>>4)&3])
        m=next(ints[8])[0] if op&64 else None
        c=next(ints[9])[0] if op&128 else None
        ops.append((op,w,m,c))
    assert len(ops)==h[4] and h[1]==36
    assert ops[24023:24025]==[(80,(30,),1387,None),(80,(34,),1388,None)]
    ops[24023:24025]=[(33,(30,34),None,None),*ops[24023:24025],(194,(),1387,1388)]
    out={i:bytearray() for i in range(1,10)}
    for op,w,m,c in ops:
        out[1].append(op)
        for i,v in zip(wirecols[(op>>4)&3],w):out[i]+=struct.pack("<I",v)
        if op&64:out[8]+=struct.pack("<I",m)
        if op&128:out[9]+=struct.pack("<I",c)
    h[4]=len(ops)
    for a,b in [(5,2),(6,5),(7,7),(8,8),(9,9)]:h[a]=len(out[b])//4
    result=raw[:16]+header.pack(*h)
    for t,s in sections:
        s=out.get(t,s);result+=struct.pack("<QQ",t,len(s))+s
    assert hashlib.sha256(result).hexdigest()==CHILD
    return result
if __name__=="__main__":
    Path(sys.argv[2]).write_bytes(rewrite(Path(sys.argv[1]).read_bytes()))
