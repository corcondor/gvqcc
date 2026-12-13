"""Independent 8985/9051 reproduction on exact original SHA. Research only.
Original circuit builder Syed Asad Ali, Apache-2.0; inherited NOTICE required.
"""
import argparse, json, sys, math
from pathlib import Path
import numpy as np
import optimize as O
def fmt(o):
    names={0:"PHASE",1:"PUSH/POP",16:"Z",17:"X",19:"Z_POW",32:"CZ",33:"CX",34:"SWAP",48:"CCZ",49:"CCX",50:"CSWAP",64:"BIT0",65:"BIT1",66:"BIT_XOR",80:"HMR"}
    return names.get(o.raw&127,str(o.raw))+" "+" ".join("q"+str(x) for x in o.wires)+(" b"+str(o.measurement) if o.measurement is not None else "")+(" if "+("NOT " if o.condition>>31 else "")+"b"+str(o.condition&0x7fffffff) if o.condition is not None else "")
def pivot(p):
    m=max(p);return m,p[m].bit_length()
def basis(cols):
    B={}
    for i,f in enumerate(cols):
        w=1<<i
        while f:
            p=pivot(f)
            if p not in B:B[p]=(f,w);break
            z,v=B[p];f=O.add(f,z);w^=v
    return B
def solve(B,f):
    w=0
    while f:
        p=pivot(f)
        if p not in B:return None
        z,v=B[p];f=O.add(f,z);w^=v
    return w
def reprmask(v):return [i-1 for i in O.indices(v)] if v is not None else None
def main():
    a=argparse.ArgumentParser();a.add_argument("--native-dir",type=Path,required=True);a.add_argument("--parent",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
    args=a.parse_args();sys.path.insert(0,str(args.native_dir.resolve()))
    from native_kmb import NativeKMB
    from inv_guard import BDD
    O.BDD=BDD;O.NativeKMB=NativeKMB
    raw=args.parent.read_bytes();assert O.sha(raw)==O.OLD
    k=NativeKMB.parse(raw);meta=O.Meta(k);assert len(k.ops)==20616 and k.header[1]==36
    assert k.ops[8985].raw&127==49 and k.ops[9051].raw&127==48
    A=k.ops[8985];Z=k.ops[9051]
    print("parent",O.sha(raw),"paid",meta.paid,flush=True)
    print("CCZ in 7711:8085",[i for i in range(7711,8085) if k.ops[i].raw&127==48],flush=True)
    for i in range(8965,9121):
        print(i,fmt(k.ops[i]),"guard",meta.guards[i],"p",meta.B.prob(meta.guards[i]),flush=True)
    samples=np.unique(np.r_[np.arange(1,1025,dtype=np.uint32),np.random.default_rng(9051).integers(1,O.N+1,8192,dtype=np.uint32)])
    def capture(xs):
        states={}
        def v(i,q,a):
            if 8985<=i<=9121: states[i]=q[:]
        O.replay(k,meta,xs,v)
        return states,(1<<len(xs))-1
    s,allb=capture(samples);one={0:allb}
    p=O.mul(s[8985][A.wires[0]],s[8985][A.wires[1]])
    g=meta.guard_poly(meta.guards[9051],allb)
    pairs=[]
    for i,j in [(0,1),(0,2),(1,2)]:
        f=O.mul(s[9051][Z.wires[i]],s[9051][Z.wires[j]])
        d=O.mul(g,O.add(p,f))
        pairs.append((Z.wires[i],Z.wires[j],not d))
    print("target pair identities under 9051 guard",pairs,flush=True)
    q30=s[8985][30]
    print("q30 at source zero",not q30,"source target zero",not s[8985][A.wires[2]],flush=True)
    rows=[]
    for t in range(8986,9052):
        q=s[t];B=basis([one]+q)
        mask=solve(B,p)
        record=dict(cut=t,zero=[i for i,v in enumerate(q) if not v],affine_rank=len(B)-1,cache_in_span=mask is not None,cache_affine=reprmask(mask),q30_changed=q[30]!=q30)
        rows.append(record);print("CUT",json.dumps(record,separators=(",",":")),flush=True)
    good=[(i,j) for i,j,ok in pairs if ok]
    # Full-domain certificate of the successful pair identities and all sample
    # linear cache relations. A sample independent rank is a lower bound.
    alive={r["cut"]:r["cache_affine"] for r in rows if r["cache_in_span"]}
    zero_alive={(r["cut"],j) for r in rows for j in r["zero"]}
    bad=[];processed=0
    for lo in range(1,O.N+1,262144):
        xs=np.arange(lo,min(lo+262144,O.N+1),dtype=np.uint32)
        st,a=capture(xs);one={0:a};p=O.mul(st[8985][A.wires[0]],st[8985][A.wires[1]])
        g=meta.guard_poly(meta.guards[9051],a)
        for i,j in list(good):
            d=O.mul(g,O.add(p,O.mul(st[9051][i],st[9051][j])))
            if d:good.remove((i,j));bad.append(["pair",i,j,lo+(next(iter(d.values()))&-next(iter(d.values()))).bit_length()-1])
        for t,mask in list(alive.items()):
            f={}
            for j in mask:f=O.add(f,one if j==-1 else st[t][j])
            if f!=p:del alive[t]
        for t,j in list(zero_alive):
            if st[t][j]:zero_alive.remove((t,j))
        processed+=len(xs);print("exact",processed,"pair",good,"affine",len(alive),flush=True)
    report=dict(parent_sha256=O.sha(raw),sample_inputs=len(samples),full_inputs=processed,source=fmt(A),target=fmt(Z),target_probability=meta.B.prob(meta.guards[9051]),valid_pairs=good,affine_cache_cuts=alive,zero_cuts=sorted(zero_alive),sample_rows=rows,failed=bad,paid_gain=None)
    args.out.mkdir(parents=True,exist_ok=True);(args.out/"audit.json").write_text(json.dumps(report,indent=2))
    print("REPORT",json.dumps({key:v for key,v in report.items() if key not in ("sample_rows","zero_cuts")}),flush=True)
if __name__=="__main__":main()
