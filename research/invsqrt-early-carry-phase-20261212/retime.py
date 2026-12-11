#!/usr/bin/env python3
"""Commute the two smallest rotations back to first availability of their bits.
The X/Z_POW/X triples are replaced only across gates that never write the wire.
Independent full-range checks include random measurement outcomes."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import kickmix as km
from trace_kmb import replay,rotations,N

PIN="f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
def writes(line,q):
    op,*p=line.split(" if ",1)[0].split()
    if op in ("X","CX","CCX"):return p[-1]==q
    if op in ("HMR","R"):return p[0]==q
    if op in ("SWAP","CSWAP"):return q in p[-2:]
    if op in {"Z","Z_POW","CZ","CCZ","NEG","PUSH_CONDITION","POP_CONDITION",
             "BIT_INVERT","APPEND_TO_REGISTER","REGISTER"}:return False
    raise RuntimeError(f"unverified opcode: {op}")
def generate(src,out):
    digest=hashlib.sha256(src.read_bytes()).hexdigest()
    if digest!=PIN:raise ValueError("wrong parent SHA")
    c=km.Circuit.from_file(str(src)); lines=str(c).splitlines()
    # Relative wire controls must not change in the intervening gates. The
    # sandwich is diagonal as a block; intermediate X is never observable.
    reloc={};delete=set();proof=[]
    for _,i,q in rotations(lines)[:2]:
        q=f"q{q}";start=i-1
        assert lines[start]==lines[i+1]==f"X {q}" and " if " not in lines[i]
        last=max(k for k in range(start) if writes(lines[k],q))
        mid=lines[last+1:start]
        # All unconditional sites, including where a guarded block is crossed.
        for k in (last+1,start):
            z=lines[:k]
            assert sum(a.startswith("PUSH_CONDITION") for a in z)==sum(a=="POP_CONDITION" for a in z)
        assert not any(writes(l,q) for l in mid)
        reloc[last+1]=lines[start:i+2];delete.update(range(start,i+2))
        proof.append(dict(wire=q,old_rotation_line=i,new_block_before_line=last+1,
                     moved_over=len(mid),last_update=lines[last]))
    out.mkdir(parents=True,exist_ok=True);dst=out/"early_equivalent.kmb"
    src_lines=[x for i,l in enumerate(lines) for x in reloc.get(i,[])+([l] if i not in delete else [])]
    q=km.Circuit("\n".join(src_lines)+"\n");q.to_file(dst,format="kmb")
    d=km.Circuit.from_file(str(dst)); new=str(d).splitlines()
    assert len(d)==len(c) and d.num_qubits==c.num_qubits and len(rotations(new))==33
    result=dict(parent=digest,kmb_sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),
                width=d.num_qubits,ops=len(d),fine=33,proof=proof,inputs_per_seed=N,checks={})
    for seed in (17,31):
        old,_,_,a=replay(c,lines,N,seed,[],set())
        phase,_,_,b=replay(d,new,N,seed,[],set())
        assert a==b and a["input_restored"] and a["ancilla_clean"]
        err=int((old!=phase).sum());assert err==0
        result["checks"][str(seed)]={**a,"phase_difference_count":err}
    (out/"retime_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("parent",type=Path)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args();generate(a.parent,a.out)

