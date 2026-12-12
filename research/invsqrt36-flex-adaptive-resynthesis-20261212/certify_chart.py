"""Reproduce flex36 and prove a new preparation chart on every input and coin."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

import kickmix
import numpy as np

from placement import FLEX,build_prefix,lt
from core import data
from expected import count as gate_counts
from solved import complete


def compare():
    sys.path.insert(0,str(FLEX/"fixdata"))
    import check_layout as proof
    t,s,u,_=proof.load()
    return proof,t,s,u


def verify_parent(t,s,u,proof,plans):
    ops,m=complete(plans[293])
    ops+=lt.finish(m)
    assert ops==(FLEX/"winning.ops").read_text().splitlines()
    trial=s.fork()
    trial.apply(ops,True)
    assert trial.q==u.q and trial.sign==u.sign and trial.rot==u.rot and trial.stack==u.stack
    assert len(trial.hmr)==len(set(trial.hmr))
    changed={k for k in trial.bits.keys()|u.bits.keys() if trial.bits.get(k)!=u.bits.get(k)}
    assert changed.isdisjoint(" ".join(t[lt.HI:]).split())
    file=FLEX/"flex36.kmb"
    assert str(kickmix.Circuit.from_file(str(file))).splitlines()[23:]==t[:lt.LO]+ops+t[lt.HI:]
    stats=gate_counts(str(file))
    assert stats["sha256"]=="d47103f4fd86466759482723143242fc347696cb55ed0bc8663edf47d8bc84c8"
    assert stats["qubits"]==36 and stats["mean_rot"]==33 and stats["mean_paid"]==1426.3125
    report={}
    for salt in ("default","notebook"):
        r=json.loads((FLEX/f"{salt}64.json").read_text())
        assert r["status"]=="PASS" and r["circuit_sha256"]==stats["sha256"]
        assert r["verified_shots"]==200540928
        report[salt]={k:r[k] for k in ("status","score","verified_shots")}
    return dict(symbolic_inputs=proof.sym.N,symbolic_hmr_labels=len(trial.hmr),verified_all_coins=True,
                window=[lt.LO,lt.HI],local_commands=len(ops),baseline=stats,published_receipts=report)


def verify_chart(t,s,proof,plan,mask):
    used=max(int(c)for r in t for c in re.findall(r"\bb(\d+)\b",r))
    ops,wires,columns=build_prefix(plan,mask,used+1)
    trial=s.fork()
    trial.apply(ops,edited=True)
    assert not trial.sign and not trial.rot and len(trial.hmr)==len(set(trial.hmr))==1
    assert trial.stack==s.stack
    assert set(wires[1:])==set(lt.PHYS) and len(wires)==21
    lut=np.full(2048,-1,dtype=np.int16)
    lut[[a for _,a,_ in data]]=np.arange(768,dtype=np.int16)
    ix=lut[proof.project(s)]
    assert (ix>=0).all()
    for wire,col in zip(wires[1:],columns[1:],strict=True):
        vector=np.unpackbits(np.frombuffer(col.to_bytes(96,"little"),dtype=np.uint8),bitorder="little")
        full=int.from_bytes(np.packbits(vector[ix],bitorder="little"),"little")
        assert trial.q[wire]==proof.sym.scalar(full)
    assert all(trial.q[i]==s.q[i] for i in range(36) if i not in lt.PHYS)
    actual=sum(row.startswith("CCX ") for row in ops)
    assert actual==11 and all(not row.startswith(("CCZ ","CSWAP ","Z_POW ")) for row in ops)
    return ops,{"prepare_only":True,"local_width":20,"symbolic_inputs":proof.sym.N,
                "all_live_and_spectator_wires_checked":True,"symbolic_measurements":1,
                "local_paid":actual,"instructions":len(ops)}


def write(path,data):
    path.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8",newline="\n")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--case",type=int,default=25)
    cli.add_argument("--mask",type=int,default=128)
    cli.add_argument("--out-ops",type=Path,required=True)
    cli.add_argument("--baseline",type=Path,required=True)
    cli.add_argument("--receipt",type=Path,required=True)
    args=cli.parse_args()
    plans=json.loads((FLEX/"paths.json").read_text())
    proof,t,s,u=compare()
    write(args.baseline,verify_parent(t,s,u,proof,plans))
    ops,receipt=verify_chart(t,s,proof,plans[args.case],args.mask)
    args.out_ops.write_text("\n".join(ops)+"\n",encoding="utf-8",newline="\n")
    receipt.update(case=args.case,mask=args.mask,sha256=sha256(args.out_ops.read_bytes()).hexdigest())
    write(args.receipt,receipt)
    print(receipt,flush=True)


if __name__=="__main__":
    main()
