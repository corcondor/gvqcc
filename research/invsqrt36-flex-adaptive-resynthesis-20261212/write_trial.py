"""Serialize and certify the complete research candidate in the pinned parent."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import kickmix

from placement import FLEX,lt
from certify_chart import compare
from expected import count
from inv_guard import audit,NativeKMB


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("ops",type=Path)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--receipt",type=Path,required=True)
    args=cli.parse_args()
    base=FLEX/"flex36.kmb"
    assert sha256(base.read_bytes()).hexdigest()=="d47103f4fd86466759482723143242fc347696cb55ed0bc8663edf47d8bc84c8"
    proof,t,s,u=compare()
    raw=str(kickmix.Circuit.from_file(str(base))).splitlines()
    old=raw[23:]
    replacement=args.ops.read_text(encoding="utf-8").splitlines()
    start=lt.LO
    stop=start+425
    assert old[:start]==t[:start] and old[stop:]==t[lt.HI:]
    st=s.fork()
    st.apply(replacement,edited=True)
    assert st.q==u.q and st.sign==u.sign and st.rot==u.rot and st.stack==u.stack
    assert len(st.hmr)==len(set(st.hmr))
    changed={key for key in st.bits.keys()|u.bits.keys() if st.bits.get(key)!=u.bits.get(key)}
    assert not changed.intersection(" ".join(old[stop:]).split())
    rows=old[:start]+replacement+old[stop:]
    assert [r for r in rows if r.startswith("Z_POW ")]==[r for r in old if r.startswith("Z_POW ")]
    kickmix.Circuit("\n".join(raw[:23]+rows)+"\n").to_file(str(args.out),format="kmb")
    assert str(kickmix.Circuit.from_file(str(args.out))).splitlines()==raw[:23]+rows
    result=count(str(args.out))
    assert result["qubits"]==36 and result["mean_rot"]==33 and result["mean_T"]==5.5
    bdd,guards,*_=audit(NativeKMB.read(str(args.out)))
    local={op:sum(bdd.prob(guards[i]) for i in range(start,start+len(replacement))
                  if rows[i].split()[0]==op) for op in ("CCX","CCZ","CSWAP")}
    assert result["mean_paid"]==1426.3125-13+sum(local.values())
    data=dict(parent_window=[start,stop],candidate_instructions=len(replacement),counts=result,
              local=local,local_paid=sum(local.values()),baseline_paid=1426.3125,
              expected_cost=59887.018456151345+36*(result["mean_paid"]-1426.3125),
              full_inputs=proof.sym.N,all_measurement_histories=True,
              op_list_sha256=sha256(args.ops.read_bytes()).hexdigest(),
              meets_target=sum(local.values())<=12.75)
    args.receipt.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(data,flush=True)


if __name__=="__main__":
    main()
