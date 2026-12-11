"""Run the independently computed fixture rows with Native KickMix 1.0.0."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import csv
import json
import struct

import kickmix as km
import numpy as np


def lanes(buf, start, width):
    return np.unpackbits(buf[:,start:start+(width+7)//8], axis=1, bitorder="little")[:,:width].T.copy()


def execute(tape, fixture, csv_path, seed):
    raw = fixture.read_bytes()
    shots, nq, nb, split = struct.unpack_from("<IIII",raw)
    qw, bw = (nq+7)//8, (nb+7)//8
    frame = np.frombuffer(raw,dtype=np.uint8,offset=16).reshape(shots, 2*qw+bw+1)
    initial, want, mask = lanes(frame,0,nq), lanes(frame,qw,nq), lanes(frame,2*qw,nb)
    circuit = km.Circuit.from_file(tape,format="kmb")
    assert (circuit.num_qubits,circuit.num_bits)==(nq,nb)
    q = km.array([km.q(i) for i in range(nq)])
    b = km.array([km.b(i) for i in range(nb)]) if nb else None
    errors = np.zeros(4,dtype=np.int64)
    counts = []
    with csv_path.open("w",newline="",encoding="ascii") as file:
        writer = csv.writer(file,lineterminator="\n")
        writer.writerow(("shot","data","workspace","phase","mask","paid"))
        for start in range(0,shots,64):
            sl = slice(start,min(start+64,shots))
            size=sl.stop-sl.start
            sim=km.Simulator(batch_size=size, seed=seed+start, counting_operations=True)
            sim.use_same_registers_as(circuit)
            sim.write_across_shots(q,initial[:,sl].astype(bool))
            if nb:
                sim.write_across_shots(b,mask[:,sl].astype(bool))
            sim.do(circuit)
            mismatch=sim.read_across_shots(q) != want[:,sl]
            value_bad=np.any(mismatch[:split],axis=0)
            work_bad=np.any(mismatch[split:],axis=0)
            phase_bad=sim.read_phase_flipped_across_shots() != frame[sl,-1]
            mask_bad=np.any(sim.read_across_shots(b)!=mask[:,sl],axis=0) if nb else np.zeros(size,bool)
            for i, bad in enumerate(zip(value_bad,work_bad,phase_bad,mask_bad)):
                paid=sim.operation_statistics(shot_index=i).num_toffoli_like
                writer.writerow((start+i,*map(int,bad),paid))
                counts.append(paid)
                errors+=bad
    return {"shots": shots,
            "errors": dict(zip(("data","workspace","phase","mask"),map(int,errors))),
            "min_paid": min(counts),"max_paid": max(counts),"mean_paid": sum(counts)/len(counts),
            "sha256": sha256(tape.read_bytes()).hexdigest()}


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("tapes",type=Path)
    cli.add_argument("fixtures",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("--seed",type=int,default=37)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((args.tapes/"build.json").read_text(encoding="ascii"))
    receipt={"kickmix":version("kickmix"),"seed":args.seed,"tapes":{}}
    for k,record in manifest["tapes"].items():
        result=execute(args.tapes/(k+".kmb"),args.fixtures/(k+".bin"),args.out/(k+".csv"),args.seed)
        print(k,result,flush=True)
        receipt["tapes"][k]=result
        assert result["sha256"] == record["sha256"]
        assert result["min_paid"] == result["max_paid"] == record["paid"]
    (args.out/"native.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
    if any(any(x["errors"].values()) for x in receipt["tapes"].values()):
        raise SystemExit(1)


if __name__=="__main__":
    main()
