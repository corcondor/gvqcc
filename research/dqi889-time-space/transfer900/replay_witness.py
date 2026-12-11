"""Replay exactly the first restoration failure for each official salt."""
from argparse import ArgumentParser
from hashlib import file_digest, sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from zipfile import ZipFile
import json
import sys

import kickmix as km
import numpy as np

from audit_transfer import PARENT
from rebuild_published import HISTORICAL


def load_module(path):
    spec=spec_from_file_location("official_dqi",path)
    module=module_from_spec(spec)
    sys.modules[spec.name]=module
    spec.loader.exec_module(module)
    return module


def bits(words):
    w=np.asarray(words,dtype=np.uint16)
    return (((w[...,None] >> np.arange(12)) & 1)
            .reshape(len(w),-1).T.astype(bool))


def mask_lanes(xs):
    return list(map(int,np.flatnonzero(xs)))


def batch(c,official,spec,field,weights,q,b,anc,row):
    sample,coin=int(row["sample_seed"]),int(row["measurement_seed"])
    syndrome,mask,expected=official.sample_shots(spec,field,np.random.default_rng(sample),256,weights)
    s,m=bits(syndrome),bits(mask)
    sim=km.Simulator(256,seed=coin,debug_print=False,counting_operations=True)
    sim.use_same_registers_as(c)
    sim.write_across_shots(q,s)
    sim.write_across_shots(b,m)
    sim.do(c)
    sy=np.any(sim.read_across_shots(q)!=s,axis=0)
    work=np.any(sim.read_across_shots(anc),axis=0)
    public=np.any(sim.read_across_shots(b)!=m,axis=0)
    ph=sim.read_phase_flipped_across_shots()!=expected
    op=sim.operation_statistics()
    result={key:mask_lanes(which) for key,which in
            {"syndrome":sy,"ancilla":work,"mask":public,"raw_phase":ph,
             "official_phase":ph&~(sy|work),"value":sy|work}.items()}
    digest=sha256(syndrome.tobytes()+mask.tobytes()).hexdigest()
    counts={k:op[k] for k in ("CCX","CCZ","CSWAP")}
    assert op.num_toffoli_like==sum(counts.values())
    return {**result,"paid":sum(counts.values()),"counts":counts,"input_sha256":digest}


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("tape",type=Path)
    cli.add_argument("verifier",type=Path)
    cli.add_argument("receipt_zip",type=Path)
    cli.add_argument("output",type=Path)
    a=cli.parse_args()
    module=load_module(a.verifier)
    with a.tape.open("rb") as f:
        sha=file_digest(f,"sha256").hexdigest()
    assert sha in (PARENT,HISTORICAL)
    c=km.Circuit.from_file(a.tape,format="kmb")
    spec=module.ProblemSpecDQI.benchmark_instance()
    syn,mask,scratch=module.validate_registers(c,spec)
    q,b,anc=map(km.array,(syn,mask,scratch))
    field=module.FieldTables(km.GF2Field(spec.degree))
    weights=module.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    results=[]
    with ZipFile(a.receipt_zip) as z:
        for tag,salt in (("default",""),("notebook","notebook-verification")):
            lines=z.read(f"db322b23/{tag}.jsonl").splitlines()
            failing=next(row for row in map(json.loads,lines) if row["value"])
            derived=module._initial_seed(HISTORICAL,salt)
            states=np.random.SeedSequence(derived,pool_size=8).generate_state(8*400,dtype=np.uint64).reshape(-1,2,4)
            batchid=failing["start"]//256
            seeds=tuple(int.from_bytes(state.tobytes(),"little") for state in states[batchid])
            assert seeds==tuple(map(int,(failing["sample_seed"],failing["measurement_seed"])))
            actual=batch(c,module,spec,field,weights,q,b,anc,failing)
            if sha==HISTORICAL:
                assert len(actual["value"])==failing["value"]
                assert len(actual["official_phase"])==failing["phase"]
                assert actual["counts"]==failing["counts"]
            else:
                assert not any(actual[key] for key in ("value","mask","raw_phase"))
            row={"salt":salt,"start":failing["start"],**actual,"input_seed":str(seeds[0]),
                 "measurement_seed":str(seeds[1]),"archived":failing}
            results.append(row)
            print(tag,row["start"],actual["value"],actual["paid"],flush=True)
    a.output.write_text(json.dumps({"sha256":sha,"qubits":c.num_qubits,
                                   "verifier_sha":sha256(a.verifier.read_bytes()).hexdigest(),
                                   "rows":results},indent=2)+"\n")


if __name__=="__main__":
    main()
