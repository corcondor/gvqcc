"""Check public verifier chunk coverage and replay the trial KMBs in Native KickMix."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from common import PARENT, ROOT, write_json
from native_compare import inputs, replay


def archive(directory, candidate):
    stock=ROOT/"invsqrt36-conditional-arithmetic-20261212"/"verify_submission_invsqrt.py"
    validator=sha256(stock.read_bytes()).hexdigest()
    digest=sha256(candidate.read_bytes()).hexdigest()
    by_salt={}
    starters=[]
    for salt in ("","notebook"):
        name=salt or "default"
        chunks=(directory/f"{name}-chunks.jsonl").read_text(encoding="utf-8").splitlines()
        metadata=json.loads(chunks[0])
        assert metadata==dict(circuit=digest,verifier=validator,max_x=3133452,shots=64,batch=5376,salt=salt)
        count=0
        observations=[]
        for row in chunks[1:]:
            (lo,hi,seed),data=json.loads(row)
            assert lo==count and hi>lo and seed>0
            if lo==0:
                starters.append(seed)
            count=hi
            observations.append(data)
        assert len(observations)==583 and count==200540928
        report=json.loads((directory/f"{name}64.json").read_text(encoding="utf-8"))
        assert report["circuit_sha256"]==digest and report["status"]=="PASS"
        assert report["verified_shots"]==count and report["num_qubits"]==36
        assert report["reaction_depth"]==1377 and report["num_ops"]==20167
        assert report["toffoli_count"]==sum(x[2] for x in observations)/count
        assert report["t_count"]==sum(x[3] for x in observations)/count
        assert report["rotation_count"]==sum(x[4] for x in observations)/count==33
        worst=max(r[1] for r in observations)
        assert [report["worst_error_over_tolerance"],-report["worst_x"]]==worst
        assert min(r[0] for r in observations)==58803291
        assert report["score"]==36*report["toffoli_equivalent"]
        by_salt[name]={"chunks":len(observations),"shots":count,"score":report["score"],
                       "paid":report["toffoli_count"]}
    assert len(set(starters))==2
    return {"candidate_sha256":digest,"verifier_sha256":validator,"receipts":by_salt}


def native():
    xs=inputs()
    seed=44825
    original,paid=replay(PARENT,xs,seed)
    stats={}
    for p in (Path("csa_selector36.kmb"),Path("middle_phase36.kmb"),Path("early1403.kmb")):
        phases,count=replay(p,xs,seed)
        mismatch=int(np.count_nonzero(phases!=original))
        assert mismatch==0
        stats[p.name]={"phase_mismatch":mismatch,"same_restored_input":True,"scratch_dirty":0,
                       "executed_paid_on_768":count}
    return {"inputs_with_repeats":len(xs),"seed":seed,"parent_paid":paid,"variants":stats}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--directory",required=True,type=Path)
    args=cli.parse_args()
    checked=archive(args.directory,Path("csa_selector36.kmb"))
    write_json(args.directory/"official_audit.json",checked)
    write_json(args.directory/"native.json",native())
    print(checked,flush=True)


if __name__=="__main__":
    main()
