"""Independent all-input Native count, including failures, for the selector KMB."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import kickmix as km
import numpy as np

from selector_domain import BATCH,NUM_INPUTS,execute,start_sim


def inspect(judge,circuit,first,stop):
    spec=judge.ProblemSpecInvSqrt.for_n_p(10)
    sim=start_sim(judge,circuit,spec)
    bad_positive=bad_negative=0
    worst=0.0
    worst_x=None
    for row in range(first,stop,BATCH):
        xs=np.arange(row+1,row+1+BATCH,dtype=np.uint64)
        evaluated=execute(judge,sim,circuit,spec.width,xs)
        target,tolerance=judge.reference_values(spec,xs)
        observed=np.fromiter((judge.half_turns_to_units(evaluated.read_shot_phase(i))
                              for i in range(BATCH)),dtype=np.uint64,count=BATCH)
        difference=(observed-target).view(np.int64)
        allowed=tolerance.astype(np.int64)
        bad_positive+=int(np.count_nonzero(difference>allowed))
        bad_negative+=int(np.count_nonzero(difference<-allowed))
        ratio=np.abs(difference)/tolerance
        k=int(np.argmax(ratio))
        if ratio[k]>worst:
            worst=float(ratio[k])
            worst_x=int(xs[k])
    return dict(inputs=stop-first,positive_failures=bad_positive,negative_failures=bad_negative,
                restored=stop-first,zero_scratch=stop-first,max_error_ratio=worst,worst_x=worst_x)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("circuit",type=Path)
    p.add_argument("verifier",type=Path)
    p.add_argument("report",type=Path)
    p.add_argument("--segment",nargs=2,type=int)
    args=p.parse_args()
    if args.segment:
        sys.path.insert(0,str(args.verifier.parent))
        import verify_submission_invsqrt as judge
        circuit=km.Circuit.from_file(str(args.circuit),format="kmb")
        print(json.dumps(inspect(judge,circuit,*args.segment)))
        return

    batches=[]
    chunk=16*BATCH
    for first in range(0,NUM_INPUTS,chunk):
        stop=min(NUM_INPUTS,first+chunk)
        found=subprocess.run([sys.executable,__file__,str(args.circuit),str(args.verifier),str(args.report),
                              "--segment",str(first),str(stop)],capture_output=True,text=True,check=True)
        row=json.loads(found.stdout)
        batches.append(row)
        print(json.dumps(dict(through_x=stop,**row)),flush=True)
    total={k:sum(r[k] for r in batches) for k in ("inputs","restored","zero_scratch","positive_failures","negative_failures")}
    worst=max(batches,key=lambda r:r["max_error_ratio"])
    total.update(circuit_sha256=sha256(args.circuit.read_bytes()).hexdigest(),
                 max_error_ratio=worst["max_error_ratio"],worst_x=worst["worst_x"],batches=batches)
    args.report.write_text(json.dumps(total,indent=2)+"\n")


if __name__=="__main__":
    main()
