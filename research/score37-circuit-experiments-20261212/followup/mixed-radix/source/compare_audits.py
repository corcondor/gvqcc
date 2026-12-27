"""Audit complete KMBs and price their serialized gates at the measured margin."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import sys

import kickmix as km


def price(path):
    tool=Path(__file__).with_name("audit34.py")
    result=subprocess.run([sys.executable,str(tool),str(path)],capture_output=True,text=True)
    if result.returncode:
        path.with_suffix(".audit.failure.txt").write_text(result.stderr,encoding="utf-8")
        print(json.dumps(dict(name=path.stem,error=result.stderr.splitlines()[-1])),flush=True)
        return
    report=json.loads(result.stdout)
    c=km.Circuit.from_file(str(path),format="kmb")
    g=c.operation_statistics()
    # audit34 verifies every angle and paid operation is unconditional,
    # and checks all measurement-phase corrections as Boolean identities.
    rotations=g.num_z_pow(min_clifford_hierarchy_level=4)
    eps=math.pi*report["min_margin_turns"]/rotations
    cost=c.num_qubits*(g.num_toffoli_like+(g.num_t_like+rotations*(0.56*math.log2(1/eps)+5.3))/4)
    report.update(num_qubits=c.num_qubits,toffoli_count=g.num_toffoli_like,t_count=g.num_t_like,
                  rotation_count=rotations,rotation_eps=eps,cost_from_independent_audit=cost)
    path.with_suffix(".audit.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(dict(name=path.stem,cost=cost,paid=g.num_toffoli_like,rotation_count=rotations,
                          margin=report["min_margin_turns"])),flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("circuits",type=Path,nargs="+")
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(price,args.circuits))


if __name__=="__main__":
    main()
