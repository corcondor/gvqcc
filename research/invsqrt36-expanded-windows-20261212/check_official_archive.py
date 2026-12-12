"""Independently check the archived public verifier chunk aggregation."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path


def verify(path, digest, verifier, salt, shots_total):
    name = salt or "default"
    rows = (path / f"{name}-chunks.jsonl").read_text(encoding="utf-8").splitlines()
    metadata = json.loads(rows[0])
    assert metadata == dict(circuit=digest,verifier=verifier,max_x=3133452,shots=64,batch=5376,salt=salt)
    received = 0
    checkpoints = []
    for line in rows[1:]:
        task,result = json.loads(line)
        start,stop,seed = task
        assert start==received and stop>start and seed>0
        received=stop
        checkpoints.append(result)
    assert received==shots_total and len(checkpoints)==583
    summary = json.loads((path/f"{name}64.json").read_text(encoding="utf-8"))
    assert summary["status"]=="PASS"
    assert summary["verified_shots"]==received and summary["circuit_sha256"]==digest
    assert summary["num_qubits"]==36 and summary["rotation_count"]==33.0 and summary["reaction_depth"]==1375
    assert summary["num_ops"]==19948
    paid = sum(r[2] for r in checkpoints)/received
    ts = sum(r[3] for r in checkpoints)/received
    rotations = sum(r[4] for r in checkpoints)/received
    worst=max(r[1] for r in checkpoints)
    min_margin=min(r[0] for r in checkpoints)
    assert min_margin==58803291
    assert summary["toffoli_count"]==paid
    assert summary["t_count"]==ts and summary["rotation_count"]==rotations
    assert (summary["worst_error_over_tolerance"],summary["worst_x"])==(worst[0],-worst[1])
    assert summary["rotation_eps"]==math.pi*min_margin/2**64/rotations
    assert math.isclose(summary["score"],36*summary["toffoli_equivalent"],rel_tol=1e-15)
    print(name,summary["score"],paid,received,len(checkpoints))
    return rows


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("log_dir",type=Path)
    cli.add_argument("candidate",type=Path)
    cli.add_argument("verifier",type=Path)
    args=cli.parse_args()
    digest=sha256(args.candidate.read_bytes()).hexdigest()
    verifier=sha256(args.verifier.read_bytes()).hexdigest()
    lines=[verify(args.log_dir,digest,verifier,s,3133452*64) for s in ("","notebook")]
    assert json.loads(lines[0][1])[0][2]!=json.loads(lines[1][1])[0][2]


if __name__=="__main__":
    main()
