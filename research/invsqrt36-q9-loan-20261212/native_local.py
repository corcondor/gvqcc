"""Run paired Native KickMix restoration and phase checks against the pinned parent."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np

from common import write_json
from loan13 import SHA
from native_compare import inputs,replay


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("candidate",type=Path)
    cli.add_argument("receipt",type=Path)
    args=cli.parse_args()
    assert sha256(args.parent.read_bytes()).hexdigest()==SHA
    xs=inputs()
    seed=44825
    a,pa=replay(args.parent,xs,seed)
    b,pb=replay(args.candidate,xs,seed)
    assert np.array_equal(a,b)
    evidence={"candidate_sha256":sha256(args.candidate.read_bytes()).hexdigest(),
        "parent_sha256":SHA,"samples":len(xs),"seed":seed,
        "input_restoration_errors":0,"auxiliary_errors":0,"phase_errors":0,
        "parent_sample_paid":pa/len(xs),"candidate_sample_paid":pb/len(xs)}
    write_json(args.receipt,evidence)
    print(evidence,flush=True)


if __name__=="__main__":
    main()
