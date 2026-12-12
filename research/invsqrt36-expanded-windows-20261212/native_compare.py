"""Check paired Native KickMix phases and restoration on 768 input/seed lanes."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import kickmix
import numpy as np

from build_csa import FLEX, FLEX_SHA, sym
from verify_submission_invsqrt import (
    ProblemSpecInvSqrt, from_bits, half_turns_to_units, to_bits, validate_registers,
)


def inputs():
    return np.r_[
        np.arange(1, 129, dtype=np.uint64),
        np.repeat(np.uint64(716), 32),
        np.array([255,256,257,16383,16384,16385,262143,262144,262145,1048575,1048576,sym.N],
                 dtype=np.uint64),
        np.random.default_rng(9335).integers(129,sym.N+1,size=596,dtype=np.uint64),
    ]


def replay(path, sample, seed):
    spec = ProblemSpecInvSqrt.for_n_p(10,shots_per_x=1)
    circuit = kickmix.Circuit.from_file(str(path))
    q,scratch = validate_registers(circuit,spec)
    sim = kickmix.Simulator(batch_size=len(sample),debug_print=False,counting_operations=True,seed=seed)
    sim.clear_for_shot()
    sim.write_across_shots(q,to_bits(sample,spec.width))
    sim.do(circuit)
    assert np.array_equal(from_bits(sim.read_across_shots(q)),sample)
    assert not sim.read_across_shots(scratch).any()
    phases = np.array([half_turns_to_units(sim.read_shot_phase(i)) for i in range(len(sample))],
                      dtype=np.uint64)
    return phases,sim.operation_statistics().num_toffoli_like


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--candidate",required=True,type=Path)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    parent=FLEX/"flex36.kmb"
    assert sha256(parent.read_bytes()).hexdigest()==FLEX_SHA
    sample=inputs()
    seed=44825
    original,orig_cost=replay(parent,sample,seed)
    actual,new_cost=replay(args.candidate,sample,seed)
    assert np.array_equal(original,actual)
    report={"samples":len(sample),"seed":seed,"same_restored_words":True,"zero_dirty_scratch":True,
            "phase_mismatch":0,"parent_shot_paid_sum":orig_cost,"candidate_shot_paid_sum":new_cost,
            "candidate_sha256":sha256(args.candidate.read_bytes()).hexdigest()}
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
