"""Audit when the 37Q #180 donor needs all of its affine data coordinates."""

import argparse
from collections import Counter
import json
from pathlib import Path
import random

from circuit import State, add, parse, sample, tape

DONOR_SHA = "2fef265d072fcb1b3b3f136d3bcf2b4b038baf3b5e4ea8b6de484f9747cb97ec"


def rank(q, full):
    space = {}
    add(space, full)
    for x in q:
        add(space, x)
    return len(space)-1


def audit(gates, xs, coins):
    full = (1 << len(xs))-1
    state = State.initial(xs)
    state.q.append(0)
    last = rank(state.q, full)
    high_start = None
    windows = []
    branches = Counter()
    for i, gate in enumerate(gates):
        state.step(gate, full, coins, track_phase=False)
        if gate.op in {"CCX", "CSWAP", "HMR"}:
            last = rank(state.q, full)
            branches[last] += 1
        if last == 37 and high_start is None:
            high_start = i + 1
        elif last != 37 and high_start is not None:
            witnesses = (high_start, i+1)
            windows.append(witnesses)
            high_start = None
    assert last == 22 and high_start is None
    return {"ranks_after_width_changing_gates": branches, "full_rank_intervals": windows}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("kmb", type=Path)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--inputs", type=int, default=8192)
    args = cli.parse_args()
    _, rows = tape(args.kmb, DONOR_SHA)
    gates = [parse(r) for r in rows]
    coins = sorted({g.bit for g in gates if g.op == "HMR"})
    rng = random.Random(37)
    xs = sample(args.inputs, seed=180)
    result = {
        "sha256": DONOR_SHA,
        "sample_inputs": len(xs),
        "physical_q36_operands": sum(36 in g.wires for g in gates),
        "quiet_history": audit(gates, xs, {}),
        "random_history": audit(gates, xs, {b: bool(rng.getrandbits(1)) for b in coins}),
    }
    args.receipt.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    print({k:len(v["full_rank_intervals"]) for k,v in result.items() if isinstance(v,dict)}, flush=True)


if __name__ == "__main__":
    main()
