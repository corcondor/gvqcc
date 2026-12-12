"""Check whether a neighboring live affine combination supplies a one-AND saving."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import kickmix

from check_equations import CARE, columns
from nonlinear_bridge import eliminate, span, vectors
from route import advance, sampled_state, samples, sym


START_SHA = "8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407"
ENTRY = 23874 - 23
EXIT = 23945 - 23


def trial(parent, count):
    assert sha256(parent.read_bytes()).hexdigest() == START_SHA
    tape = str(kickmix.Circuit.from_file(str(parent))).splitlines()[23:]
    panel = samples(count)
    state = sampled_state(panel)
    advance(state, tape[:ENTRY])
    r, y = state.q[6], state.q[7]
    ry = sym.mul(r, y)
    V, F, R, S = columns()
    c, d = V[5:7]
    assert F == ((V[0] & V[1]) ^ ((R ^ S) & (V[0] ^ c ^ d ^ R ^ CARE)))

    rows = []
    for tick in range(ENTRY, EXIT):
        if state.stack == [sym.ONE]:
            one, target, *wires = vectors([sym.ONE, ry, *state.q])
            if not rows or (target, wires) != previous:
                basis = span([one, *wires])
                failed = bool(eliminate(basis, target))
                rows.append(dict(cut=tick, rank=len(basis), rank_with_ry=len(basis) + failed,
                                 direct_wires=[i for i, wire in enumerate(wires) if wire == target]))
                previous = (target, wires)
        advance(state, tape[tick:tick+1])
    return dict(parent_sha256=START_SHA, samples=sym.N, first_cut=ENTRY, last_cut=EXIT-1,
                cuts=rows, matches=[r["cut"] for r in rows if r["rank"] == r["rank_with_ry"]])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--samples", type=int, default=8192)
    args = cli.parse_args()
    result = trial(args.parent, args.samples)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({**result, "cuts": len(result["cuts"])}))


if __name__ == "__main__":
    main()
