"""Test the phase debt of the changed predecessor against its later free signs."""

import argparse
import json
from pathlib import Path

from circuit import mismatch, parents, parse, replay, run, sample, solve, unpack
from phase_debt import edits, replacement
from probe import separating_rows
from temporal import signs_basis


def audit(source, coin, count):
    _, parent, _, _ = parents()
    rewrite = edits(parent, source)
    start, stop = source["ports"][0], source["end"]
    patch = replacement(parent,start,stop,rewrite)
    changed = parent[:start] + patch + parent[stop:]
    new_stop = start + len(patch)
    old_tape = list(map(parse,parent))
    new_tape = list(map(parse,changed))

    panel = sample(count)
    full = (1 << len(panel)) - 1
    coins = {coin: True}
    prefix = replay(old_tape,panel,{start},coins)[start]
    old = run(old_tape,start,stop,prefix,full,coins)
    new = run(new_tape,start,new_stop,prefix,full,coins)
    assert not mismatch(old,new)
    relevant = {v.condition for v in new_tape[new_stop:] if v.condition is not None}
    for key in relevant:
        assert old.bits.get(key,False) == new.bits.get(key,False)
    target = old.phase ^ new.phase
    measured = [i for i,g in enumerate(new_tape) if g.op == "HMR" and g.bit == coin]
    assert len(measured) == 1, (coin, measured)
    first = max(start,measured[0]+1)
    basis, labels, _, _, _ = signs_basis(new_tape,panel,first,None,coin)
    fit = solve(basis,target)
    witness = separating_rows(basis,target) if fit is None else None
    return dict(coin=coin, inputs=len(panel), first_free_cut=first,
                last_free_cut=len(changed)-1, target_nonzero=target.bit_count(),
                free_rank=len(basis), augmented_rank=len(basis)+(fit is None),
                correction_columns=None if fit is None else [labels[j] for j in unpack(fit)],
                separating_inputs=[] if witness is None else [int(panel[i]) for i in unpack(witness)])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cegis", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--coin", required=True, type=int)
    cli.add_argument("--samples", type=int, default=12288)
    args = cli.parse_args()
    r = audit(json.loads(args.cegis.read_text()),args.coin,args.samples)
    args.report.write_bytes((json.dumps(r,indent=2) + "\n").encode("utf-8"))
    print(json.dumps({**r,"correction_columns":len(r["correction_columns"] or []),
                      "separating_inputs":len(r["separating_inputs"])}))


if __name__ == "__main__":
    main()
