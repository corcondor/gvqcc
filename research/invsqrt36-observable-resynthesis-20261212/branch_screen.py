"""Recheck paid gates on classical subbranches where reusable signals differ."""

import argparse
from collections import Counter, deque
import json
from pathlib import Path
import random

from affine_screen import PARENT, PARENT_SHA, exact, fit, replacement
from circuit import PAID, State, parse, sample, tape


def emit(gate, row, bit, required, expression):
    original, sep, outer = row.partition(" if ")
    shell = [f"PUSH_CONDITION if {outer}"] if sep else []
    free = replacement(gate, expression, original) if expression is not None else [original]
    selection = [f"PUSH_CONDITION if {bit}", *free, "POP_CONDITION"]
    inversion = f"BIT_INVERT {bit}"
    fallback = f"{original} if {bit}"
    if required:
        selection += [inversion, fallback, inversion]
    else:
        selection = [fallback, inversion, *selection, inversion]
    return shell + selection + (["POP_CONDITION"] if sep else [])


def probe(rows, xs, history_count, horizon):
    gates = [parse(row) for row in rows]
    names = sorted({g.bit for g in gates if g.op == "HMR"})
    rng = random.Random(881762)
    states = [State.initial(xs) for _ in range(history_count)]
    coins = [{name: bool(rng.getrandbits(1)) for name in names} for _ in states]
    full = (1 << len(xs))-1
    recent = deque(maxlen=horizon)
    counters = Counter()
    proposals = {}
    for pc, gate in enumerate(gates):
        if gate.op in PAID:
            active = [s for s in states if s.active(gate)]
            if len(active) >= 5 and any(s.q != active[0].q for s in active[1:]):
                counters["varying_data_gates"] += 1
                tried = set()
                found = []
                for bit in dict.fromkeys(reversed(recent)):
                    pattern = tuple(j for j, t in enumerate(active) if t.bits.get(bit, False))
                    other = tuple(j for j in range(len(active)) if j not in pattern)
                    if min(len(pattern),len(other)) < 2 or pattern in tried:
                        continue
                    tried.update([pattern, other])
                    for required, group in ((True, pattern), (False, other)):
                        unique = set(tuple(active[j].q) for j in group)
                        widths = len(xs)*len(unique)
                        q = [sum(row[i] << (j*len(xs)) for j,row in enumerate(unique))
                             for i in range(36)]
                        counters["subbranch_fits"] += 1
                        formula = fit(gate, q, (1 << widths)-1)
                        if formula is not None:
                            found.append((len(group), len(formula), bit, required, formula))
                if found:
                    best = min(found, key=lambda x: (-x[0], x[1], x[2]))
                    proposals[pc] = emit(gate,rows[pc],best[2],best[3],best[4])
        if gate.op == "HMR":
            recent.append(gate.bit)
        elif gate.condition:
            recent.append(gate.condition)
        for state, m in zip(states,coins,strict=True):
            state.step(gate,full,m,track_phase=False)
    return proposals, counters


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--inputs", type=int, default=2304)
    cli.add_argument("--histories", type=int, default=28)
    cli.add_argument("--horizon", type=int, default=26)
    args = cli.parse_args()
    _, rows = tape(PARENT,PARENT_SHA)
    xs = sample(args.inputs, seed=198537)
    proposals, counters = probe(rows,xs,args.histories,args.horizon)
    print("Candidates:", len(proposals), counters, flush=True)
    accepted, rejected = exact(rows,proposals)
    result = {"sample_inputs":len(xs), "histories":args.histories, "statistics":counters,
              "accepted": {i: {"old":rows[i],"new":code} for i,code in accepted.items()},
              "rejected": {i: {"parent":rows[i],"witness":witness} for i,witness in rejected.items()}}
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8", newline="\n")
    print("All-input, all-measurement passes:", list(accepted), flush=True)


if __name__ == "__main__":
    main()
