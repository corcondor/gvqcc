"""Look for a later zero-paid realization of the b1403 sign on the same 36Q tape."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, islice
import json
from pathlib import Path

import kickmix
import numpy as np

from check_equations import add, solve
from route import EMPTY, advance, indices, parse, sampled_state, samples, sym


DOMAIN = 3_133_452
SIGN = 15984
AFTER_REPAIR = 16002


def advance_to_block(state, body):
    advance(state, body[:SIGN])
    lost = state.q[23]
    assert set(lost) == {EMPTY}
    assert not state.q[7]
    advance(state, body[SIGN:SIGN+1])
    return lost[EMPTY]


def dictionary(parent, chosen):
    _, body = parse(parent)
    state = sampled_state(chosen)
    target = advance_to_block(state, body)
    widths = {}
    basis = {}
    labels = []
    checkpoints = set(range(16255, 17255, 16)) | set(range(17255, len(body), 80))
    for pc in range(AFTER_REPAIR, len(body)):
        if pc in checkpoints and state.stack == [sym.ONE]:
            wires = [(i, q[EMPTY]) for i, q in enumerate(state.q) if set(q) == {EMPTY}]
            features = [(sym.ALL, ()), *((value, (i,)) for i, value in wires)]
            features.extend((a & b, (i, j)) for (i, a), (j, b) in combinations(wires, 2))
            for value, args in features:
                if add(basis, value, 1 << len(labels)) is None:
                    labels.append((pc, args))
            widths[pc] = len(basis)
            if (solution := solve(basis, target)) is not None:
                return widths, [labels[j] for j in indices(solution)]
        advance(state, body[pc:pc+1])
    return widths, None


def verify_and_build(parent, terms, output):
    header, body = parse(parent)
    sym.N = DOMAIN
    sym.ALL = (1 << DOMAIN) - 1
    sym.ONE = {EMPTY: sym.ALL}
    state = sym.State()
    target = advance_to_block(state, body)
    by_cut = defaultdict(list)
    for pc, args in terms:
        by_cut[pc].append(args)
    delta = target
    for pc in range(AFTER_REPAIR, max(by_cut) + 1):
        if pc in by_cut:
            assert state.stack == [sym.ONE]
            for args in by_cut[pc]:
                value = sym.ALL
                for wire in args:
                    if any(symbols for symbols in state.q[wire]):
                        return dict(exact=False, coin_dependent_wire=wire, bad_cut=pc)
                    value &= state.q[wire].get(EMPTY, 0)
                delta ^= value
        advance(state, body[pc:pc+1])
    if delta:
        return dict(exact=False, failures=delta.bit_count(),
                    counterexamples=[i+1 for i in islice(indices(delta), 16)])
    tape = header + body[:SIGN+1]
    for pc in range(AFTER_REPAIR, len(body)):
        for args in by_cut[pc]:
            op = ("NEG", "Z", "CZ")[len(args)]
            tape.append(" ".join((op, *(f"q{i}" for i in args), "if", "b1403")))
        tape.append(body[pc])
    result = kickmix.Circuit("\n".join(tape) + "\n")
    assert result.num_qubits == 36
    result.to_file(str(output), format="kmb")
    return dict(exact=True, mismatches=0, inputs=DOMAIN, sha256=sha256(output.read_bytes()).hexdigest(),
                operations=len(result), correction_terms=len(terms))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--samples", type=int, default=8192)
    args = cli.parse_args()
    chosen = samples(args.samples)
    trials = []
    for _ in range(3):
        widths, terms = dictionary(args.parent, chosen)
        attempt = dict(samples=len(chosen), rank_at_last_cut=max(widths.values(), default=0),
                       checked_cuts=len(widths), ranks_by_cut=widths, fitted=terms is not None)
        trials.append(attempt)
        if terms is None:
            break
        outcome = verify_and_build(args.parent, terms, args.output)
        attempt["exact_check"] = outcome
        if outcome["exact"]:
            attempt["terms"] = terms
            break
        if not outcome.get("counterexamples"):
            break
        chosen = np.unique(np.r_[chosen, outcome["counterexamples"]])
    args.report.write_text(json.dumps(trials, indent=2) + "\n", encoding="utf-8")
    print(json.dumps([{k: v for k, v in trial.items() if k not in ("ranks_by_cut", "terms")}
                      for trial in trials]))


if __name__ == "__main__":
    main()
