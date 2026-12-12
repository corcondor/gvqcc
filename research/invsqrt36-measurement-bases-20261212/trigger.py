"""Check whether the shared H product can be skipped on a known classical branch."""

import argparse
from itertools import product
import json
from pathlib import Path
import sys

from probe import Gate, fn_product, inputs, parse, solve, tape, walk
from temporal import admit


UPSTREAM = Path(__file__).resolve().parents[1] / "invsqrt36-shared-factor-20261212"
sys.path.insert(0, str(UPSTREAM))
from inv_guard import audit, NativeKMB


FIRST_H, SECOND_H, ERASE_SIGN = 15768, 15822, 15868
STOP = 16065


def support(diagram, root):
    visited, variables = set(), set()
    pending = [root]
    while pending:
        p = pending.pop()
        if p < 2 or p in visited:
            continue
        visited.add(p)
        v, a, b = diagram.nodes[p]
        variables.add(v)
        pending += [a, b]
    return sorted(variables)


def guard_info(parent, gates):
    circuit = NativeKMB.read(parent)
    diagram, guards, _, _, _ = audit(circuit)
    paths = [i for i, gate in enumerate(gates) if gate.op == "HMR" and guards[i]]
    assert len(paths) == diagram.nvars
    a, b = guards[FIRST_H], guards[SECOND_H]
    assert not diagram.AND(a, b)
    union = diagram.OR(a, b)
    axes = [paths[i] for i in support(diagram, union)]
    assert all(gates[p].bit is not None for p in axes)
    return axes, {
        "source_axes": [{"pc": i, "bit": gates[i].bit} for i in axes],
        "generation_probability": diagram.prob(union),
        "first_probability": diagram.prob(a),
        "second_probability": diagram.prob(b),
    }


def evaluate(gates, panel, overrides, start, checkpoint):
    pi_sign = 0
    used = []
    full = (1 << len(panel))-1
    end = None
    for i, g, q, _, _, active in walk(gates, panel, overrides, start=start, stop=STOP+1, checkpoint=checkpoint):
        if i == STOP:
            end = q
            break
        if not active:
            continue
        if i in (FIRST_H, SECOND_H) and g.op != "NOP":
            used.append(i)
        if g.op in ("NEG", "Z", "CZ", "CCZ") or (g.op == "HMR" and overrides.get(g.bit, False)):
            pi_sign ^= fn_product(q, g.wires, full)
        assert g.op != "Z_POW"
    assert end is not None
    return end, pi_sign, used


def repair_span(gates, panel, assigned, target):
    full = (1 << len(panel))-1
    basis, labels = {}, []
    changed = None
    for pc, gate, q, _, _, active in walk(gates, panel, assigned):
        if pc == SECOND_H+1:
            admit(basis, labels, pc, q, full)
        if changed:
            admit(basis, labels, pc, q, full, changed)
        changed = None
        if pc >= SECOND_H+1 and active and gate.op in ("CCX", "CSWAP"):
            changed = set(gate.wires[-2:] if gate.op == "CSWAP" else gate.wires[-1:])
    return dict(rank=len(basis), in_span=solve(basis, target) is not None)


def check(parent, count, try_span=False):
    _, body = tape(parent)
    gates = list(map(parse, body))
    axes, info = guard_info(parent, gates)
    start = min(axes)
    checkpoint = None
    panel = inputs(count)
    for i, _, q, bits, stack, _ in walk(gates, panel, {}, stop=start+1):
        if i == start:
            checkpoint = q.copy(), bits.copy(), stack.copy()
    assert checkpoint is not None and checkpoint[2] == [True]
    suppressed = gates.copy()
    for i in (FIRST_H, SECOND_H, ERASE_SIGN):
        suppressed[i] = Gate("NOP", (), None, None)
    rows = []
    for mask in product((False, True), repeat=len(axes)):
        initial = dict(zip((gates[i].bit for i in axes), mask, strict=True))
        for saved_cleanup_bit in (False, True):
            assigned = {**initial, 2137: saved_cleanup_bit}
            old, old_pi, paid = evaluate(gates, panel, assigned, start, checkpoint)
            new, new_pi, _ = evaluate(suppressed, panel, assigned, start, checkpoint)
            changed = 0
            for a, b in zip(old, new, strict=True):
                changed |= a ^ b
            rows.append(dict(coin_values=mask, hmr_2137=saved_cleanup_bit, h_gates=paid,
                             data_mismatches=changed.bit_count(), sign_mismatches=(old_pi^new_pi).bit_count()))
            if try_span and not changed and paid == [SECOND_H] and not saved_cleanup_bit:
                rows[-1]["all_future_free"] = repair_span(suppressed, panel, assigned, old_pi ^ new_pi)
    return dict(**info, tested_inputs=len(panel), end_cut=STOP, rows=rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--samples", type=int, default=6144)
    cli.add_argument("--span", action="store_true")
    args = cli.parse_args()
    result = check(args.parent, args.samples, args.span)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
