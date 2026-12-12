"""Route a retained AND through the existing 36Q arithmetic by affine changes."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import kickmix
import numpy as np


UPSTREAM = Path(__file__).resolve().parents[1] / "invsqrt36-local-equations-20261212" / "reproduce"
sys.path.insert(0, str(UPSTREAM))
import sym


PARENT = "117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613"
FIRST = 15631
LAST = 15985
WIDTH = 36
TARGET = 1 << 23
EMPTY = frozenset()
PRODUCTS = {2: (15621, 7, 15629), 3: (15622, 9, 15627), 4: (15623, 15, 15625)}


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def parse(parent):
    assert sha256(parent.read_bytes()).hexdigest() == PARENT
    lines = str(kickmix.Circuit.from_file(str(parent))).splitlines()
    head, body = lines[:23], lines[23:]
    assert body[15620:15622] == ["CCX q6 q5 q7", "CCX q7 q10 q9"]
    assert body[15629:15631] == ["HMR q7 b1771", "CZ q6 q5 if b1771"]
    assert body[15984:15986] == ["HMR q23 b1403", "PUSH_CONDITION if b1403"]
    return head, body


def samples(count):
    rng = np.random.default_rng(56213)
    directed = np.concatenate([np.arange(max(1, (1 << i) - 12), (1 << i) + 13) for i in range(22)])
    return np.unique(np.r_[directed, rng.integers(1, sym.N + 1, size=count)])


def sampled_state(xs):
    sym.N = len(xs)
    sym.ALL = (1 << len(xs)) - 1
    sym.ONE = {EMPTY: sym.ALL}
    initial = sym.State()
    initial.q = [sym.scalar(int.from_bytes(np.packbits((xs >> j) & 1, bitorder="little"), "little"))
                 for j in range(22)] + [{} for _ in range(14)]
    return initial


def advance(state, sequence):
    """Track values with actual conditional measurement semantics and no phase accumulation."""
    for row in sequence:
        state.clock += 1
        instruction, _, condition = row.partition(" if ")
        op, *args = instruction.split()
        enabled = state.stack[-1]
        if condition:
            enabled = sym.mul(enabled, state.bits.get(condition, {}))
        if op == "PUSH_CONDITION":
            state.stack.append(enabled)
        elif op == "POP_CONDITION":
            state.stack.pop()
        elif not enabled or op in {"Z", "CZ", "CCZ", "NEG", "Z_POW"}:
            continue
        elif op == "BIT_INVERT":
            state.bits[args[0]] = sym.add(state.bits.get(args[0], {}), enabled)
        elif op == "HMR":
            q, bit = int(args[0][1:]), args[1]
            disabled = sym.add(sym.ONE, enabled)
            outcome = sym.unknown((bit, state.clock))
            state.bits[bit] = sym.add(sym.mul(enabled, outcome),
                                      sym.mul(disabled, state.bits.get(bit, {})))
            state.q[q] = sym.mul(disabled, state.q[q])
        elif op in {"X", "CX", "CCX", "SWAP", "CSWAP"}:
            wires = [int(q[1:]) for q in args]
            if op in {"SWAP", "CSWAP"}:
                a, b = wires[-2:]
                diff = sym.mul(enabled, sym.add(state.q[a], state.q[b]))
                if op == "CSWAP":
                    diff = sym.mul(diff, state.q[wires[0]])
                state.q[a] = sym.add(state.q[a], diff)
                state.q[b] = sym.add(state.q[b], diff)
            else:
                for wire in wires[:-1]:
                    enabled = sym.mul(enabled, state.q[wire])
                q = wires[-1]
                state.q[q] = sym.add(state.q[q], enabled)
        else:
            raise ValueError(row)


def dependencies(state):
    """Return affine relations, keeping separate coefficients for every coin monomial."""
    terms = sorted({m for p in state.q for m in p if m}, key=lambda x: sorted(map(str, x)))
    terms.insert(0, EMPTY)
    vectors = [sum(col.get(m, 0) << (j * sym.N) for j, m in enumerate(terms)) for col in state.q]
    basis = {sym.N - 1: (sym.ALL, 1 << WIDTH)}
    relations = []
    for i, col in enumerate(vectors):
        source = 1 << i
        while col:
            pivot = col.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = col, source
                break
            value, mask = basis[pivot]
            col ^= value
            source ^= mask
        else:
            relations.append(source)
    return relations


def parity(mask):
    return mask.bit_count() & 1


def shared_relation(relations, source, dest):
    first = second = 0
    for row in relations:
        a, b = parity(row & source), parity(row & dest)
        if a and b:
            return row
        if a:
            first = row
        if b:
            second = row
    assert first and second
    return first ^ second


def step_rules(state, row, product, allow_signs):
    """Return the action of an opcode on all constant offsets on P=1."""
    instruction, _, condition = row.partition(" if ")
    op, *args = instruction.split()
    qs = [int(q[1:]) for q in args if q.startswith("q")]
    guard = state.stack[-1]
    if condition:
        guard = sym.mul(guard, state.bits.get(condition, {}))
    active = sym.mul(guard, product)
    if not active or op in {"PUSH_CONDITION", "POP_CONDITION", "NEG", "BIT_INVERT"}:
        return (), {0: (0, None)}
    if op == "HMR":
        result = {0: (0, None)}
        if allow_signs and active == product and not condition and state.stack == [sym.ONE]:
            result[1] = (1 << qs[0], args[1])
        return qs, result
    if op == "X":
        return (), {0: (0, None)}
    if op in {"CX", "CCX"}:
        inspected, target = qs[:-1], qs[-1]
    elif op in {"Z", "CZ", "CCZ", "Z_POW"}:
        inspected, target = qs, None
    elif op in {"SWAP", "CSWAP"}:
        inspected, target = qs, tuple(qs[-2:])
    else:
        raise ValueError(row)

    def value(pins, flips):
        accumulated = active
        for j, wire in enumerate(pins):
            truth = state.q[wire]
            if flips >> j & 1:
                truth = sym.add(truth, sym.ONE)
            accumulated = sym.mul(accumulated, truth)
        return accumulated

    def effect(flips):
        if op in {"SWAP", "CSWAP"}:
            a, b = qs[-2:]
            source = sym.add(state.q[a], state.q[b])
            toggled = sym.add(source, sym.ONE) if parity(flips >> (len(qs)-2)) else source
            if op == "SWAP":
                return sym.mul(active, sym.add(source, toggled))
            control = sym.add(state.q[qs[0]], sym.ONE) if flips & 1 else state.q[qs[0]]
            return sym.mul(active, sym.add(sym.mul(state.q[qs[0]], source), sym.mul(control, toggled)))
        return sym.add(value(inspected, 0), value(inspected, flips))

    sign_gate = op in {"Z", "CZ", "CCZ"} or (op == "Z_POW" and Fraction(args[-1]) % 2 == 1)
    allowed = {0: (0, None)}
    for flips in range(1, 1 << len(inspected)):
        delta = effect(flips)
        if not delta:
            allowed[flips] = (0, None)
        elif target is not None and delta == product:
            changed = (1 << target) if isinstance(target, int) else sum(1 << t for t in target)
            allowed[flips] = (changed, None)
        elif allow_signs and sign_gate and delta == active:
            allowed[flips] = (0, condition)
    return inspected, allowed


def promised_product(state, degree):
    result = sym.ONE
    for q in [6, 5, 10][:degree]:
        result = sym.mul(result, sym.add(sym.ONE, state.q[q]))
    return sym.mul(result, state.q[26]) if degree == 4 else result


def find(parent, count, max_weight, degree, allow_signs, *, stop=LAST, frontier=False):
    _, body = parse(parent)
    state = sampled_state(samples(count))
    produced, wire, _ = PRODUCTS[degree]
    advance(state, body[:produced])
    product = state.q[wire]
    assert product and set(product) == {EMPTY}
    advance(state, body[produced:FIRST])
    assert not state.q[wire]
    masks = [sum(1 << i for i in wires) for w in range(1, max_weight + 1)
             for wires in combinations(range(WIDTH), w)]
    routes = {1 << wire: ((), ())}
    checkpoints = {}
    for pc in range(FIRST, stop + 1):
        if state.stack == [sym.ONE]:
            relations = dependencies(state)
            emitters = [(len(steps) + len(signs), mask, steps, signs)
                        for mask, (steps, signs) in routes.items()
                        if any(parity(mask & line) for line in relations)]
            if emitters:
                cost, donor, steps, signs = min(emitters)
                for mask in masks:
                    if (mask in routes and sum(map(len, routes[mask])) <= cost + 1
                            or not any(parity(mask & line) for line in relations)):
                        continue
                    relation = shared_relation(relations, donor, mask)
                    routes[mask] = (steps + ((pc, donor, mask, relation),), signs)
            if pc % 10 == 0 or pc in (15719, 15740, 15768, 15778, LAST):
                checkpoints[pc] = dict(routes=len(routes), affine_relations=len(relations))
        if pc == stop or not routes:
            break

        inspected, allowed = step_rules(state, body[pc], product, allow_signs)
        out = {}
        for mask, (steps, signs) in routes.items():
            pattern = sum(((mask >> wire) & 1) << j for j, wire in enumerate(inspected))
            if pattern not in allowed:
                continue
            changed, correction = allowed[pattern]
            new_mask = mask ^ changed
            if not new_mask:
                continue
            history = signs if correction is None else signs + ((pc, correction),)
            if new_mask not in out or sum(map(len, out[new_mask])) > len(steps) + len(history):
                out[new_mask] = steps, history
        routes = out
        advance(state, body[pc:pc+1])
    final_product_matches = pc == LAST and product == promised_product(state, degree)
    schedule, signs = routes.get(TARGET, ((), ())) if pc == LAST else ((), ())
    if frontier:
        assert pc == stop
        return state, product, routes, body
    result = dict(inputs=sym.N, max_initial_offset_weight=max_weight, last_reached=pc, degree=degree,
                  checkpoints=checkpoints, reached_target=TARGET in routes and pc == LAST,
                  live_masks_at_end=len(routes), schedule=schedule, signs=signs,
                  allows_sign_transport=allow_signs, final_product_matches=final_product_matches)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--samples", type=int, default=4096)
    parser.add_argument("--weight", type=int, choices=(1, 2, 3), default=2)
    parser.add_argument("--degree", type=int, choices=PRODUCTS, default=2)
    parser.add_argument("--signs", action="store_true")
    args = parser.parse_args()
    result = find(args.parent, args.samples, args.weight, args.degree, args.signs)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "checkpoints"}))


if __name__ == "__main__":
    main()
