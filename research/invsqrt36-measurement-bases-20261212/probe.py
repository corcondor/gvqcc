"""Exact bit-parallel value traces for the pinned rank36 circuit."""

import argparse
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import kickmix
import numpy as np


PARENT = "777e33487aec0e91d9a4c5e4bc1aeddebe2a255f9c38ffbc0118fab89ae9ddd3"
DOMAIN = 3_133_452
U_MEASURE, V_MEASURE, D_MEASURE = 15763, 15751, 15788
U_CCZ, D_CCZ = 15784, 15911
FOCUS_COINS = (1384, 1385, 1778, 1388)


@dataclass(frozen=True)
class Gate:
    op: str
    wires: tuple[int, ...]
    bit: int | None
    condition: int | None


def parse(row):
    instruction, _, guard = row.partition(" if ")
    op, *tokens = instruction.split()
    wires = tuple(int(token[1:]) for token in tokens if token.startswith("q"))
    bits = [int(token[1:]) for token in tokens if token.startswith("b")]
    return Gate(op, wires, bits[0] if bits else None, int(guard[1:]) if guard else None)


def tape(parent):
    assert sha256(parent.read_bytes()).hexdigest() == PARENT
    lines = str(kickmix.Circuit.from_file(str(parent))).splitlines()
    header, body = lines[:23], lines[23:]
    assert body[V_MEASURE] == "HMR q7 b1385"
    assert body[U_MEASURE] == "HMR q30 b1778"
    assert body[U_CCZ] == "CCZ q19 q14 q7"
    assert body[D_MEASURE] == "HMR q14 b1388"
    assert body[D_CCZ] == "CCZ q19 q4 q30 if b1388"
    return header, body


def inputs(count):
    random = np.random.default_rng(35711)
    return np.unique(np.r_[np.arange(1, 4097), random.integers(1, DOMAIN + 1, size=count)])


def which(active, bits, guard):
    return bool(active and (guard is None or bits.get(guard, False)))


def walk(gates, xs, coins, start=0, stop=None, checkpoint=None):
    """Yield active guards and live values just before each gate."""
    full = (1 << len(xs)) - 1
    if checkpoint is None:
        wires = [int.from_bytes(np.packbits((xs >> i) & 1, bitorder="little"), "little")
                 for i in range(22)] + [0] * 14
        bits, scopes = {}, [True]
    else:
        source_q, source_b, source_scope = checkpoint
        wires, bits, scopes = source_q.copy(), source_b.copy(), source_scope.copy()
    stop = len(gates) if stop is None else stop
    for pc in range(start, stop):
        gate = gates[pc]
        op, w = gate.op, gate.wires
        active = which(scopes[-1], bits, gate.condition)
        yield pc, gate, wires, bits, scopes, active
        if op == "PUSH_CONDITION":
            scopes.append(active)
        elif op == "POP_CONDITION":
            scopes.pop()
        elif not active or op == "NOP":
            continue
        elif op == "HMR":
            wires[w[0]] = 0
            bits[gate.bit] = bool(coins.get(gate.bit, False))
        elif op == "BIT_INVERT":
            bits[gate.bit] = not bits.get(gate.bit, False)
        elif op in {"BIT_STORE0", "BIT_STORE1"}:
            bits[gate.bit] = op == "BIT_STORE1"
        elif op in ("X", "CX", "CCX"):
            wires[w[-1]] ^= fn_product(wires, w[:-1], full)
        elif op in ("SWAP", "CSWAP"):
            a, b = w[-2:]
            delta = wires[a] ^ wires[b]
            if op == "CSWAP":
                delta &= wires[w[0]]
            wires[a] ^= delta
            wires[b] ^= delta
        else:
            assert op in {"Z", "CZ", "CCZ", "NEG", "Z_POW"}, gate


def fn_product(wires, operands, full):
    result = full
    for i in operands:
        result &= wires[i]
    return result


def add(basis, column, recipe=0):
    while column:
        pivot = column.bit_length()
        if pivot not in basis:
            basis[pivot] = column, recipe
            return True
        v, c = basis[pivot]
        column ^= v
        recipe ^= c
    return False


def solve(basis, column):
    result = 0
    while column:
        row = basis.get(column.bit_length())
        if row is None:
            return None
        value, recipe = row
        column ^= value
        result ^= recipe
    return result


def separating_rows(basis, target):
    """Return a mask of input rows whose parity kills the span and detects target."""
    residual = target
    while residual:
        pivot = residual.bit_length()
        if pivot not in basis:
            break
        residual ^= basis[pivot][0]
    if not residual:
        return None
    witness = 1 << (pivot - 1)
    for index, (value, _) in sorted(basis.items()):
        if (value & witness).bit_count() & 1:
            witness ^= 1 << (index - 1)
    assert (witness & target).bit_count() & 1
    assert all(not ((witness & value).bit_count() & 1) for value, _ in basis.values())
    return witness


def columns(wires, full, limits=None):
    if limits is None:
        yield (), full
    nz = [(i, q) for i, q in enumerate(wires) if q]
    for i, q in nz:
        if limits is None or i in limits:
            yield (i,), q
    for (i, x), (j, y) in combinations(nz, 2):
        if limits is None or i in limits or j in limits:
            yield (i, j), x & y


def unpack(code):
    while code:
        low = code & -code
        yield low.bit_length() - 1
        code ^= low


def instantaneous(parent, count, extended):
    _, body = tape(parent)
    gates = list(map(parse, body))
    panel = inputs(count)
    full = (1 << len(panel)) - 1
    cut_pcs = {U_CCZ, D_CCZ}
    if extended:
        cut_pcs |= {i for i, g in enumerate(gates) if g.op == "CCZ"}
    trials = []
    states = Counter()
    for values in product((0, 1), repeat=len(FOCUS_COINS)):
        outcome = dict(zip(FOCUS_COINS, values, strict=True))
        for pc, gate, q, _, _, active in walk(gates, panel, outcome, stop=max(cut_pcs)+1):
            if pc not in cut_pcs or not active:
                continue
            states[pc] += 1
            target = fn_product(q, gate.wires, full)
            basis = {}
            guide = []
            for term, value in columns(q, full):
                if add(basis, value, 1 << len(guide)):
                    guide.append(term)
            recipe = solve(basis, target)
            trials.append(dict(pc=pc, outcomes=values, rank=len(basis),
                               literal_weight=target.bit_count(),
                               recipe=None if recipe is None else [guide[i] for i in unpack(recipe)]))
    return dict(inputs=len(panel), focus_coins=FOCUS_COINS, enabled_histories=dict(states), trials=trials)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--samples", type=int, default=6144)
    cli.add_argument("--extended", action="store_true")
    args = cli.parse_args()
    result = instantaneous(args.parent, args.samples, args.extended)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(dict(inputs=result["inputs"], enabled_histories=result["enabled_histories"],
                          fits=[p for p in result["trials"] if p["recipe"] is not None])))


if __name__ == "__main__":
    main()
