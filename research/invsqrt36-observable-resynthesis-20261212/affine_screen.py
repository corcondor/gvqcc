"""Screen reached states for exact, reversible affine rewrites of paid gates."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import random
import re
import sys

HERE = Path(__file__).resolve().parent
SIBLING = HERE.parent / "invsqrt36-suffix-carry-20261212"
sys.path.insert(0, str(SIBLING))
from circuit import PAID, PATH_DIR, State, add, parse, sample, solve, tape

PARENT = SIBLING / "joined_merged36.kmb"
PARENT_SHA = "64a11e7c7a6a66aae1269f7c672072a0f3c2e1b596d9c76fbbfb90a9c90e7533"


def random_states(rows, gates, n, histories):
    xs = sample(n, seed=36027)
    full = (1 << len(xs)) - 1
    names = sorted({gate.bit for gate in gates if gate.op == "HMR"})
    rng = random.Random(13998)
    coins = [{}] + [dict.fromkeys(names, True)]
    coins += [{key: bool(rng.getrandbits(1)) for key in names} for _ in range(histories - 2)]
    states = [State.initial(xs) for _ in coins]
    for pc, (row, gate) in enumerate(zip(rows, gates, strict=True)):
        if gate.op in PAID:
            enabled = [state for state in states if state.active(gate)]
            if enabled:
                concat = [0] * 36
                for j, state in enumerate(enabled):
                    for i, value in enumerate(state.q):
                        concat[i] |= value << (len(xs) * j)
                yield pc, row, gate, concat, (1 << (len(xs) * len(enabled))) - 1
        for state, coin in zip(states, coins, strict=True):
            state.step(gate, full, coin, track_phase=False)


def fit(gate, q, full):
    w = gate.wires
    basis = {}
    names = []

    def insert(name, column):
        add(basis, column, 1 << len(names))
        names.append(name)

    insert((), full)
    if gate.op == "CCX":
        desired = q[w[0]] & q[w[1]]
        for i in range(36):
            if i != w[-1]:
                insert((i,), q[i])
    elif gate.op == "CSWAP":
        a, b = w[-2:]
        difference = q[a] ^ q[b]
        desired = q[w[0]] & difference
        for i in range(36):
            if i not in (a, b):
                insert((i,), q[i])
        insert((a, b), difference)
    else:
        desired = q[w[0]] & q[w[1]] & q[w[2]]
        for i in range(36):
            insert((i,), q[i])
        for i, j in combinations(range(36), 2):
            insert((i, j), q[i] & q[j])

    mask = solve(basis, desired)
    if mask is None:
        return None
    return [name for i, name in enumerate(names) if mask >> i & 1]


def replacement(gate, formula, original):
    _, sep, condition = original.partition(" if ")
    suffix = sep + condition
    if gate.op == "CCX":
        target = gate.wires[-1]
        return [f"CX q{line[0]} q{target}{suffix}" if line else f"X q{target}{suffix}"
                for line in formula]
    if gate.op == "CSWAP":
        a, b = gate.wires[-2:]
        # Store the preserved XOR in b, update a, then unpack b.
        code = [f"CX q{a} q{b}{suffix}"]
        for line in formula:
            if len(line) == 2:
                code.append(f"CX q{b} q{a}{suffix}")
            elif line:
                code.append(f"CX q{line[0]} q{a}{suffix}")
            else:
                code.append(f"X q{a}{suffix}")
        code.append(f"CX q{a} q{b}{suffix}")
        return code if formula else []
    phases = ["NEG", "Z", "CZ"]
    return [phases[len(line)] + "".join(f" q{i}" for i in line) + suffix for line in formula]


def measured_replacement(gate, before, full, label, original):
    """Reset a redundant output coordinate and reconstruct it for free."""
    a, b, target = gate.wires
    live = list(before)
    live[target] ^= live[a] & live[b]
    basis = {}
    add(basis, full, 1)
    for i in range(36):
        if i != target:
            add(basis, live[i], 1 << (i+1))
    code = solve(basis, live[target])
    if code is None:
        return None
    _, sep, condition = original.partition(" if ")
    result = [f"HMR q{target} {label}", f"CZ q{a} q{b} if {label}"]
    if code & 1:
        result += [f"X q{target}", f"NEG if {label}"]
    for i in range(36):
        if code >> (i+1) & 1:
            result += [f"CX q{i} q{target}", f"Z q{i} if {label}"]
    return [f"PUSH_CONDITION if {condition}"] + result + ["POP_CONDITION"] if sep else result


def enclosing_blocks(rows):
    start = None
    depth = 0
    for i, row in enumerate(rows):
        op = row.split()[0]
        if op == "PUSH_CONDITION":
            if depth == 0:
                start = i
            depth += 1
        elif op == "POP_CONDITION":
            depth -= 1
            if depth == 0:
                yield start, i + 1
        elif depth == 0:
            yield i, i + 1
    assert depth == 0


def exact(rows, proposals):
    sys.path.insert(0, str(PATH_DIR))
    from sym import State as SymbolicState, add as sym_add

    old = SymbolicState()
    accepted = {}
    rejected = {}
    at = 0
    for start, end in enclosing_blocks(rows):
        edits = [i for i in range(start, end) if i in proposals]
        if not edits:
            continue
        old.apply(rows[at:start])
        reference = old.fork()
        reference.apply(rows[start:end], edited=True)
        for i in edits:
            trial = old.fork()
            trial.apply(rows[start:i] + proposals[i] + rows[i + 1:end], edited=True)
            mismatches = [sym_add(x, y) for x, y in zip(reference.q, trial.q, strict=True)]
            mismatches.append(sym_add(reference.sign, trial.sign))
            assert all(trial.bits.get(key) == value for key, value in reference.bits.items())
            assert trial.stack == reference.stack and trial.rot == reference.rot
            extras = set(trial.bits) - set(reference.bits)
            assert extras.isdisjoint(" ".join(rows[end:]).split())
            assert len(trial.hmr) == len(set(trial.hmr))
            assert [m for m in trial.hmr if m not in extras] == reference.hmr
            mismatch = next((entry for entry in mismatches if entry), None)
            if mismatch is None:
                accepted[i] = proposals[i]
            else:
                term = min(mismatch, key=len)
                support = mismatch[term]
                rejected[i] = {
                    "x": (support & -support).bit_length(),
                    "nonzero_coin_names": sorted(map(str, term)),
                    "observable": next(j for j, v in enumerate(mismatches) if v),
                }
        old.apply(rows[start:end])
        at = end
    return accepted, rejected


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=int, default=4096)
    cli.add_argument("--histories", type=int, default=20)
    cli.add_argument("--measure", action="store_true", help="screen equivalent measurement uncomputations")
    cli.add_argument("--receipt", type=Path, required=True)
    args = cli.parse_args()
    _, rows = tape(PARENT, PARENT_SHA)
    gates = [parse(row) for row in rows]
    new_bit = 1 + max(int(b) for row in rows for b in re.findall(r"\bb(\d+)\b", row))
    counts = Counter(gate.op for gate in gates if gate.op in PAID)
    reached = Counter()
    proposals = {}
    for pc, row, gate, q, full in random_states(rows, gates, args.inputs, args.histories):
        reached[gate.op] += 1
        if args.measure and gate.op == "CCX":
            rewrite = measured_replacement(gate, q, full, f"b{new_bit+pc}", row)
            if rewrite is not None:
                proposals[pc] = rewrite
        elif not args.measure:
            recipe = fit(gate, q, full)
            if recipe is not None:
                proposals[pc] = replacement(gate, recipe, row)
    print("Paid gates, reached gates, sample passes:", counts, reached, len(proposals), flush=True)
    accepted, rejected = exact(rows, proposals)
    result = {
        "parent_sha256": PARENT_SHA,
        "input_sample": args.inputs,
        "measurement_histories": args.histories,
        "static_gate_counts": counts,
        "sample_reached": reached,
        "sample_candidates": len(proposals),
        "accepted": {i: {"old": rows[i], "new": formula} for i, formula in accepted.items()},
        "rejected": rejected,
    }
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("Exact passes:", {i: rows[i] for i in accepted}, flush=True)


if __name__ == "__main__":
    main()
