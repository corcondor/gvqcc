"""Joint affine and one-product certificate for q24/q31 on the pinned early36 tape."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

import kickmix
import numpy as np
import sym


SHA = "49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2"
START, STOP = 9829, 13231
TARGETS = (24, 31)
EMPTY = frozenset()
DATA_GATES = {"X", "CX", "CCX", "CSWAP", "SWAP", "HMR"}


def tape(path):
    assert sha256(path.read_bytes()).hexdigest() == SHA
    return str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]


def select_panel(size=8192):
    rng = np.random.default_rng(2431)
    return np.r_[np.arange(1, 2049, dtype=np.uint32),
                 np.sort(rng.choice(np.arange(2049, sym.N + 1, dtype=np.uint32),
                                    size - 2048, replace=False))]


def init(sample):
    if sample is None:
        return sym.State()
    s = object.__new__(sym.State)
    s.q = [sym.scalar(int.from_bytes(np.packbits(sample >> i & 1, bitorder="little"), "little"))
           for i in range(22)] + [{} for _ in range(14)]
    s.bits, s.stack, s.sign, s.rot, s.hmr, s.clock = {}, [sym.ONE], {}, [], [], 0
    return s


def cuts(rows, begin, end):
    depth = 0
    yield begin
    for i in range(begin, end):
        op = rows[i].split()[0]
        depth += (op == "PUSH_CONDITION") - (op == "POP_CONDITION")
        if not depth and (op in DATA_GATES or op == "POP_CONDITION" or i + 1 == end):
            yield i + 1
    assert depth == 0


def add(basis, value, word=0):
    while value:
        k = value.bit_length() - 1
        if k not in basis:
            basis[k] = (value, word)
            return True
        p, combo = basis[k]
        value ^= p
        word ^= combo
    return False


def canonical_reduce(basis, value):
    tail = 0
    while value:
        i = value.bit_length() - 1
        if i in basis:
            value ^= basis[i][0]
        else:
            mark = 1 << i
            value ^= mark
            tail |= mark
    return tail


def make_basis(values):
    B = {}
    for j, v in enumerate(values):
        add(B, v, 1 << j)
    return B


def solve(basis, value):
    word = 0
    while value:
        pivot = value.bit_length() - 1
        if pivot not in basis:
            return None
        p, key = basis[pivot]
        value ^= p
        word ^= key
    return word


def discrete_witness(space, target, xs):
    residual = canonical_reduce(space, target)
    if not residual:
        return []
    picked = 1 << (residual.bit_length() - 1)
    for k, (row, _) in sorted(space.items()):
        if (row & picked).bit_count() & 1:
            picked |= 1 << k
    assert (target & picked).bit_count() & 1
    assert all(not (row & picked).bit_count() & 1 for row, _ in space.values())
    return [int(x) for i, x in enumerate(xs) if picked >> i & 1]


def values(state):
    return [p.get(EMPTY, 0) for p in state.q]


def assert_sampling(scope):
    assert all(len(v) <= 1 and v.keys() <= {EMPTY} for v in scope.q)


def joint_degrees(cols, excluded, xs, max_degree=3):
    retained = [q for q in range(36) if q not in excluded and cols[q]]
    affine = [sym.ALL, *(cols[q] for q in retained)]
    target = [cols[TARGETS[0]], cols[TARGETS[1]], cols[TARGETS[0]] ^ cols[TARGETS[1]]]
    B = {}
    degrees = []
    for order in range(1, max_degree + 1):
        if order == 1:
            for f in affine:
                add(B, f)
        else:
            for wires in combinations(retained, order):
                f = sym.ALL
                for q in wires:
                    f &= cols[q]
                add(B, f)
        degrees.append({"degree": order, "rank": len(B),
                        "targets_outside": [bool(canonical_reduce(B, f)) for f in target],
                        "separating_xors": [discrete_witness(B, f, xs) for f in target]})
    return degrees


def scan(rows, panel):
    old = (sym.N, sym.ALL, sym.ONE)
    sym.N = len(panel)
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {EMPTY: sym.ALL}
    try:
        s = init(panel)
        s.apply(rows[:START])
        wanted = [s.q[q] for q in TARGETS]
        assert_sampling(s)
        targets = [v.get(EMPTY, 0) for v in wanted]
        entry = joint_degrees(values(s), TARGETS, panel)
        inventory = {}
        rank_histogram = {}
        last = START
        before = {}
        nonconstant = 0
        for at in cuts(rows, START, STOP):
            s.apply(rows[last:at])
            last = at
            assert [s.q[q] for q in TARGETS] == wanted
            c = values(s)
            if any(p.keys() - {EMPTY} for p in s.q):
                nonconstant += 1
            B = make_basis([sym.ALL, *(v for q, v in enumerate(c) if q not in TARGETS)])
            r = [canonical_reduce(B, f) for f in targets]
            rank = 0 if not any(r) else 1 if not all(r) or r[0] == r[1] else 2
            rank_histogram[rank] = rank_histogram.get(rank, 0) + 1
            if at < STOP:
                op, *args = rows[at].split()
                if op in {"CCX", "CSWAP"} and len(args) == 3:
                    a, b, t = [int(q[1:]) for q in args]
                    if not (set((a, b, t)) & set(TARGETS)) and all(
                            s.q[q].keys() <= {EMPTY} for q in (a, b, t)):
                        f = c[a] & (c[b] if op == "CCX" else c[b] ^ c[t])
                        inventory.setdefault(f, (at, op, (a, b, t)))
            if at in (START, STOP) or rank < 2:
                before[at] = {"dimension": len(B), "quotient_rank": rank}
        assert last == STOP
        exit_degrees = joint_degrees(values(s), TARGETS, panel)
        exit_basis = make_basis([sym.ALL, *(v for q, v in enumerate(values(s)) if q not in TARGETS)])
        r24, r31 = [canonical_reduce(exit_basis, f) for f in targets]
        options = {r24: "q24", r31: "q31", r24 ^ r31: "q24^q31"}
        carried = []
        for f, (at, op, qs) in inventory.items():
            r = canonical_reduce(exit_basis, f)
            if r != 0 and r in options:
                carried.append({"gate": at, "opcode": op, "wires": qs, "gives_direction": options[r]})
        return {"sample_size": len(panel), "rank_histogram": rank_histogram,
                "coin_dependent_cuts": nonconstant, "specified_cuts": before,
                "entry_degree_tests": entry, "exit_degree_tests": exit_degrees,
                "distinct_existing_arithmetic_products": len(inventory),
                "products_decreasing_joint_rank": carried}
    finally:
        sym.N, sym.ALL, sym.ONE = old


def collision_report(state):
    assert_sampling(state)
    n = sym.N
    codes = np.zeros(n, dtype=np.uint64)
    for j, f in enumerate(values(state)):
        if f:
            packed = np.frombuffer(f.to_bytes((n + 7) // 8, "little"), dtype=np.uint8)
            codes |= np.unpackbits(packed, bitorder="little")[:n].astype(np.uint64) << j
    reports = []
    for removed in ((24, 31), (24,), (31,)):
        keep = ((1 << 36) - 1) ^ sum(1 << q for q in removed)
        reduced = codes & np.uint64(keep)
        order = np.argsort(reduced, kind="stable")
        adjacent = (reduced[order[:-1]] == reduced[order[1:]]) & (codes[order[:-1]] != codes[order[1:]])
        witness = np.flatnonzero(adjacent)
        reports.append({"removed": removed, "adjacent_conflicts": len(witness),
                        "examples": [[int(order[k]) + 1, int(order[k + 1]) + 1] for k in witness[:4]]})
    return reports


def exact_affine(state):
    assert_sampling(state)
    columns = values(state)
    B = make_basis([sym.ALL, *(f for q, f in enumerate(columns) if q not in TARGETS)])
    rank = len(B)
    for q in TARGETS:
        add(B, columns[q])
    return {"live_rank": rank, "rank_with_both_outputs": len(B)}


def full(rows):
    s = sym.State()
    s.apply(rows[:START])
    entry = collision_report(s)
    affine_entry = exact_affine(s)
    old = [s.q[q] for q in TARGETS]
    s.apply(rows[START:STOP])
    exit = collision_report(s)
    affine_exit = exact_affine(s)
    assert [s.q[q] for q in TARGETS] == old
    s.apply(rows[STOP:14001])
    delayed = collision_report(s)
    return {"all_inputs": sym.N, "entry": entry, "exit": exit, "delayed_14001": delayed,
            "affine_entry": affine_entry, "affine_exit": affine_exit}


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("circuit", type=Path)
    ap.add_argument("report", type=Path)
    args = ap.parse_args()
    ops = tape(args.circuit)
    assert all(not {"q24", "q31"}.intersection(line.split()) for line in ops[START:STOP])
    panel = select_panel()
    r = scan(ops, panel)
    print({k: v for k, v in r.items() if k not in ("entry_degree_tests", "exit_degree_tests")}, flush=True)
    print("exit degree tests", [[d["degree"], d["rank"], d["targets_outside"],
                                 [len(x) for x in d["separating_xors"]]]
                                for d in r["exit_degree_tests"]], flush=True)
    exact = full(ops)
    print(exact, flush=True)
    args.report.write_text(json.dumps({"parent_sha256": SHA, "entry_cut": START, "exit_cut": STOP,
                                      "algebra": r, "collision_check": exact}, indent=2) + "\n",
                           encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
