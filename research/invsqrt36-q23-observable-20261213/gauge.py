"""Check the carry-aware nonlinear q33 encoding and five longadder windows."""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import re
import sys

import numpy as np

START = 16415
END = 17270
PROBES = (16415, 17093, 17270, 17389, 17429, 17535, 17912)
EMPTY = frozenset()
ENCODE = (
    "CX q2 q5", "CX q31 q5", "CCX q5 q10 q33",
    "CX q31 q5", "CX q2 q5", "HMR q10 b6100",
)


def append_basis(basis, word):
    while word:
        pivot = word.bit_length()
        if pivot not in basis:
            basis[pivot] = word
            return True
        word ^= basis[pivot]
    return False


def outside(basis, word):
    while word:
        pivot = word.bit_length()
        if pivot not in basis:
            return True
        word ^= basis[pivot]
    return False


def inputs(state):
    assert all(v.keys() <= {EMPTY} for v in state.q)
    return [v.get(EMPTY, 0) for v in state.q]


def replay_five(parent, windows, sym):
    old = sym.State()
    old.apply(parent[:START])
    entry = inputs(old)
    mask = (entry[2] ^ entry[5] ^ entry[31]) & entry[10]
    child = old.fork()
    replacement = list(ENCODE)
    previous = START
    used = []
    for begin, end, rows in windows(parent):
        if begin < START or end > END:
            continue
        replacement.extend(parent[previous:begin])
        replacement.extend(re.sub(r"\bq36\b", "q10", row) for row in rows)
        used.append([begin, end])
        previous = end
    replacement.extend(parent[previous:END])
    assert len(used) == 5 and not any('q36' in row.split() for row in replacement)
    old.apply(parent[START:END], edited=True)
    child.apply(replacement, edited=True)
    a = inputs(old)
    b = inputs(child)
    a[33] ^= mask
    a[10] = 0
    assert a == b
    assert sym.add(old.sign, child.sign) == {frozenset(("coin_b6100",)): entry[10]}
    references = set(re.findall(r"\bb\d+\b", "\n".join(parent[END:])))
    assert all(old.bits.get(k) == child.bits.get(k) for k in references)
    return {
        "inputs": sym.N,
        "all_measurements": True,
        "used_windows": used,
        "phase_debt_weight": entry[10].bit_count(),
        "phase_debt": "b6100*q10",
        "encoded_q33_delta_weight": mask.bit_count(),
        "temporary_width": 36,
        "encoding_paid": 1,
        "gross_window_savings": 3,
    }


def sampled_state(sym, xs):
    s = sym.State()
    s.q = [sym.scalar(int.from_bytes(np.packbits(xs >> j & 1, bitorder="little"), "little"))
           for j in range(22)] + [{} for _ in range(14)]
    return s


def unroll_mask(sym, bounds, degree):
    code = [v & bounds for v in degree if v]
    return list(dict.fromkeys(v for v in code if v and v != bounds))


def rank_report(sym, words, f, a, degree):
    words = words.copy()
    words[33] ^= a & f
    words[10] = 0
    pure_need = sym.ALL ^ a
    probe_table = []
    # Full restoration needs both the old loaned value and the encoding correction.
    # The next q14 head needs only f on a=0 once q33 remains encoded.
    for label, care, targets in (
        ("full", sym.ALL, [f, a & f, pure_need & f]),
        ("next_head_a=0", pure_need, [f & pure_need]),
    ):
        columns = unroll_mask(sym, care, words)
        basis = {}
        append_basis(basis, care)
        tests = []
        for order in range(1, degree + 1):
            for choice in combinations(columns, order):
                term = care
                for factor in choice:
                    term &= factor
                append_basis(basis, term)
            tests.append({"degree": order, "rank": len(basis),
                          "outside": [outside(basis, target) for target in targets]})
        probe_table.append({"label": label, "care_weight": care.bit_count(), "tests": tests})
    return probe_table


def rank_probes(parent, sym):
    old = sym.N, sym.ALL, sym.ONE
    rng = np.random.default_rng(17389)
    xs = np.r_[np.arange(1, 2049, dtype=np.uint32),
               rng.choice(np.arange(2049, sym.N + 1, dtype=np.uint32), 14336, False)]
    sym.N = len(xs)
    sym.ALL = (1 << len(xs)) - 1
    sym.ONE = {EMPTY: sym.ALL}
    s = sampled_state(sym, xs)
    start = 0
    reports = {}
    f = a = None
    try:
        for stop in PROBES:
            s.apply(parent[start:stop])
            start = stop
            vals = inputs(s)
            if f is None:
                f = vals[10]
                a = vals[2] ^ vals[5] ^ vals[31]
            assert f == vals[10]
            if stop == 17093:
                assert a == vals[2]
            reports[stop] = rank_report(sym, vals, f, a, 3)
        return reports
    finally:
        sym.N, sym.ALL, sym.ONE = old


def collisions(parent, sym):
    s = sym.State()
    start = 0
    f = a = None
    out = {}
    for stop in PROBES:
        s.apply(parent[start:stop])
        start = stop
        vals = inputs(s)
        if f is None:
            f = vals[10]
            a = vals[2] ^ vals[5] ^ vals[31]
        assert vals[10] == f
        vals[33] ^= a & f
        vals[10] = 0
        packed = np.zeros(sym.N, dtype=np.uint64)
        for j, v in enumerate(vals):
            if v:
                raw = np.frombuffer(v.to_bytes((sym.N + 7) // 8, "little"), dtype=np.uint8)
                packed |= np.unpackbits(raw, bitorder="little")[:sym.N].astype(np.uint64) << j
        cells = np.sort(packed)
        out[stop] = int(np.count_nonzero(cells[1:] == cells[:-1]))
    return out


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pinned_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.pinned_root / "longadder"))
    from long import EARLY, SHA, windows, sym, kickmix
    from hashlib import sha256
    assert sha256(EARLY.read_bytes()).hexdigest() == SHA
    parent = str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    result = {"sha256": SHA, "symbolic_five": replay_five(parent, windows, sym)}
    print(json.dumps(result["symbolic_five"], ensure_ascii=False), flush=True)
    result["collision_counts"] = collisions(parent, sym)
    print("collisions", result["collision_counts"], flush=True)
    result["degree_tests"] = rank_probes(parent, sym)
    for key, val in result["degree_tests"].items():
        print(key, val, flush=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
