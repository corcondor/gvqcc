"""Check exact readout demand and masked low-degree entry encodings at the q14 head."""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np

from gauge import EMPTY, append_basis, inputs, outside, sampled_state


def record(sym, r, s):
    start = s.fork()
    start.apply(r[:16415])
    v = inputs(start)
    a = v[2] ^ v[5] ^ v[31]
    f = v[10]
    start.apply(r[16415:17270])
    u = inputs(start)
    before = start.fork()
    before.apply(r[17270:17371])
    x = inputs(before)
    g = u[5] ^ u[11] ^ u[12] ^ u[20]
    l = x[11] ^ x[24] ^ x[26]
    care = (sym.ALL ^ g) & l
    delta = (sym.ALL ^ a) & f
    factor = a & f
    return start, u, a, f, care, delta, factor


def score(sym, u, care, target, degree):
    candidates = list(dict.fromkeys(v & care for v in u if v))
    return score_data(care, target & care, candidates, degree)


def score_data(care, target, candidates, degree):
    basis = {}
    append_basis(basis, care)
    rows = []
    for i in range(1, degree + 1):
        for factors in combinations(candidates, i):
            v = care
            for f in factors:
                v &= f
            append_basis(basis, v)
        rows.append({"degree": i, "rank": len(basis), "target_outside": outside(basis, target)})
    return rows


def main():
    p = ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    sys.path.insert(0, str(a.root / "longadder"))
    from long import EARLY, SHA, kickmix, sym
    rows = str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    start, u, a, f, care, delta, factor = record(sym, rows, sym.State())
    s = start.fork()
    v = start.fork()
    v.q[33] = sym.scalar(u[33] ^ factor)
    v.q[10] = {}
    s.apply(rows[17270:17389])
    v.apply(rows[17270:17389])
    exact_bad = {
        i: (x ^ y).bit_count() for i, (x, y) in enumerate(zip(inputs(s), inputs(v)))
        if x != y
    }
    probe = {
        "all_inputs": sym.N,
        "care_size": care.bit_count(),
        "direct_q23_error_count": (care & delta).bit_count(),
        "s_pure_q23_error": (v.q[23][EMPTY] ^ s.q[23][EMPTY]).bit_count(),
        "unpaid_head_errors": exact_bad,
    }
    assert probe["direct_q23_error_count"] == probe["s_pure_q23_error"]
    rng = np.random.default_rng(2801)
    samples = np.r_[np.arange(1, 2049, dtype=np.uint32),
                    rng.choice(np.arange(2049, sym.N + 1, dtype=np.uint32), 14336, False)]
    sym.N = len(samples)
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {EMPTY: sym.ALL}
    _, u, a, f, care, delta, factor = record(sym, rows, sampled_state(sym, samples))
    u[33] ^= factor
    u[10] = 0
    probe["head_masked_active_sample"] = care.bit_count()
    probe["head_masked_tests"] = score(sym, u, care, delta, 3)
    a0 = care & (sym.ALL ^ a)
    probe["head_masked_a0_active_sample"] = a0.bit_count()
    probe["head_masked_a0_tests"] = score(sym, u, a0, delta, 2)
    print(probe, flush=True)
    p = Path(sys.argv[2])
    p.write_text(json.dumps(probe, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
