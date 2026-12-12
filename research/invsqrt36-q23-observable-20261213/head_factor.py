"""Constrain an actual one-AND head proxy on the nonlinear loan encoding."""

from itertools import combinations_with_replacement
from pathlib import Path
import json
import sys

import numpy as np

from gauge import EMPTY, inputs, sampled_state
from head import record


def insert(basis, x, coordinate=0):
    while x:
        key = x.bit_length()
        if key not in basis:
            basis[key] = x, coordinate
            return None
        v, p = basis[key]
        x ^= v
        coordinate ^= p
    return coordinate


def independent(values):
    basis = {}
    return [(v, w) for v, w in values if insert(basis, v, w) is None]


def value(columns, mask):
    result = 0
    while mask:
        bit = mask & -mask
        result ^= columns[bit.bit_length() - 1]
        mask ^= bit
    return result


def affine_span(columns):
    span = [(0, 0)]
    for v, w in columns:
        span.extend((v ^ x, w ^ c) for x, c in span[:])
    return span


def one_and(raw, care, target):
    cols = [z & care for z in raw]
    target &= care
    u = independent([(z, 1 << i) for i, z in enumerate(cols)])
    q = {}
    for (a, _), (b, _) in combinations_with_replacement(u, 2):
        insert(q, a & b)
    qrank = len(q)
    target_quadratic = insert(q.copy(), target) is not None
    kernel = []
    for f, code in u:
        rel = insert(q, f & target, code)
        if rel is not None:
            kernel.append((value(cols, rel), rel))
    hull = {}
    for f, code in u:
        insert(hull, f, code)
    for (a, _), (b, _) in combinations_with_replacement(kernel, 2):
        insert(hull, a & b)
    hull_pass = insert(hull.copy(), target) is not None
    out = {
        "active": care.bit_count(), "affine_rank": len(u), "d2_rank": qrank,
        "target_quadratic": target_quadratic, "factor_kernel": len(kernel),
        "factor_hull_pass": hull_pass, "witnesses": [],
    }
    if not hull_pass or len(kernel) > 14:
        return out
    for a, wa in affine_span(kernel):
        if a in (0, care):
            continue
        w = {}
        for f, code in u:
            insert(w, f, code)
        for b, cb in kernel:
            insert(w, a & b, cb << len(cols))
        r = insert(w, target)
        if r is not None and r >> len(cols):
            out["witnesses"].append([wa, r >> len(cols), r & ((1 << len(cols)) - 1)])
    return out


def model(sym, rows, initial):
    start, u, a, f, care, delta, factor = record(sym, rows, initial)
    state = start.fork()
    state.apply(rows[17270:17371])
    z = inputs(state)
    l = z[11] ^ z[24] ^ z[26]
    g0 = sym.ALL ^ u[5] ^ u[11] ^ u[12] ^ u[20]
    u[33] ^= factor
    u[10] = 0
    return [sym.ALL, *u], {
        "effective_q33": (care, delta),
        "direct_q14": (l, g0 & delta),
        "effective_q33_a0": (care & (sym.ALL ^ a), delta),
    }


def main():
    path = Path(sys.argv[1])
    sys.path.insert(0, str(path / "longadder"))
    from long import EARLY, SHA, sym, kickmix
    rows = str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    full_raw, targets_full = model(sym, rows, sym.State())
    rng = np.random.default_rng(2801)
    xs = np.r_[np.arange(1, 2049, dtype=np.uint32),
               rng.choice(np.arange(2049, sym.N + 1, dtype=np.uint32), 14336, False)]
    sym.N = len(xs)
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {EMPTY: sym.ALL}
    raw, targets = model(sym, rows, sampled_state(sym, xs))
    result = {}
    for name, (care, target) in targets.items():
        info = one_and(raw, care, target)
        c, t = targets_full[name]
        info["exact_mismatches"] = []
        for a, b, w in info["witnesses"]:
            proxy = value(full_raw, w) ^ (value(full_raw, a) & value(full_raw, b))
            info["exact_mismatches"].append(((proxy ^ t) & c).bit_count())
        result[name] = info
        print(name, {k: v for k, v in info.items() if k not in ("witnesses", "exact_mismatches")},
              "witness_count", len(info["witnesses"]), "exact", info["exact_mismatches"].count(0),
              flush=True)
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
