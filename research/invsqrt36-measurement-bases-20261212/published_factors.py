"""Replay the published b1986 factor problem with exact 3-space enumeration."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from carry_joint import make_basis
from factor_planes import form, synthesize
from probe import DOMAIN, parse, solve, tape, walk


def compress(columns, size):
    words = np.zeros(size, dtype=np.uint16)
    for i, column in enumerate(columns):
        packed = np.frombuffer(column.to_bytes((size + 7) // 8, "little"), dtype=np.uint8)
        values = np.unpackbits(packed, count=size, bitorder="little").astype(np.uint16)
        words |= values << i
    support = np.unique(words)
    packed = [np.packbits((support >> i) & 1, bitorder="little") for i in range(len(columns))]
    return len(support), [int.from_bytes(v, "little") for v in packed]


def audit(parent):
    _, body = tape(parent)
    panel = np.arange(1, DOMAIN + 1, dtype=np.uint32)
    target = live = None
    for pc, _, q, _, _, _ in walk(list(map(parse, body)), panel, {}, stop=19780):
        if pc == 19556:
            target = q[7]
        if pc == 19779:
            live = q.copy()
    assert target is not None and live is not None
    full = (1 << DOMAIN) - 1

    # Match the coordinates in the published late/search.py. The comparison
    # uses all reachable words, including the old K held across the next row.
    d = live
    h = d[5] ^ d[6] ^ d[11]
    coordinates = [d[5], d[6], d[10], d[12], d[20] ^ d[24], h ^ d[23] ^ d[25],
                   d[23] ^ d[26], h ^ d[8] ^ d[31], d[33] ^ full, d[35],
                   d[5] ^ d[11], d[24], d[23], d[8], d[30]]
    size, (*u, t) = compress([*coordinates, target], DOMAIN)
    assert size == 512
    free, _ = make_basis(u, (1 << size) - 1)

    start = perf_counter()
    result = synthesize(u, free, t)
    elapsed = perf_counter() - start
    # Any basis of a matching 3-space is a solution. This particular basis
    # is the one selected by the published C++ generator.
    published = (120, 1310, 9910)
    a, b, c = (form(u, mask) for mask in published)
    assert solve(free, t ^ (a & b & c)) is not None
    assert result["admissible_factors"] == 269 and result["solution_bases"]
    return dict(inputs=DOMAIN, distinct_words=size, published_basis=published,
                seconds=elapsed, **result)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("report", type=Path)
    a = cli.parse_args()
    res = audit(a.parent)
    a.report.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({**res, "solution_bases": len(res["solution_bases"])}))


if __name__ == "__main__":
    main()
