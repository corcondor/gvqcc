"""Screen b1403 carry cleanup with a data product before the HMRs."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import kickmix

from carry_joint import ENTRY, extract, make_basis
from probe import add, inputs, parse, solve, tape
from shared_ccz import remainder
from temporal import signs_basis

PUBLISHED = "48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4"
RESUME = 16050


def phase_spans(body, path, panel):
    assert sha256(path.read_bytes()).hexdigest() == PUBLISHED
    published = str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
    offset = published.index("HMR q23 b1403") - ENTRY
    assert body[ENTRY:RESUME] == published[ENTRY + offset:RESUME + offset]
    spans = {}
    for name, rows, start in (("rank36", body, RESUME), ("path36", published, RESUME + offset)):
        spans[name] = signs_basis(list(map(parse, rows)), panel, start, None, None)[0]
    return spans


def directions(live, work):
    values = [0]
    for wire in work:
        values += [x ^ live[wire] for x in values]
    return values


def cleanup(body, panel, cut, spans):
    old, live, full, t = extract(body, panel, cut)
    u, v, s = (live[i] for i in (6, 9, 23))
    restored = old[6]
    assert restored == (u & v) ^ u ^ v ^ s
    # The Toffoli overwrites s; an affine change leaves r and all other data.
    work = (6, 9, 23, 7) if cut == 16036 else (6, 9, 23)
    survivors = (6, 9, 7) if cut == 16036 else (6, 9)
    base = live.copy()
    for i in work:
        base[i] = 0
    base[6] = restored
    assert base[6] == old[6]
    values = directions(live, survivors)
    plain, _ = make_basis(base, full)
    counts = {}
    for name, future in {"local": {}, **spans}.items():
        free = future.copy()
        for column, _ in plain.values():
            add(free, column)
        base_columns = [full, *[x for x in base if x]]
        cache = {}

        def free_with(remaining, target):
            remaining = tuple(sorted(remaining))
            if remaining not in cache:
                space = {}
                coords = [values[x] for x in remaining]
                for x in coords:
                    for y in base_columns:
                        add(space, remainder(free, x & y))
                for i, x in enumerate(coords):
                    for y in coords[i + 1:]:
                        add(space, remainder(free, x & y))
                cache[remaining] = space
            return solve(cache[remaining], remainder(free, target)) is not None

        order_count = 0
        fits = []
        best = len(survivors)
        for order in permutations(range(1, len(values)), len(survivors)):
            span = {0}
            for mask in order:
                if mask in span:
                    break
                span |= {x ^ mask for x in span}
            if len(span) != len(values):
                continue
            order_count += 1
            # The old b1407 cancels independently. If it is retained,
            # compensating the last debt means removing 1+F as well.
            for carry_inherited in (False, True):
                missed = []
                for index, mask in enumerate(order):
                    target = values[mask]
                    if carry_inherited and index == len(order) - 1:
                        target ^= old[9] ^ full
                    if not free_with(order[index + 1:], target):
                        missed.append(index)
                best = min(best, len(missed))
                if not missed:
                    fits.append(dict(order=order, inherits_b1407=carry_inherited))
        counts[name] = dict(future_rank=len(future), full_free_rank=len(free), bases=order_count,
                            best_uncompensated=best, fits=fits,
                            restored_then_t=solve(free, t) is not None)
    return counts


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("rank", type=Path)
    cli.add_argument("path", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--samples", type=int, default=24576)
    args = cli.parse_args()
    _, parent = tape(args.rank)
    panel = inputs(args.samples)
    spans = phase_spans(parent, args.path, panel)
    res = dict(inputs=len(panel), state_product="q6 q9 -> q23",
               cuts={str(cut): cleanup(parent, panel, cut, spans) for cut in (16036, 16039)})
    args.report.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(res))


if __name__ == "__main__":
    main()
