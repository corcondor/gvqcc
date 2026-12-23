"""Audit ANGLE 138 + 94 schedule certificates without running the search.

Usage: ANGLE_PARENT=/path/to/base python audit.py cert1.json [cert2.json ...]
Input files contain a schedule dictionary or a list of such dictionaries.
This checks algebra, cut dimensions and final cleanup. A schedule is not
itself a KMB circuit. Verify the emitted bytes separately with both salts.
"""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

if __package__:
    from . import inner
    from .rebuild import preparekill
else:
    import inner
    from rebuild import preparekill

N = 1219
FULL = (1 << N) - 1
TABLE = "1f83fa82a8ce8c6d2725a28519caffac54e36e4e21d105085c090fad282768c6"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def uint(x, width):
    return type(x) is int and 0 <= x < (1 << width)


def vectors(d, key, count, width):
    values = d[key]
    require(len(values) == count and all(uint(x, width) for x in values), key)
    return values


def insert(pivots, x):
    """Eliminate from the low end, independently of the search's pivot order."""
    while x:
        bit = x & -x
        if bit not in pivots:
            pivots[bit] = x
            return
        x ^= pivots[bit]


def rank(values):
    pivots = {}
    for x in values:
        insert(pivots, x)
    return len(pivots)


def combine(columns, mask):
    result = 0
    while mask:
        bit = mask & -mask
        result ^= columns[bit.bit_length() - 1]
        mask ^= bit
    return result


def fibers(d, tags):
    mask = d["p1_mask"]
    require(uint(mask, 11) and mask == 888, "unexpected coordinate mask")
    expected = {}
    coordinates = []
    for a in range(N):
        # Evaluate the selector at a single address, before packing into fibers.
        tag = sum(((v >> a) & 1) << j for j, v in enumerate(tags))
        selector = 1 | ((a & 15) << 1) | (((a >> 7) & 1) << 5) | (tag << 6)
        p = ((a >> 10) & 1) & ((selector & mask).bit_count() % 2)
        y, z = p & (a >> 5), p & (a >> 6)
        key = (a & ~112, p, y, z)
        lo = ((a >> 4) & 7) ^ (2*y + 4*z)
        row = expected.setdefault(key, {})
        require(lo not in row, f"coordinate collision at address {a}")
        row[lo] = a
    keys = sorted(expected, key=lambda key: (-len(expected[key]), key))
    rows = [expected[key] for key in keys]
    hist = Counter(map(len, rows))
    require(hist == {8: 134, 4: 10, 2: 52, 1: 3}, "fiber histogram")
    require(d["nr"] == len(rows) == len(d["rows"]) == 199, "fiber count")
    require(d["n_f8"] == 135 and d["k_q"] == 0, "completed row count")
    for r, (record, row) in enumerate(zip(d["rows"], rows)):
        require(all(uint(v, 11) for v in record.values()), f"fiber values {r}")
        require({str(i): a for i, a in row.items()} == record, f"fiber {r} differs")
    for i in (1, 2, 3):
        col = sum(key[i] << r for r, key in enumerate(keys))
        require(d[f"p{i}_199"] == col, f"p{i} coordinates")
        coordinates.append(col)
    return rows, coordinates, dict(hist)


def tensor(point, output):
    # Seven low point blocks, each holding 30 output bits.
    return sum(output << (30*j) for j in range(7) if point & (1 << j))


def check_envelope(rows, gates, delta, coeff_low, hu, hv):
    columns = []
    constant = 0
    for x, y, t in gates:
        require(uint(x, 7) and uint(y, 7) and 0 < x != y > 0, "dependent low pair")
        require(uint(t, 30) and t > 0, "invalid output direction")
        columns.extend((tensor(x, t), tensor(y, t)))
        constant ^= tensor(x & y, t)
    require(len(gates) == 94 and rank(columns) == 188, "mixed tensor rank")
    require(uint(coeff_low, 210), "low coefficient width")
    low = [(coeff_low >> (7*j)) & 127 for j in range(30)]
    for j, part in enumerate(low):
        constant ^= tensor(part, 1 << j)
    values = [sum(((v >> a) & 1) << j for j, v in enumerate(delta)) for a in range(N)]
    derivatives = []
    for r, row in enumerate(rows[:135]):
        # Complete only the first 4-point row by setting absent differences to 0.
        ref = values[row[0]]
        observed = sum((values[row.get(i, row[0])] ^ ref) << (30*(i-1))
                       for i in range(1, 8))
        predicted = constant
        for g in range(94):
            if hv[g] >> r & 1:
                predicted ^= columns[2*g]
            if hu[g] >> r & 1:
                predicted ^= columns[2*g+1]
        require(predicted == observed, f"derivative mismatch at fiber {r}")
        derivatives.append(observed ^ constant)
    require(derivatives[0] == 0 and rank(derivatives) == 134, "affine derivative rank")
    return low


def check_growth(d, fixed, coords, hu, hv, ch, first):
    h = vectors(d, "H_199", 138, 199)
    u = vectors(d, "U81_199", 14 + len(d["U144_gates"]), 199)
    require(h[-3:] == coords and u[:14] == fixed, "basis anchor")
    require(all((v & ((1 << 135) - 1)) == 1 << i for i, v in enumerate(h[:135])),
            "interpolation is not systematic on the completed prefix")
    require(rank(h) == d["dimH"] == 138, "declared high rank")
    require(rank(fixed + hu + hv + ch + coords) == 138, "actual high rank")
    require(rank(h[:135] + u + hu + hv + ch) == 135, "inconsistent interpolation")
    for i, (a, b, projection) in enumerate(d["U144_gates"], 14):
        require(uint(a, i) and uint(b, i), f"future growth reference at {i}")
        product = combine(u, a) & combine(u, b)
        require(u[i] == product and product % (1 << 144) == projection,
                f"growth product mismatch at {i}")
    require(rank(u) == len(u), "dependent high growth")
    window = u + [x for i in first for x in (hu[i], hv[i])]
    require(rank(window) == 89 and rank(window + coords) == 92, "31-gate window")
    return h, u, window


def check_cleanup(top, before, after):
    # Two directions share each workspace function but have different outputs.
    out = [b | (a << N) for j, (a, b) in enumerate(zip(before, after)) if j % 7 != 6]
    doubled = [v | (v << N) for v in top]
    source = doubled[:17] + out + doubled[17:]
    rows, recipes = preparekill(source, 47)
    require(len(rows) == rank(rows) == 129 and len(recipes) == 82, "cleanup rank")
    require(rows[:47] == [1 << i for i in range(47)], "cleanup changed stable prefix")
    require(all(uint(row, 129) for row in rows), "cleanup row width")
    # Replay every witness independently. A recipe may use earlier rows only.
    basis = [combine(source, row) for row in rows]
    for i, recipe in enumerate(recipes, 47):
        residue = basis[i]
        for x, y in recipe:
            require(0 <= x < i and 0 <= y < i, f"non-triangular cleanup at {i}")
            residue ^= basis[x] & basis[y]
        require(residue == 0, f"nonzero HMR coefficient at {i}")
    return len(recipes)


def check_cuts(start, base, pairs, suffix, protected, high):
    require(rank(start) == 98, "unexpected live rank after retiring p1")
    require(rank(high + protected) == 137 and rank(protected) == 2,
            "protected directions outside the remaining high space")
    # Prefix includes the current pair. Suffix also includes it until consumed.
    # Their sum is the same 144-dimensional space at every cut.
    left, right = [], [0] * len(suffix)
    past, future = {}, {}
    for v in start:
        insert(past, v)
    for v in base + protected:
        insert(future, v)
    for j in range(len(suffix) - 1, -1, -1):
        for v in pairs[suffix[j]]:
            insert(future, v)
        right[j] = len(future)
    for g in suffix:
        for v in pairs[g]:
            insert(past, v)
        left.append(len(past))
    ambient = rank(list(past.values()) + list(future.values()))
    require(left[-1] == ambient == 144, "incomplete streaming space")
    cuts = [p + q - ambient for p, q in zip(left, right)]
    peak = max([98] + cuts)
    require(peak == 99 and left[-40] == 144, "stream peak or protected tail start")
    top = base + [v for g in suffix[-40:] for v in pairs[g]] + protected
    require(rank(top) == len(top) == 99, "tail does not retain two independent directions")
    return top, peak, cuts[:-39]


def audit(d):
    k = d["bank"]
    require(type(k) is int and k in (1, 5, 7, 11), "invalid bank")
    require(inner.N == N and hashlib.sha256(inner.words.tobytes()).hexdigest() == TABLE,
            "unexpected reference angle table")
    before, after = inner.word(k-1), inner.word(k)
    tags = [before[i-1] ^ before[i] for i in range(6, 35, 7)]
    require(tags == [after[i-1] ^ after[i] for i in range(6, 35, 7)], "tag mismatch")
    rows, coords, hist = fibers(d, tags)
    row_masks = [sum(1 << a for a in row.values()) for row in rows]
    points = [sum(1 << row[x] for row in rows if x in row) for x in range(1, 8)]

    def lift(x):
        return combine(row_masks, x)

    fixed = vectors(d, "fix14_199", 14, 199)
    addresses = inner.addresses
    base = [FULL] + addresses[:4] + addresses[7:] + tags
    require([lift(v) for v in fixed] == base, "fixed high directions")
    base += addresses[4:7]
    order = vectors(d, "ord_full", 94, 7)
    require(sorted(order) == list(range(94)), "gate order is not a permutation")
    require(d["min_m0"] == 31 and d["first_gates"] == order[:31], "window indices")
    require(d["n_tail_keep"] == 40, "tail length")
    gates = d["gates"]
    hu = vectors(d, "hu_199", 94, 199)
    hv = vectors(d, "hv_199", 94, 199)
    ch = vectors(d, "coeff_H_199", 30, 199)
    delta = [a ^ b for i, (a, b) in enumerate(zip(before, after)) if i % 7 != 6]
    low = check_envelope(rows, gates, delta, d["coeff_L"], hu, hv)
    h, u, window = check_growth(d, fixed, coords, hu, hv, ch, order[:31])
    pairs, products = [], []
    got = [lift(c) ^ combine(points, x) for c, x in zip(ch, low)]
    for i, (x, y, output) in enumerate(gates):
        a, b = lift(hu[i]) ^ combine(points, x), lift(hv[i]) ^ combine(points, y)
        pairs.append((a, b))
        products.append(a & b)
        for j in range(30):
            if output >> j & 1:
                got[j] ^= a & b
    for j, (x, y) in enumerate(zip(got, delta)):
        if x != y:
            v = x ^ y
            raise ValueError(f"data bit {j} differs at address {(v & -v).bit_length()-1}")
    high = [lift(v) for v in h]
    require(rank(high + points) == 145 and rank(high + points + products) == 239,
            "94 mixed products not independent modulo high and low functions")
    start = [lift(x) for x in window + coords[1:]] + points
    protected = vectors(d, "protect", 2, N)
    top, peak, cuts = check_cuts(start, base, pairs, order[31:], protected, high[:135] + high[-2:])
    killed = check_cleanup(top, before, after)
    return dict(bank=k, status="PASS", mask=d["p1_mask"], fibers=hist, completed_rows=135,
                addresses=N, data_bits=30, unchanged_tags=5, derivative_rank=134,
                tensor_rank=188, mixed_products=len(products), high_rank=rank(h),
                growth_rank=len(u), first_window=31, window_rank=rank(window),
                window_rank_with_selectors=rank(window+coords), post_retire_rank=rank(start),
                cut_ranks_until_tail=cuts, cut_peak=peak, planned_width=peak+29,
                protected_directions=len(protected), suffix_length=40,
                suffix_rank=rank(top), final_hmr=killed, final_transitions=2*N,
                planned_paid=rank(h)-len(fixed)+4+len(products))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", nargs="+", type=Path)
    args = parser.parse_args()
    reports = []
    for path in args.certificates:
        obj = json.loads(path.read_text(encoding="utf-8-sig"))
        for d in obj if isinstance(obj, list) else [obj]:
            try:
                reports.append(audit(d))
            except (AssertionError, ValueError, IndexError, KeyError, TypeError) as exc:
                parser.error(f"{path}: {exc}")
    require(reports, "empty certificate collection")
    print(json.dumps(dict(status="PASS", banks=reports), indent=2))


if __name__ == "__main__":
    main()
