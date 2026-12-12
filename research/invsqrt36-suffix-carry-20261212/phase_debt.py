"""Compile the predecessor's data-only candidate and measure its phase debt."""

import argparse
from itertools import islice
import json
from operator import or_
from functools import reduce
from pathlib import Path
import sys

from circuit import PATH_DIR, parents, parse, unpack
from pair_cegis import difference


def affine_into(form, dest):
    assert not form >> (dest+1) & 1
    return [f"CX q{i-1} q{dest}" for i in unpack(form & ~1)] + ([f"X q{dest}"] if form & 1 else [])


def product_code(factors, dest):
    a,b,c = (factors[key] for key in ("left","right","linear"))
    if a in (0, 1) or b in (0, 1):
        l = b if a == 1 else a if b == 1 else 0
        return affine_into(c ^ l, dest)
    if a & ~1 == b & ~1:
        effect = a if (a ^ b) & 1 == 0 else 0
        return affine_into(c ^ effect, dest)
    i = next(unpack(a & ~1)) - 1
    ab = (2 << i)
    first = a ^ ab
    b ^= first if b & ab else 0
    j = next(unpack(b & ~(ab|1))) - 1
    second = b ^ (2 << j)
    prep = affine_into(first, i) + affine_into(second, j)
    return [*prep, f"CCX q{i} q{j} q{dest}", *reversed(prep), *affine_into(c, dest)]


def edits(rows, receipt):
    lo,hi = receipt["ports"]
    factors = receipt["data"]["synthesis"]["solution"]
    assert factors is not None
    return {lo: [], hi: product_code(factors, parse(rows[hi]).wires[-1])}


def replacement(rows, start, stop, rewrites):
    return [op for i in range(start, stop) for op in rewrites.get(i, [rows[i]])]


def compare(rows, rewrites, start, stops):
    sys.path.insert(0, str(PATH_DIR))
    from sym import N, State

    base = State()
    base.apply(rows[:start])
    old,new = base.fork(),base.fork()
    out = []
    last = start
    for stop in stops:
        old.apply(rows[last:stop], edited=True)
        new.apply(replacement(rows,last,stop,rewrites), edited=True)
        assert old.stack == new.stack and old.rot == new.rot
        q = {i: difference(a,b) for i,(a,b) in enumerate(zip(old.q,new.q,strict=True))}
        q = {i:v.bit_count() for i,v in q.items() if v}
        keys = old.sign.keys() | new.sign.keys()
        debts = {m: old.sign.get(m,0) ^ new.sign.get(m,0) for m in keys}
        debts = {m:v for m,v in debts.items() if v}
        witnesses = {}
        for m,v in sorted(debts.items(), key=lambda a: str(a[0])):
            name = ",".join(map(str,sorted(m,key=str)))
            witnesses[name] = dict(inputs=v.bit_count(), first_x=[i+1 for i in islice(unpack(v),8)])
        out.append(dict(cut=stop,data_wire_mismatches=q,measurements_symbolic=True,inputs=N,
                        phase_terms=witnesses, phase_inputs=reduce(or_,debts.values(),0).bit_count()))
        last = stop
    return out


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cegis", type=Path)
    cli.add_argument("receipt", type=Path)
    args = cli.parse_args()
    _,rows,_,_ = parents()
    prior = json.loads(args.cegis.read_text())
    rewrites = edits(rows, prior)
    result = dict(replacement=rewrites,
                  cuts=compare(rows,rewrites,prior["ports"][0],(19596,19813,20116,20235)))
    args.receipt.write_bytes((json.dumps(result,indent=2) + "\n").encode("utf-8"))
    for row in result["cuts"]:
        print(row["cut"], row["data_wire_mismatches"], row["phase_inputs"], len(row["phase_terms"]))


if __name__ == "__main__":
    main()
