"""Trace the common controls between pairs of late exact phase predicates."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

from affine_scratch import ValueTrace
from body_read import read_body


def trace(args):
    sys.path.insert(0, str(args.source.resolve()))
    import compact_charts
    from audit_basis import Tape
    from phase_projection import read_rows

    bank, _ = read_body(args.parent)
    t = Tape.__new__(Tape)
    t.ops = np.frombuffer(bank[0], np.uint8)
    t.operands = {i: np.frombuffer(raw, '<u4') for i, raw in enumerate(bank[1:], 2)}
    cuts = json.loads(args.layout.read_text(encoding="utf-8"))["cuts"]
    marks = t.geometry(n for cut in cuts for n in (cut["first"], cut["last"]))
    for left, right in zip(cuts[::2], cuts[1::2], strict=True):
        lo, hi = left["last"], right["first"]
        common = sorted(set(left["controls"]) & set(right["controls"]))
        value = ValueTrace(900)
        original = value.q.copy()
        writes = Counter()
        scope = []
        for offset, row in enumerate(read_rows(t, lo, hi, marks)):
            raw,a,b,c,measurement,cond = row
            op = raw & 127
            if op == 1:
                scope.append((lo+offset, raw, cond))
            writes.update({
                17:(a,),18:(a,),33:(b,),34:(a,b),49:(c,),50:(b,c),80:(a,)
            }.get(op,()))
            value.step(row)
        clean = [q for q in common if value.q[q] == original[q] or writes[q] == 0]
        inversions = [q for q in common if value.q[q] == original[q] ^ 1]
        print(json.dumps(dict(cut=(lo,hi),common=len(common),unchanged=clean,inversions=inversions,
                              control_writes=dict((q,writes[q]) for q in common),scope=scope[:8],
                              scope_count=len(scope)),separators=(',',':')),flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("source","parent","layout"):
        p.add_argument(name,type=Path)
    trace(p.parse_args())
