"""Check one-CCZ phase synthesis at three boundaries around b1403."""

import argparse
import json
from pathlib import Path

from carry_joint import extract, make_basis
from factor_planes import synthesize
from probe import add, inputs, parse, tape, unpack, walk

PAID_CUT, NO_H_CUT = 15982, 15992
PRIORITY = (7, 24, 26, 6, 5, 10, 23, 9, 8, 14, 15, 30, 20, 12, 33, 11)


def select(values, full, priority):
    picked, linear = [], {}
    add(linear, full)
    for i in dict.fromkeys((*priority, *range(len(values)))):
        if add(linear, values[i]):
            picked.append(i)
            if len(picked) == 15:
                return picked
    raise RuntimeError("The cut has fewer than 15 independent values")


def check(parent, sample_count, case):
    _, body = tape(parent)
    panel = inputs(sample_count)
    full = (1 << len(panel)) - 1
    selected = PAID_CUT if case == "known" else NO_H_CUT
    priority = PRIORITY
    if case == "changed":
        _, current, _, _ = extract(body, panel)
        target = current[9]
        # Measure F' and retain only a and the first carry.
        a, s1 = current[6] ^ current[9], current[23]
        current[6], current[9], current[23] = s1, a, 0
        priority = (6, 9, *PRIORITY)
    else:
        current = target = None
        for pc, _, q, _, _, _ in walk(list(map(parse, body)), panel,
                                      {1403: case == "known"}, stop=selected + 1):
            if pc == 15974:
                target = q[23]
            if pc == selected:
                current = q.copy()
        assert current is not None and target is not None
        if case == "known":
            assert target == (current[7] & current[24] & current[26])

    free, _ = make_basis(current, full)
    wires = select(current, full, priority)
    report = synthesize([current[i] for i in wires], free, target)
    basis = report["solution_bases"]
    witness = [[wires[i] for i in unpack(mask)] for mask in basis[0]] if basis else None
    return dict(inputs=len(panel), case=case, physical_wires=wires,
                decomposable_witness=witness, **report)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--samples", type=int, default=8192)
    cli.add_argument("--case", choices=("known", "fixed", "changed"), required=True)
    a = cli.parse_args()
    res = check(a.parent, a.samples, a.case)
    a.report.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({**res, "solution_bases": len(res["solution_bases"])}))


if __name__ == "__main__":
    main()
