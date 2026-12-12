"""Look for direct replacements for data products in the candidate rows."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from circuit import ENTRY, EXIT, PATH_DIR, add, affine_basis, domain, parents, parse, paid_window, replay, sample, solve, unpack


def scan(rows, names, xs):
    gates = list(map(parse, rows))
    full = (1 << len(xs)) - 1
    guards = {c for c in (int(row.rsplit(" b", 1)[1])
                          for row in rows[ENTRY:EXIT]
                          if row.startswith("PUSH_CONDITION if b"))}
    frames = []
    for coins in [{}, *[{i: True} for i in sorted(guards)]]:
        q = replay(gates, xs, set(names), coins)
        frames.append((coins, q))
    fits = []
    for pc in names:
        gate = gates[pc]
        c1, c2, dst = gate.wires
        active = [state[pc].q for _, state in frames if state[pc].active(gate)]
        if not active:
            continue
        # Combine the same constraints for several classical measurement histories.
        wires = [0] * 36
        for k, q in enumerate(active):
            for i, value in enumerate(q):
                wires[i] |= value << (k * len(xs))
        one = (1 << (len(xs) * len(active))) - 1
        basis = affine_basis(wires, one, {dst})
        result = solve(basis, wires[c1] & wires[c2])
        if result is not None:
            uses = list(unpack(result))
            fits.append(dict(pc=pc, carry_gate=rows[pc], constant=0 in uses,
                             controls=[i - 1 for i in uses if i], histories=len(active)))
    return fits


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    a = cli.parse_args()
    _, rows, _, _ = parents()
    paid = paid_window(PATH_DIR / "path36.kmb", rows, ENTRY, EXIT)
    names = [i for i, row, _ in paid if row.startswith("CCX ")]
    panel = sample()
    fits = scan(rows, names, panel)
    result = dict(inputs=len(panel), tested=len(names), sample_fits=fits)
    # Re-solve on the complete domain to rule out optimistic local fits.
    if fits:
        result["full_fits"] = scan(rows, [r["pc"] for r in fits], domain())
    print(json.dumps(result))
    a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
