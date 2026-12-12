"""Check which wires are available across the actual ten-window 37Q experiment."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import re

import sym

from audit_joint import EMPTY, SHA, tape


DONOR_SHA = "21d92d1e781851744da93d6097ae3402260386fed9821e85fd528e25d3abe50d"
WINDOWS = (
    (14004, 14063), (14098, 14151), (14257, 14312), (16415, 16465), (16698, 16783),
    (16814, 16918), (16951, 17075), (17110, 17253), (17438, 17526), (17818, 17912),
)
WITNESS = {
    14004: (93, 372, 1488, 5952, 23808, 95232, 380928, 1523712),
    17912: (173, 692, 2768, 11072, 44288, 177152, 708608, 2834432),
}


def word(state, x):
    assert all(not (v.keys() - {EMPTY}) for v in state.q)
    return sum(((v.get(EMPTY, 0) >> (x - 1)) & 1) << j for j, v in enumerate(state.q))


def uses(ops, a, b):
    found = {q: 0 for q in range(36)}
    for row in ops[a:b]:
        for s in set(re.findall(r"\bq(\d+)\b", row)):
            found[int(s)] += 1
    return found


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("donor", type=Path)
    p.add_argument("replay", type=Path, help="Independent stdout from the pinned long.py")
    p.add_argument("output", type=Path)
    a = p.parse_args()
    ops = tape(a.parent)
    assert sha256(a.donor.read_bytes()).hexdigest() == DONOR_SHA
    replay = json.loads(a.replay.read_text(encoding="utf-8-sig"))
    assert replay["parent"]["sha256"] == SHA and replay["child"]["sha256"] == DONOR_SHA
    assert replay["status"] == "PASS" and tuple(tuple(w["parent"]) for w in replay["windows"]) == WINDOWS
    assert replay["child"]["mean_paid"] - replay["parent"]["mean_paid"] == -5.5
    runs = []
    for lo, hi in WINDOWS:
        n = uses(ops, lo, hi)
        runs.append({"cut": [lo, hi], "q24_touches": n[24], "q31_touches": n[31]})
    all_uses = uses(ops, WINDOWS[0][0], WINDOWS[-1][1])
    idle = [q for q, count in all_uses.items() if count == 0]
    assert idle == [13, 17, 28]
    erased = sum(1 << q for q in idle)
    bounds = []
    state = sym.State()
    past = 0
    for at, inputs in sorted(WITNESS.items()):
        state.apply(ops[past:at])
        past = at
        actual = [word(state, x) for x in inputs]
        assert len(set(v & ~erased for v in actual)) == 1
        assert len(set(v & erased for v in actual)) == 8
        bounds.append({"cut": at, "inputs": inputs, "packed_states": actual})
    output = {"parent_sha256": SHA, "donor_sha256": DONOR_SHA, "windows": runs,
              "idle_across_hull": idle, "eight_state_fibres": bounds}
    a.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(output)


if __name__ == "__main__":
    main()
