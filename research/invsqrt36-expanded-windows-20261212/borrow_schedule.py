"""Verify the 14 four-work-wire changes, assuming an initially clean loan wire."""

import argparse
import json
from pathlib import Path

from build_csa import FLEX, FLEX_SHA, sym, tape
from inv_guard import audit
from native_kmb import NativeKMB
from spectator import START, STOP


def ranges(rows, guards, bdd):
    """Find the 3/4-probability recomputations and their earlier HMR sources."""
    items = []
    for repeat in range(START, STOP):
        row = rows[repeat].split()
        if row[0] != "CCX" or bdd.prob(guards[repeat]) != 0.75:
            continue
        _, left, right, target = row
        candidates = []
        for i in range(repeat - 85, repeat):
            hmr = rows[i].split()
            if hmr[0] != "HMR" or hmr[1] != target:
                continue
            fixes = {f"CZ {left} {right} if {hmr[2]}", f"CZ {right} {left} if {hmr[2]}"}
            if rows[i + 1] in fixes:
                candidates.append(i)
        first = candidates[-1]
        assert rows[repeat-1].startswith("PUSH_CONDITION if ")
        scope = 0
        for last in range(repeat-1, STOP):
            if rows[last].startswith("PUSH_CONDITION"):
                scope += 1
            elif rows[last] == "POP_CONDITION":
                scope -= 1
                if scope == 0:
                    break
        assert scope == 0
        assert all(bdd.prob(guards[j]) == 1.0 for j in (first,last+1))
        items.append((first,repeat,last))
    assert len(items) == 14
    assert all(left[2] < right[0] for left,right in zip(items,items[1:]))
    return items


def patch(rows, pattern, spare):
    ops = rows[START:STOP]
    q = f"q{spare}"
    assert all(q not in op.split() for op in ops)
    info = []
    bdd, guards, *_ = audit(NativeKMB.read(FLEX / "flex36.kmb"))
    for first, repeat, last in reversed(pattern):
        _, target, label = rows[first].split()
        _, a, b, verify_target = rows[repeat].split()
        assert target == verify_target
        ops[last+1-START:last+1-START] = [f"HMR {q} {label}", f"CZ {a} {b} if {label}"]
        ops[repeat-START] = f"CX {q} {target}"
        ops[first-START:first+2-START] = [f"SWAP {q} {target}"]
        info.append({"early_measurement": first, "recomputation": repeat, "late_measurement": last+1,
                     "saved_guard_weight": bdd.prob(guards[repeat]), "coin": label})
    return ops, list(reversed(info))


def verify(rows, modified, spare):
    s = sym.State()
    s.apply(rows[:START])
    assert s.q[spare]
    # The additional workspace is an assumption of both proofs.
    s.q[spare] = {}
    a,b = s.fork(),s.fork()
    a.apply(rows[START:STOP], edited=True)
    b.apply(modified, edited=True)
    assert a.q == b.q and a.sign == b.sign and a.rot == b.rot == []
    assert a.stack == b.stack == s.stack and not b.q[spare]
    assert len(a.hmr) == len(set(a.hmr)) and sorted(a.hmr) == sorted(b.hmr)
    future = set(" ".join(rows[STOP:]).split())
    changed = {k for k in a.bits.keys() | b.bits.keys() if a.bits.get(k) != b.bits.get(k)}
    assert not (future & changed)
    return {"inputs": sym.N, "all_measurement_histories": True, "new_dirty_wire_count": 0,
            "only_when_loan_wire_initially_clean": True}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", required=True, type=Path)
    cli.add_argument("--ops", type=Path, required=True)
    args = cli.parse_args()
    kmb = FLEX / "flex36.kmb"
    _, rows = tape(kmb, FLEX_SHA)
    bdd, guards, *_ = audit(NativeKMB.read(kmb))
    old_paid = sum(bdd.prob(guards[i]) for i in range(START,STOP)
                   if rows[i].split()[0] in ("CCX","CCZ","CSWAP"))
    patterns = ranges(rows, guards, bdd)
    modified, witnesses = patch(rows, patterns, spare=28)
    proof = verify(rows, modified, spare=28)
    saved = sum(a["saved_guard_weight"] for a in witnesses)
    result = {"old_paid": old_paid, "new_paid_if_clean": old_paid-saved,
              "saving_if_clean": saved, "wires": 36, "rotation_changes": 0,
              "original_window": [START, STOP], "rows": witnesses, "proof": proof}
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    args.ops.write_text("\n".join(modified) + "\n", encoding="utf-8", newline="\n")
    print(result, flush=True)


if __name__ == "__main__":
    main()
