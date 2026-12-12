"""Construct the thirteen-row loan and check the one unretired HMR sign."""

from argparse import ArgumentParser
from pathlib import Path
import re
import sys

RESEARCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESEARCH / "invsqrt36-cross-boundary-20261212"))

from common import sym, tape, write_json
from borrow_schedule import ranges
from inv_guard import audit
from native_kmb import NativeKMB

SHA = "e90139c037f8646a744745aa41a335938ed01a743cec2dfd7f1179af16aef0d3"
START, END, FIRST_USE = 9235, 11016, 11034


def loan(rows, circuit, stop=END):
    bdd, guards, *_ = audit(NativeKMB.read(circuit))
    selected = [triple for triple in ranges(rows, guards, bdd) if triple[2] < stop]
    assert len(selected) == 13 and stop <= FIRST_USE
    assert all("q9" not in row.split() for row in rows[START:stop])
    bit = "b" + str(max(map(int, re.findall(r"\bb(\d+)\b", "\n".join(rows)))) + 1)
    edit = rows[START:stop]
    witnesses = []
    for first, repeat, last in reversed(selected):
        _, target, label = rows[first].split()
        _, a, b, check_target = rows[repeat].split()
        assert target == check_target and bdd.prob(guards[repeat]) == 0.75
        outer_end = last + 1 - START
        edit[outer_end:outer_end] = [f"HMR q9 {label}", f"CZ {a} {b} if {label}"]
        edit[repeat - START] = f"CX q9 {target}"
        edit[first - START:first + 2 - START] = [f"SWAP q9 {target}"]
        witnesses.append({"moved_hmr": first, "removed_ccx": repeat, "new_hmr_cut": last + 1,
                          "guard_probability": bdd.prob(guards[repeat])})
    return [f"HMR q9 {bit}", *edit], bit, list(reversed(witnesses))


def prove(rows, edit, bit):
    entry = sym.State()
    entry.apply(rows[:START])
    borrowed = entry.q[9]
    old, new = entry.fork(), entry.fork()
    old.apply(rows[START:END], edited=True)
    new.apply(edit, edited=True)
    assert old.q[9] == borrowed and not new.q[9]
    assert all(x == y for q, (x, y) in enumerate(zip(old.q, new.q)) if q != 9)
    assert not old.rot and not new.rot and old.stack == new.stack
    assert sym.add(old.sign, new.sign) == sym.mul(borrowed, sym.unknown("coin_" + bit))
    assert len(new.hmr) == len(set(new.hmr)) and set(new.hmr) == set(old.hmr) | {bit}
    suffix_bits = set(re.findall(r"\bb\d+\b", "\n".join(rows[END:])))
    assert all(old.bits.get(k) == new.bits.get(k) for k in suffix_bits)
    return {"all_inputs": sym.N, "all_measurement_histories": True,
            "pending_sign": f"{bit}*old_q9", "equal_other_wires": len(new.q) - 1,
            "freed_wire": 9, "changed_live_classical_bits": 0}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    _, rows = tape(args.parent, SHA)
    edit, bit, witnesses = loan(rows, args.parent)
    proof = prove(rows, edit, bit)
    (args.out / "loan13.ops").write_text("\n".join(edit) + "\n", encoding="utf-8", newline="\n")
    write_json(args.out / "loan13.json", {"parent_sha256": SHA, "window": [START, END],
               "first_consumer": FIRST_USE, "gross_expected_paid_saving": 9.75,
               "restore_budget_for_net_one_paid": 8.75, "rewrites": witnesses, "proof": proof})
    print(proof, flush=True)


if __name__ == "__main__":
    main()
