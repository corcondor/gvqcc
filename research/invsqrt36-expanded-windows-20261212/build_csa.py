"""Emit and verify the five-product first-CSA splice on the published flex36 parent."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

import kickmix
import numpy as np

import csa_search as csa

HERE = Path(__file__).resolve().parent
FLEX = HERE.parent / "invsqrt36-free-intermediates-20261212"
PATH = HERE.parent / "invsqrt36-conditional-arithmetic-20261212"
sys.path.insert(0, str(FLEX))

import sym
from expected import count
from native_kmb import NativeKMB


FLEX_SHA = "d47103f4fd86466759482723143242fc347696cb55ed0bc8663edf47d8bc84c8"
PATH_SHA = "48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4"
FLEX_WINDOW = (15873, 15961)
PATH_WINDOW = (18392, 18480)


def tape(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest, path
    rows = str(kickmix.Circuit.from_file(str(path))).splitlines()
    return rows[:23], rows[23:]


def literal(*values):
    return (0, set(values))


def xor(*forms):
    constant, terms = 0, set()
    for bit, controls in forms:
        constant ^= bit
        terms ^= controls
    return constant, terms


def apply(form, target):
    bit, sources = form
    assert target not in sources
    result = [f"CX q{wire} q{target}" for wire in sorted(sources)]
    if bit:
        result.append(f"X q{target}")
    return result


def prepare(form, pivot):
    bit, pool = form
    assert pivot in pool
    return apply((bit, pool - {pivot}), pivot)


def two_controls(left, right):
    actions = []
    for a in sorted(left[1]):
        for b in sorted(right[1]):
            if a == b or (a in right[1] and b in left[1]):
                continue
            steps = prepare(left, a) + prepare(right, b) if a not in right[1] else prepare(right, b) + prepare(left, a)
            actions.append((len(steps), steps, a, b))
    _, steps, a, b = min(actions)
    return steps, a, b


def controlled(left, right, target=None, bit=None):
    assert target not in left[1] | right[1]
    prep, a, b = two_controls(left, right)
    if target is None:
        assert bit is not None
        middle = f"CZ q{a} q{b} if b{bit}"
    else:
        assert bit is None
        middle = f"CCX q{a} q{b} q{target}"
    return [*prep, middle, *reversed(prep)]


def emit(report):
    # a,...,h retain their original value. P and Q are the low carry products.
    a, b, c, d, e, f, g, h = map(literal, csa.INPUTS)
    one = (1, set())
    p, q, j = literal(23), literal(7), literal(24)
    Y1 = literal(9)

    witness = [20, 288, 1, [546, 1318, 2081], [1114, 4448, 1051]]
    assert witness in report["solutions"]

    pa, pb = xor(a, b), xor(a, c)
    qa, qb = xor(a, d), xor(c, h)
    # J is stored in the final q24 output. The fifth product updates it in place.
    rows = controlled(pa, pb, target=23)
    rows += controlled(qa, qb, target=7)
    rows += controlled(xor(b, d), xor(e, h), target=24)
    rows += apply(xor(one, e, h, p, q), 8)
    rows += controlled(xor(a, e, p), xor(a, b, e, h, q), target=9)
    rows += apply(xor(j, a, c, f, h, q), 9)
    rows += ["HMR q23 b1908"] + controlled(pa, pb, bit=1908)
    rows += controlled(xor(a, c, d, f, q), xor(one, a, c, q, Y1), target=24)
    rows += apply(xor(a, c, f, g), 24)
    rows += ["HMR q7 b1911"] + controlled(qa, qb, bit=1911)
    return rows


def verify(text, edited):
    lo, hi = FLEX_WINDOW
    start = sym.State()
    start.apply(text[:lo])
    clean = (7, 8, 9, 14, 15, 23, 24, 30)
    assert all(not start.q[i] for i in clean)
    n = sym.N
    projected = np.zeros(n, dtype=np.uint8)
    for j, wire in enumerate(csa.INPUTS):
        truth = start.q[wire]
        assert truth.keys() == {frozenset()}
        value = truth[frozenset()]
        bits = np.unpackbits(np.frombuffer(value.to_bytes((n + 7) // 8, "little"), dtype=np.uint8),
                             bitorder="little")[:n]
        projected |= bits << j
    assert len(np.unique(projected)) == 256

    old, new = start.fork(), start.fork()
    old.apply(text[lo:hi], edited=True)
    new.apply(edited, edited=True)
    assert old.q == new.q and old.sign == new.sign == {} and old.rot == new.rot == []
    for wire, table in zip(csa.OUTPUTS, csa.truth()[1], strict=True):
        truth = np.unpackbits(np.frombuffer(table.to_bytes(32, "little"), dtype=np.uint8),
                              bitorder="little")
        expected = int.from_bytes(np.packbits(truth[projected], bitorder="little"), "little")
        assert old.q[wire] == sym.scalar(expected)
    assert old.stack == new.stack == start.stack
    future = set(re.findall(r"\bb\d+\b", " ".join(text[hi:])))
    changed = {k for k in old.bits.keys() | new.bits.keys() if old.bits.get(k) != new.bits.get(k)}
    assert not (changed & future)
    assert all(not new.q[i] for i in clean if i not in csa.OUTPUTS)
    assert len(new.hmr) == len(set(new.hmr)) == 2
    assert set(new.hmr).isdisjoint(start.bits)
    return {
        "full_inputs": n, "all_measurement_histories": True, "local_inputs": 256,
        "all_data_and_ancilla_wires_equal": True, "all_future_classical_bits_equal": True,
        "truth_tables_match_parent": True,
        "old_hmr_in_window": len(old.hmr), "new_hmr_in_window": len(new.hmr),
        "initial_clean_wires": clean,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--search", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--ops", required=True, type=Path)
    cli.add_argument("--receipt", required=True, type=Path)
    args = cli.parse_args()

    old_circuit = FLEX / "flex36.kmb"
    header, rows = tape(old_circuit, FLEX_SHA)
    _, path_rows = tape(PATH / "path36.kmb", PATH_SHA)
    lo, hi = FLEX_WINDOW
    assert rows[lo:hi] == path_rows[slice(*PATH_WINDOW)]
    splice = emit(json.loads(args.search.read_text(encoding="utf-8")))
    proof = verify(rows, splice)
    new_rows = rows[:lo] + splice + rows[hi:]
    assert [r for r in rows if r.startswith("Z_POW ")] == [r for r in new_rows if r.startswith("Z_POW ")]
    kickmix.Circuit("\n".join(header + new_rows) + "\n").to_file(str(args.out), format="kmb")
    assert str(kickmix.Circuit.from_file(str(args.out))).splitlines() == header + new_rows
    old_angles = dict(NativeKMB.read(old_circuit).sections)[10]
    new_angles = dict(NativeKMB.read(args.out).sections)[10]
    assert new_angles == old_angles
    proof['rotation_angle_section_equal'] = True
    previous, next_ = count(str(old_circuit)), count(str(args.out))
    assert next_["qubits"] == previous["qubits"] == 36
    assert next_["mean_rot"] == previous["mean_rot"] == 33
    assert next_["mean_T"] == previous["mean_T"] and next_["mean_paid"] == previous["mean_paid"] - 1
    baseline_cost = 59887.018456151345
    report = {
        "parent": previous, "candidate": next_, "flex_window": FLEX_WINDOW, "path_window": PATH_WINDOW,
        "window_instructions_before": hi - lo, "window_instructions_after": len(splice),
        "expected_cost": baseline_cost - 36.0, "proof": proof,
    }

    args.ops.write_text("\n".join(splice) + "\n", encoding="utf-8", newline="\n")
    args.receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(report, flush=True)


if __name__ == "__main__":
    main()
