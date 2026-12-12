"""Open q10 by jointly coding q6, q29 and q13; certify the pending suffix.

The generated provisional tape is temporary. It has four undecoded data lines
and phase debts at 17526. It is not a valid submission circuit.
"""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import kickmix
import numpy as np

START, STOP = 16415, 17526
TARGETS = (6, 13, 29)
EMPTY = frozenset()


def import_donor(root):
    sys.path.insert(0, str(root / "longadder"))
    import long
    return long


def symbolic_reads(state):
    assert all(v.keys() <= {EMPTY} for v in state.q)
    return [v.get(EMPTY, 0) for v in state.q]


def pack(state, sym):
    vals = symbolic_reads(state)
    words = np.zeros(sym.N, dtype=np.uint64)
    for i, f in enumerate(vals):
        if f:
            packed = np.frombuffer(f.to_bytes((sym.N + 7) // 8, "little"), dtype=np.uint8)
            words |= np.unpackbits(packed, bitorder="little")[:sym.N].astype(np.uint64) << i
    return words


def collision(words, targets):
    t = (words >> 10) & 1
    surviving = words & np.uint64(((1 << 36) - 1) ^ (1 << 10))
    mixed = surviving ^ (t * np.uint64(sum(1 << i for i in targets)))
    order = np.argsort(mixed, kind="stable")
    where = np.flatnonzero(mixed[order[:-1]] == mixed[order[1:]])
    return {
        "target_wires": targets,
        "adjacent_collisions": int(len(where)),
        "example": [int(order[where[0] + i]) + 1 for i in range(2)] if len(where) else [],
    }


def prefix(rows, donor):
    variant = [f"CX q10 q{q}" for q in TARGETS] + ["HMR q10 b7100"]
    last = START
    modified = []
    for a, b, segment in donor.windows(rows):
        if START <= a and b <= STOP:
            variant.extend(rows[last:a])
            variant.extend(r.replace("q36", "q10") for r in segment)
            last = b
            modified.append((a, b))
    variant.extend(rows[last:STOP])
    return variant, modified


def phases(state, rows, sym, debt, t):
    source = state.fork()
    source.apply(rows[START:17270])
    q = symbolic_reads(source)
    r1 = t & (q[33] ^ q[12] ^ q[8])
    r2 = t & (q[11] ^ q[12] ^ q[8])
    source.apply(rows[17270:17418])
    q = symbolic_reads(source)
    r3 = t & (sym.ALL ^ q[5] ^ q[6] ^ t ^ q[11])
    required = dict(b144=t, b529=t, b87=r1, b76=r1, b88=r2 ^ t, b77=r2,
                    b7100=t, b1987=r3, b2011=r3)
    got = {}
    for symbols, f in debt.items():
        key, = symbols
        name = key[5:] if isinstance(key, str) else key[0]
        assert name not in got
        got[name] = f
    assert got == required
    return {k: v.bit_count() for k, v in got.items()}


def proxy_failure(state, rows, sym):
    f = (1 << 63) - 1
    assert state.q[29] == sym.scalar(f)
    old, proxy = state.fork(), state.fork()
    for wire in (10, *TARGETS):
        proxy.q[wire] = sym.add(proxy.q[wire], sym.scalar(f))
    mismatches = {}
    last = STOP
    for here in (17529, 17534, 17540, 17554, 17570):
        old.apply(rows[last:here])
        proxy.apply(rows[last:here])
        changed = {i: sym.add(a, b) for i, (a, b) in enumerate(zip(old.q, proxy.q)) if a != b}
        assert all(v.keys() <= {EMPTY} and not (v[EMPTY] & ~f) for v in changed.values())
        mismatches[here] = {i: v[EMPTY].bit_count() for i, v in changed.items()}
        last = here
    return mismatches


def run(donor, scan_collisions=False):
    sym = donor.sym
    lines = str(kickmix.Circuit.from_file(str(donor.EARLY))).splitlines()
    head, rows = lines[:23], lines[23:]
    opening = sym.State()
    opening.apply(rows[:START])
    t = symbolic_reads(opening)[10]
    old, candidate = opening.fork(), opening.fork()
    ops, windows = prefix(rows, donor)
    donor.symbolic(old, rows[START:STOP])
    donor.symbolic(candidate, ops)
    changed = []
    for i, (u, v) in enumerate(zip(old.q, candidate.q)):
        d = sym.add(u, v)
        if d:
            changed.append(i)
            assert d == sym.scalar(t)
    assert changed == sorted((10, *TARGETS))
    debts = phases(opening, rows, sym, sym.add(old.sign, candidate.sign), t)
    assert old.rot == candidate.rot
    live = set(" ".join(rows[STOP:]).split())
    assert all(old.bits.get(bit) == candidate.bits.get(bit) for bit in live if bit.startswith("b"))
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder) / "provisional.kmb"
        text = "\n".join(head + rows[:START] + ops + rows[STOP:]) + "\n"
        kickmix.Circuit(text).to_file(str(out), format="kmb")
        got = donor.count(str(out))
    baseline = donor.count(str(donor.EARLY))
    assert got["qubits"] == 36 and got["mean_rot"] == baseline["mean_rot"] == 33
    assert baseline["mean_paid"] - got["mean_paid"] == 3.5
    out = {
        "entry_exit": [START, STOP],
        "target_wires": TARGETS,
        "replaced_windows": windows,
        "unresolved_wire_xor_q10": changed,
        "phase_coefficient_support_sizes": debts,
        "full_inputs": sym.N,
        "scope": "Provisional prefix, not a correct whole circuit. Pending q10 decode, unmix and phase correction.",
        "gross_saved_paid": baseline["mean_paid"] - got["mean_paid"],
        "baseline": baseline,
        "provisional": got,
        "proxy_mismatch_counts": proxy_failure(old, rows, sym),
    }
    if scan_collisions:
        from itertools import combinations
        candidates = [(6, 29, *extra) for k in range(4)
                      for extra in combinations((13, 17, 28), k)]
        out["collisions"] = {cut: [collision(pack(state, sym), c) for c in candidates]
                             for cut, state in ((START, opening), (STOP, old))}
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("upstream", type=Path, help="Pinned q9-recovery package directory")
    p.add_argument("--collisions", action="store_true")
    a = p.parse_args()
    donor = import_donor(a.upstream.resolve())
    print(json.dumps(run(donor, a.collisions), indent=2))


if __name__ == "__main__":
    main()
