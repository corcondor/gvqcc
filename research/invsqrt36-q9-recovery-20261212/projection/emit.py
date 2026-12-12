"""Rebuild the q9 projection and b534 masks from the unmodified parent KMB.

The masks use one bit per reachable input word, in ascending numeric order.
A candidate wire is retained only if every input encoded by a given word has
the same wire value. All cut points are zero-based after register setup.
"""
import hashlib
import json
from pathlib import Path
import sys

import kickmix
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "base"))
import sym

PARENT_SHA256 = "c7fbfac212cd998601fd70254e136e982a336b12158038b637e7e70b5990ca82"
CONTROLS = [35, 16, 34, 21, 18, 1, 27, 7]
CUTS = [
    8697, 8702, 8708, 8722, 8732, 8735, 11034, 11195, 11196,
    11209, 11224, 11238, 11248, 11258, 11270, 11351, 11842,
    11847, 11875, 11894, 11941, 11951,
]


def unpack(mask):
    raw = mask.to_bytes((sym.N + 7) // 8, "little")
    return np.unpackbits(np.frombuffer(raw, dtype="u1"), bitorder="little")[:sym.N]


def project(parent):
    assert hashlib.sha256(parent.read_bytes()).hexdigest() == PARENT_SHA256
    ops = str(kickmix.Circuit.from_file(str(parent))).splitlines()[23:]
    state = sym.State()

    def at(index):
        state.apply(ops[state.clock:index])
        assert all(not monomial for wire in state.q for monomial in wire)
        return [wire.get(frozenset(), 0) for wire in state.q]

    traces = {cut: at(cut) for cut in CUTS}
    data = traces[11034]
    words = sum(unpack(data[i]) << j for j, i in enumerate(CONTROLS))
    labels, first, inverse = np.unique(words, return_index=True, return_inverse=True)
    assert len(labels) == 191
    a = labels.astype("i4") & 127
    b = labels >> 7
    k0 = 128 * a // (128 + a)
    expected = ((k0 + (b ^ (k0 & 1))) >> 1) & 1
    assert np.array_equal(expected[inverse], unpack(data[9]))
    assert all(traces[8735][i] == data[i] for i in CONTROLS + [9])

    # This additional cut is diagnostic only. It is excluded from the
    # unconditional interpolation basis in b534.py.
    at(11952)
    state.bits["b1262"] = sym.ONE
    traces[11978] = at(11978)

    def compress(mask):
        values = unpack(mask)
        projected = values[first]
        if np.array_equal(projected[inverse], values):
            return int.from_bytes(np.packbits(projected, bitorder="little"), "little")
        return None

    result = {}
    for cut, rows in traces.items():
        result[cut] = {}
        for q in CONTROLS + [9, 14, 15, 30]:
            if rows[q]:
                value = compress(rows[q])
                if value is not None:
                    result[cut][str(q)] = value
    return dict(W=labels.tolist(), T=result)


if __name__ == "__main__":
    table = project(ROOT / "compact36.kmb")
    out = ROOT / "projection" / "b534.json"
    out.write_text(json.dumps(table, indent=2) + "\n")
    print(f"{sym.N} inputs, {len(table['W'])} words, {len(table['T'])} cut points")
