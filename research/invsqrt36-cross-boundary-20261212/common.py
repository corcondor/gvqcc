"""Hash-pinned integration and verification for independent InvSqrt patches."""

from hashlib import sha256
import json
from pathlib import Path
import re
import sys

import kickmix

ROOT = Path(__file__).resolve().parent.parent
CSA = ROOT / "invsqrt36-expanded-windows-20261212"
FLEX = ROOT / "invsqrt36-free-intermediates-20261212"
sys.path.insert(0, str(CSA))

from build_csa import tape, sym
from expected import count
from native_kmb import NativeKMB


PARENT = CSA / "csa36.kmb"
PARENT_SHA = "736cc6ac2b8edaa389f9d52f0144d3ee6dc638adf2a4539a1b121a361b7cd60c"
PARENT_SCORE = 59851.018456151345
FLEX_KMB = FLEX / "flex36.kmb"
FLEX_SHA = "d47103f4fd86466759482723143242fc347696cb55ed0bc8663edf47d8bc84c8"
DONOR_SHA = "8cf79831ee51e2f84c7389dfce6d40499f1dc48ee63166455c2c8d386fc6fab0"


def pinned():
    return tape(PARENT, PARENT_SHA)


def write_json(path, report):
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")


def prove_window(rows, lo, hi, replacement, *, disjoint_repeats=False):
    """Compare all data and phase coefficients at the end of one edit."""
    start = sym.State()
    start.apply(rows[:lo])
    old, new = start.fork(), start.fork()
    old.apply(rows[lo:hi], edited=True)
    new.apply(replacement, edited=True)
    assert old.q == new.q and old.sign == new.sign
    assert old.rot == new.rot and old.stack == new.stack == start.stack
    if not disjoint_repeats:
        assert len(old.hmr) == len(set(old.hmr)) and len(new.hmr) == len(set(new.hmr))
    live_keys = set(re.findall(r"\bb\d+\b", " ".join(rows[hi:])))
    changed = {b for b in old.bits.keys() | new.bits.keys() if old.bits.get(b) != new.bits.get(b)}
    assert not (changed & live_keys)
    return {"all_inputs":sym.N, "all_measurement_histories":True, "matched_wires":len(new.q),
            "old_coin_variables":len(old.hmr), "new_coin_variables":len(new.hmr),
            "phase_polynomial_difference":0, "later_classical_references_changed":0}


def serialize(header, revised, original, out):
    assert [r for r in revised if r.startswith("Z_POW ")] == [
        r for r in original if r.startswith("Z_POW ")]
    kickmix.Circuit("\n".join(header + revised) + "\n").to_file(str(out),format="kmb")
    assert str(kickmix.Circuit.from_file(str(out))).splitlines() == header + revised
    assert dict(NativeKMB.read(out).sections)[10] == dict(NativeKMB.read(PARENT).sections)[10]
    stats = count(str(out))
    assert stats["qubits"] == 36 and stats["mean_rot"] == 33 and stats["mean_T"] == 5.5
    stats["reaction_depth"]=kickmix.Circuit.from_file(str(out)).reaction_depth()
    stats["expected_cost"]=PARENT_SCORE + 36 * (stats["mean_paid"]-1425.3125)
    return stats
