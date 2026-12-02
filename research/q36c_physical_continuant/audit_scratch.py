"""Audit conservative scratch availability on the original q36c KMB tape."""

import argparse
import collections
import hashlib
import json
import mmap
import struct


PARENT_SHA = "3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f"
QUBITS = 900
PREFIX = 89_000_000
EARLIER_CUT = 92_449_689
STAGE_STARTS = (92_623_529, 92_659_152, 92_698_058, 92_741_756, 92_792_125, 92_837_107)
END = 92_889_261  # Next block's first CCX, excluded.
OPERANDS = ((), (7,), (5, 6), (2, 3, 4))
OPCODES = (0, 1, 16, 17, 18, 32, 33, 34, 48, 49, 50, 64, 65, 66, 80)
U32 = struct.Struct("<I")


def locate_sections(tape):
    offsets = {}
    position = 104
    while position < len(tape):
        section, size = struct.unpack_from("<QQ", tape, position)
        position += 16
        offsets[section] = position
        position += size
    if position != len(tape):
        raise ValueError("invalid KMB section length")
    return offsets


def operand_cursors(tape, offsets, stop):
    counts = collections.Counter()
    encoded = [bytes((opcode + condition,)) for opcode in OPCODES for condition in (0, 128)]
    start = offsets[1]
    for i in range(0, stop, 1 << 20):
        chunk = tape[start + i : start + min(i + (1 << 20), stop)]
        for opcode in encoded:
            counts[opcode[0]] += chunk.count(opcode)
    if sum(counts.values()) != stop:
        raise ValueError("unknown opcode")

    cursors = offsets.copy()
    for opcode, count in counts.items():
        for section in OPERANDS[(opcode >> 4) & 3]:
            cursors[section] += count * U32.size
    return cursors, counts[129] - counts[1]


def apply_value_update(values, opcode, qubits, guarded):
    # Unknown constants are represented by -1. Uncertain guards join the
    # active and inactive versions of each affected wire.
    def set_value(wire, value):
        values[wire] = value if not guarded or values[wire] == value else -1

    if opcode in (18, 80):
        set_value(qubits[0], 0)
    elif opcode == 17:
        wire = qubits[0]
        set_value(wire, values[wire] ^ 1 if values[wire] >= 0 else -1)
    elif opcode in (33, 49):
        controls = [values[wire] for wire in qubits[:-1]]
        if 0 in controls:
            return
        wire = qubits[-1]
        known_toggle = all(control == 1 for control in controls)
        set_value(wire, values[wire] ^ 1 if known_toggle and values[wire] >= 0 else -1)
    elif opcode in (34, 50):
        control = values[qubits[0]] if opcode == 50 else 1
        if control == 0:
            return
        left, right = qubits[-2:]
        a, b = values[left], values[right]
        if control < 0 and a != b:
            a = b = -1
        set_value(left, b)
        set_value(right, a)


def audit(tape):
    offsets = locate_sections(tape)
    cursors, depth = operand_cursors(tape, offsets, PREFIX)
    starts = set(STAGE_STARTS)
    values = [-1] * QUBITS
    touched = set()
    entry_zeros = set()
    stage_touched = set()
    reports = []
    earlier_count = None

    def read_wire(section):
        wire = U32.unpack_from(tape, cursors[section])[0]
        cursors[section] += U32.size
        return wire

    for i, encoded in enumerate(tape[offsets[1] + PREFIX : offsets[1] + END], PREFIX):
        opcode = encoded & 127
        if i == EARLIER_CUT:
            earlier_count = values.count(0)
        if i in starts:
            if opcode != 49:
                raise ValueError(f"missing expected CCX at {i}")
            if reports:
                reports[-1]["untouched_until_next_stage"] = QUBITS - len(stage_touched)
            else:
                entry_zeros = {wire for wire, value in enumerate(values) if value == 0}
            stage_touched.clear()
            reports.append({
                "first_ccx": i,
                "known_zero_wires": values.count(0),
                "static_ccx": 0,
                "unguarded_ccx": 0,
            })

        if opcode == 1:
            depth += 1 if encoded & 128 else -1
            if depth < 0:
                raise ValueError("unbalanced scope")
            continue
        qubits = tuple(read_wire(section) for section in OPERANDS[(encoded >> 4) & 3])
        guarded = bool(depth or encoded & 128)
        if reports:
            stage_touched.update(qubits)
            touched.update(qubits)
            reports[-1]["static_ccx"] += int(opcode == 49)
            reports[-1]["unguarded_ccx"] += int(opcode == 49 and not guarded)
        apply_value_update(values, opcode, qubits, guarded)

    reports[-1]["untouched_until_next_stage"] = QUBITS - len(stage_touched)
    return {
        "parent_sha256": PARENT_SHA,
        "all_wires_assumed_unknown_at": PREFIX,
        "earlier_first_ccx": EARLIER_CUT,
        "earlier_known_zero_wires": earlier_count,
        "last_six_stages": reports,
        "last_six_interval": [STAGE_STARTS[0], END],
        "last_six_operand_untouched_wires": QUBITS - len(touched),
        "last_six_entry_zero_and_untouched_wires": len(entry_zeros - touched),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kmb", help="original q36c KMB, SHA-256 3fb3bafb…")
    args = parser.parse_args()
    with open(args.kmb, "rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != PARENT_SHA:
            raise ValueError("the file is not the pinned q36c donor")
        with mmap.mmap(source.fileno(), 0, access=mmap.ACCESS_READ) as tape:
            print(json.dumps(audit(tape), indent=2))


if __name__ == "__main__":
    main()
