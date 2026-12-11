"""Emit complete 900Q circuits with a shorter projected phase predicate."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
import hashlib
from importlib.metadata import version
import json
import mmap
from pathlib import Path
import re
import struct
import sys
from types import SimpleNamespace
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import zstandard as zstd

import compact659
from audit_basis import Tape


HERE = Path(__file__).resolve().parent
PARENT = "7c92559ac62607158deeb4c92766d4eaf6bb28001fa8a74f1c5bda6abdc986bd"
PARENT_BYTES = 2_178_979_272
BOUNDARIES = (
    (35092299, 35092438, 22, (103, 131, 210, 217, 280, 328, 347, 359)),
    (35144123, 35144250, 21, (103, 131, 210, 217, 277, 280, 328, 347, 359)),
    (36504629, 36504768, 22, (63, 112, 115, 179, 189, 243, 379, 837)),
    (36556973, 36557100, 21, (63, 112, 115, 179, 189, 243, 328, 379, 837)),
    (42449256, 42449395, 22, (44, 78, 131, 163, 168, 328, 359, 379)),
    (42502269, 42502396, 21, (44, 78, 131, 163, 168, 328, 347, 359, 379)),
)


@cache
def schedule(degree, available, phase):
    direct = 3 if phase else 2
    if degree <= direct:
        paid = int(degree == direct)
        return Fraction(paid), paid, 0, 0
    if not available:
        return Fraction(100000), 100000, 100000, 0
    choices = []
    for used in range(2, degree):
        left = schedule(used, available - 1, False)
        right = schedule(degree - used + 1, available - 1, phase)
        uncompute = schedule(used, available, True)
        choices.append((left[0] + right[0] + uncompute[0] / 2,
                        left[1] + right[1] + uncompute[1],
                        left[2] + right[2] + uncompute[2] + 1, used))
    return min(choices)


def signed_phase(ops, controls, scratch, fresh_bit):
    def emit(inputs, available, target=None, when=None):
        _, _, _, split = schedule(len(inputs), len(available), target is None)
        if not split:
            if target is None:
                raw = {2: 32, 3: 48}[len(inputs)]
                ops.op(raw | (128 if when is not None else 0), *inputs, c=when or 0)
            else:
                ops.op(49, *inputs, target)
            return
        if when is not None:
            ops.push(when)
        saved = available[0]
        emit(inputs[:split], available[1:], saved)
        emit((saved,) + inputs[split:], available[1:], target)
        coin = next(fresh_bit)
        ops.op(80, saved, m=coin)
        emit(inputs[:split], available, when=coin)
        ops.set(coin)
        if when is not None:
            ops.pop()

    for control in controls:
        ops.op(17, control)
    emit(controls, scratch)
    for control in reversed(controls):
        ops.op(17, control)


def certify_phase(gates, controls, scratch):
    """Check the exact Boolean phase and zero work for arbitrary input and coins."""
    one = {0}
    q = {wire: {1 << i} for i, wire in enumerate(controls)}
    q.update((wire, set()) for wire in scratch)
    phase = set()
    classical = {}
    variables = len(controls)
    scopes = [one]

    def independent():
        nonlocal variables
        result = {1 << variables}
        variables += 1
        return result

    def multiply(*factors):
        result = one
        for factor in factors:
            terms = set()
            for a in result:
                for b in factor:
                    terms ^= {a | b}
            result = terms
        return result

    def bit_value(bit):
        if bit not in classical:
            classical[bit] = independent()
        return classical[bit]

    for raw, a, b, t, bit, cond in gates:
        active = scopes[-1]
        if raw & 128:
            active = multiply(active, bit_value(cond))
        op = raw & 127
        if raw == 129:
            scopes.append(active)
        elif raw == 1:
            scopes.pop()
        elif op == 49:
            q[t] = q[t] ^ multiply(active, q[a], q[b])
        elif op == 48:
            phase ^= multiply(active, q[a], q[b], q[t])
        elif op == 32:
            phase ^= multiply(active, q[a], q[b])
        elif op in (18, 80):
            coin = independent()
            phase ^= multiply(active, coin, q[a])
            q[a] = q[a] ^ multiply(active, q[a])
            if op == 80:
                classical[bit] = bit_value(bit) ^ multiply(active, bit_value(bit) ^ coin)
        elif op == 64:
            classical[bit] = bit_value(bit) ^ multiply(active, bit_value(bit))
        else:
            raise ValueError(f"unexpected phase macro operation {raw}")
    if (len(scopes) != 1 or phase != {(1 << len(controls)) - 1} or
        any(q[w] != {1 << i} for i, w in enumerate(controls)) or any(q[w] for w in scratch)):
        raise ValueError("symbolic phase or zero-work certificate failed")


def read_rows(tape, begin, end, geometry):
    cursors = {tag: geometry[begin][tag - 1] // 4 for tag in range(2, 10)}
    for code in map(int, tape.ops[begin:end]):
        tags = [(), (7,), (5, 6), (2, 3, 4)][code >> 4 & 3]
        ac, bc, tc, bit, cond = [0] * 5
        q = tuple(int(tape.operands[tag][cursors[tag]]) for tag in tags)
        for tag in tags:
            cursors[tag] += 1
        ac, bc, tc = (q + (0, 0, 0))[:3]
        if code & 64:
            bit = int(tape.operands[8][cursors[8]])
            cursors[8] += 1
        if code & 128:
            cond = int(tape.operands[9][cursors[9]])
            cursors[9] += 1
        yield code, ac, bc, tc, bit, cond


def bind(tape, decoder):
    first = next(start for tag, start, _ in tape.sections if tag == 1)
    signature = decoder.planes[1][:8192].tobytes()
    base = tape.source.find(signature, first, first + len(tape.ops)) - first
    if base < 0 or tape.planes[1][base:base + len(decoder.ops)] != decoder.planes[1]:
        raise ValueError("the decoder opcode lane differs from the pinned body")
    bounds = [(base + a, base + b, n, work) for a, b, n, work in BOUNDARIES]
    geometry = tape.geometry([base, base + len(decoder.ops), *(p for a, b, _, _ in bounds for p in (a, b))])
    for i in range(1, 8):
        if tape.planes[i][geometry[base][i - 1]:geometry[base + len(decoder.ops)][i - 1]] != decoder.planes[i]:
            raise ValueError("the quantum operand lane differs from the pinned body")
    return bounds, geometry


def read_shared_parent(path, log, *, expected_sha=PARENT, expected_bytes=PARENT_BYTES):
    """Read every byte for SHA-256 while keeping just one of the equal seam copies."""
    from replay659 import Circuit, Piece

    marks = re.findall(r"^seam (\d+) ([BE]) ([ \d]+)$", log.read_text(encoding="ascii"), re.M)
    if [(int(i), j) for i, j, _ in marks] != [(0, "B"), (0, "E"), (1, "B"), (1, "E")]:
        raise ValueError("missing pinned parent chart boundaries")
    columns = [[], [], [], [], []]
    boundaries = [(0,)*9] + [tuple(map(int, row.split())) for _, _, row in marks]
    sections = []
    registers = {}
    total = 0
    digest = hashlib.sha256()
    compare = bytearray(4 << 20)
    with path.open("rb") as compressed, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(compressed) as stream:
        def read_into(view):
            nonlocal total
            start = 0
            while start < len(view):
                count = stream.readinto(view[start:])
                if not count:
                    raise ValueError("truncated parent archive")
                digest.update(view[start:start+count])
                start += count
            total += start
        def read(n):
            result = bytearray(n)
            read_into(memoryview(result))
            return result
        metadata = read(104)
        header = struct.unpack_from("<16s4I9Q", metadata)
        if (header[1], header[2]) != (2, 900):
            raise ValueError("wrong parent circuit header")
        for expected in [0]*header[4] + list(range(1, 12)):
            tag, size = struct.unpack("<QQ", read(16))
            if tag != expected:
                raise ValueError("unexpected parent packet")
            sections.append((tag, len(metadata), size))
            if 1 <= tag <= 9:
                stops = [r[tag-1] for r in boundaries] + [size]
                for index, (lo, hi) in enumerate(zip(stops, stops[1:])):
                    if index == 3:
                        saved = columns[1][-1]
                        if hi-lo != len(saved):
                            raise ValueError("projector lengths differ")
                        for i in range(0, len(saved), len(compare)):
                            length = min(len(compare), len(saved)-i)
                            view = memoryview(compare)[:length]
                            read_into(view)
                            if saved[i:i+length] != view:
                                raise ValueError(f"projector byte differs in packet {tag}")
                        columns[index].append(saved)
                    else:
                        columns[index].append(memoryview(read(hi-lo)))
                continue
            data = read(size)
            if tag == 0:
                n, width = struct.unpack_from("<II", data)
                name = bytes(data[8:8+n]).decode()
                registers[name] = struct.unpack_from(f"<{width}I", data, 8+n)
            metadata.extend(data)
        if stream.read(1) or (expected_bytes is not None and total != expected_bytes) or digest.hexdigest() != expected_sha:
            raise ValueError("parent expanded bytes do not match the pinned SHA-256")
    alias = SimpleNamespace(h=header[1:], m=metadata, reg=registers, sections=sections)
    chart = Piece("seam", tuple(columns[1]), True)
    parent = Circuit(alias, [Piece("prefix", tuple(columns[0]), False), chart,
                       Piece("between charts", tuple(columns[2]), False), chart,
                       Piece("body", tuple(columns[4]), False)], {}, width=header[3])
    tail = Tape.__new__(Tape)
    tail.h, tail.header = header[1:], header
    tail.planes = dict(enumerate(columns[4], 1))
    tail.ops = np.frombuffer(tail.planes[1], dtype=np.uint8)
    tail.source = tail.planes[1].obj
    tail.operands = {i: np.frombuffer(tail.planes[i], dtype="<u4") for i in range(2, 10)}
    tail.sections = [(1, 0, len(tail.ops))]
    return tail, alias, parent


def verify_dead_coins(tape, bounds, geometry):
    coins = {}
    for begin, end, _, _ in bounds:
        for raw, _, _, _, bit, _ in read_rows(tape, begin, end, geometry):
            if raw == 80:
                coins.setdefault(bit, []).append((begin, end))
    lookup = np.zeros(tape.num_bits, dtype=np.bool_)
    lookup[list(coins)] = True
    start = bounds[0][0]
    rows = defaultdict(dict)
    cursor = {tag: geometry[start][tag - 1] // 4 for tag in (8, 9)}
    for base in range(start, len(tape.ops), 1 << 20):
        raw = tape.ops[base:base+(1 << 20)]
        for tag, flag in ((8, 64), (9, 128)):
            pcs = np.flatnonzero(raw & flag)
            ids = tape.operands[tag][cursor[tag]:cursor[tag]+len(pcs)] & 0x7fffffff
            for i in np.flatnonzero(lookup[ids]):
                rows[int(pcs[i]) + base][tag] = int(ids[i])
            cursor[tag] += len(pcs)
        for pc in np.flatnonzero((raw == 129) | (raw == 1)):
            rows[int(pc) + base][0] = True

    writes = defaultdict(list)
    scopes = []
    first_body = start - BOUNDARIES[0][0]
    for base in range(first_body, start, 1 << 20):
        raw = tape.ops[base:min(start, base+(1 << 20))]
        for pc in np.flatnonzero((raw == 129) | (raw == 1)):
            if raw[pc] == 129:
                scopes.append(int(pc) + base)
            else:
                scopes.pop()
    for pc, event in sorted(rows.items()):
        raw = int(tape.ops[pc])
        if raw == 1:
            scopes.pop()
            continue
        def check(bit):
            if any(low <= pc < high for low, high, _, _ in bounds):
                return
            last = next(((low, high) for low, high in reversed(coins[bit]) if high <= pc), None)
            if last is not None and not any(at >= last[1] and tuple(scopes[:len(scope)]) == scope
                                            for at, scope in writes[bit]):
                raise ValueError(f"measurement bit {bit} from {last} escapes its splice at {pc}")
        if 9 in event:
            check(event[9])
        if 8 in event:
            bit = event[8]
            if raw & 127 == 66:
                check(bit)
            if raw in (64, 65, 80) and not any(a <= pc < b for a, b in coins[bit]):
                writes[bit].append((pc, tuple(scopes)))
        if raw == 129:
            scopes.append(pc)
    if scopes:
        raise ValueError("unbalanced body scope in the measurement liveness check")


def circuit_with_projection(tape, alias, parent, decoder, degree, project_flag):
    from replay659 import Circuit, Ops, Piece, small

    bounds, geometry = bind(tape, decoder)
    verify_dead_coins(tape, bounds, geometry)
    last_piece = parent.pieces[-1]
    start = len(tape.ops) - last_piece.sizes[0]
    geometry.update(tape.geometry([start, len(tape.ops)]))
    fresh_index = tape.num_bits
    patches = []
    details = []
    for begin, end, old_degree, scratch in bounds:
        original = list(read_rows(tape, begin, end, geometry))
        signed = [row[1] for row in original[:old_degree]]
        if (len(set(signed)) != old_degree or set(signed) & set(scratch) or
            any(row[0] != 17 for row in original[:old_degree]) or
            original[-old_degree:] != list(reversed(original[:old_degree]))):
            raise ValueError("the signed conjunction differs from the pinned body")
        certify_phase(original[old_degree:-old_degree], signed, scratch)
        old_coins = {row[4] for row in original if row[0] == 80}
        old_resets = sum(row[0] in (18, 80) for row in original)
        if len(old_coins) != old_resets:
            raise ValueError("the original conjunction reuses a measurement destination")
        selected = min(degree, old_degree)
        _, _, measurements, _ = schedule(selected, len(scratch), True)
        if measurements > old_resets:
            raise ValueError("the new phase predicate would shift downstream measurements")
        emitted = Ops()
        signed_phase(emitted, tuple(signed[:selected]), scratch, iter(range(fresh_index, fresh_index + measurements)))
        fresh_index += measurements
        for _ in range(old_resets - measurements):
            emitted.op(18, scratch[0])
        replacement = small("signed phase", emitted, False)
        inner = Tape.__new__(Tape)
        inner.ops = np.frombuffer(replacement.planes[0], dtype=np.uint8)
        inner.operands = {i: np.frombuffer(replacement.planes[i-1], dtype="<u4") for i in range(2, 10)}
        stop = len(inner.ops) - (old_resets - measurements) - selected
        certify_phase(read_rows(inner, selected, stop, inner.geometry([selected])), signed[:selected], scratch)
        patches.append((begin, end, replacement))
        details.append(dict(begin=begin, end=end, old_degree=old_degree, new_degree=selected,
                            scratch=list(scratch), controls=signed, new_hmr=measurements, old_hmr=old_resets))

    if project_flag:
        from port_792 import Decoder, projection_edits

        body_start = bounds[0][0] - BOUNDARIES[0][0]
        body_end = body_start + len(decoder.ops)
        columns = [tape.planes[i][geometry[body_start][i-1]:geometry[body_end][i-1]] for i in range(1, 10)]
        original = Decoder(None, columns=tuple(columns))
        edits, note, _ = projection_edits(original, None, fresh_index, project_flag)
        patches.extend((body_start+edit.start, body_start+edit.stop,
                        Piece("flag projection", tuple(edit.columns.values()), False)) for edit in edits)
        fresh_index += 24
        details.append(note)
        geometry.update(tape.geometry([p for a, b, _ in patches for p in (a, b)]))

    def keep(a, b):
        return Piece("decoder", tuple(tape.planes[i][geometry[a][i-1]:geometry[b][i-1]]
                                      for i in range(1, 10)), False)

    pieces = parent.pieces[:-1]
    cursor = start
    for begin, end, replacement in sorted(patches):
        if begin < cursor:
            raise ValueError("overlapping phase predicate splices")
        pieces.extend((keep(cursor, begin), replacement))
        cursor = end
    pieces.append(keep(cursor, len(tape.ops)))
    return Circuit(alias, pieces, {}, width=fresh_index), details, patches, geometry


def save_delta(path, compressed_parent, parent, candidate, build, patches, geometry):
    from apply_delta import SPLICE, apply_delta

    sizes = {str(tag): sum(piece.sizes[tag-1] for piece in candidate.pieces) for tag in range(1, 10)}
    prefix = [sum(piece.sizes[tag] for piece in parent.pieces[:-1]) for tag in range(9)]
    with ZipFile(path, "x", compression=ZIP_DEFLATED) as archive:
        archive.writestr("manifest.json", json.dumps({**build, "classical_bits": candidate.num_bits,
                                                    "sizes": sizes}, indent=2) + "\n")
        for tag in range(9):
            with archive.open(f"plane-{tag+1}.bin", "w") as stream:
                for begin, end, replacement in sorted(patches):
                    data = replacement.planes[tag]
                    if geometry[begin][tag] == geometry[end][tag] and not data:
                        continue
                    stream.write(SPLICE.pack(prefix[tag] + geometry[begin][tag], prefix[tag] + geometry[end][tag], len(data)))
                    stream.write(data)
        archive.write(Path(sys.modules["apply_delta"].__file__), "apply_delta.py")
    with ZipFile(path) as archive, compressed_parent.open("rb") as packed:
        with zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(packed) as stream:
            if apply_delta(stream, lambda _: None, archive) != build["sha256"]:
                raise ValueError("independent delta reconstruction has a different SHA-256")


def audit_errors(args, parent, candidate, digest, measure, runtime_type):
    tasks = []
    for label, salt in (("default", ""), ("notebook", "notebook-verification")):
        originals = measure.read_lines(args.out / f"{label}.jsonl")
        observed = [(r["start"], int(r["sample_seed"]), int(r["measurement_seed"])) for r in originals]
        if observed != measure.seed_pairs(digest, salt):
            raise ValueError("official input or measurement seeds differ from the candidate")
        tasks.extend((label, row) for row in originals if row["value"] or row["phase"])
    fixtures = [(dict(salt=label, start=row["start"], sample_seed=row["sample_seed"]),
                 measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"])) for label, row in tasks]
    pairs = [compact659.evaluate(circuit, runtime_type(args.engine, circuit, scored_only=True,
                                fuse_gray=True, extra_seams=True), fixtures, measure, args.workers)
             for circuit in (parent, candidate)]
    receipts = []
    for (_, original), before, after in zip(tasks, *pairs, strict=True):
        if any(after[k] != original[k] for k in ("phase", "value", "paid")):
            raise ValueError("the full-circuit witness does not reproduce the official failure")
        old = int(before["error_bits"], 16)
        new = int(after["error_bits"], 16)
        receipts.append(dict(before=before, after=after, introduced=(new & ~old).bit_count(),
                             corrected=(old & ~new).bit_count()))
    measure.json_write(args.out / "official-error-pairs.json", receipts)


def main(args):
    project = args.project
    sys.path[:0] = [str(compact659.REPLAY), str(compact659.WORK / "dqi-315072"),
                   str(project / "work/900q-score/reuse"), str(project / "work/900q-score/base792"),
                   str(project / "work/900q-score/pr680"), str(project / "work/guarded-uncompute/prior")]
    import measure
    from replay659 import BODY_SHA, FoldedRuntime, official_both, sha, tape_digest

    if version("kickmix") != "1.0.0" or sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("the KickMix or official verifier version differs from the pinned evaluator")
    args.out.mkdir(parents=True, exist_ok=True)
    tape, alias, parent = read_shared_parent(args.parent, args.log)
    if tape_digest(parent, alias) != PARENT or sha(args.body) != BODY_SHA:
        raise ValueError("parent or compact decoder SHA-256 mismatch")
    with args.body.open("rb") as raw:
        part = mmap.mmap(raw.fileno(), 0, access=mmap.ACCESS_READ)
        body = Tape(part, len(part))
        circuit, sites, patches, geometry = circuit_with_projection(tape, alias, parent, body, args.degree, args.flag_width)
    digest = tape_digest(circuit, alias)
    if len(circuit) > compact659.OP_LIMIT or circuit.num_bits > compact659.BIT_LIMIT or circuit.num_qubits != 900:
        raise ValueError("the complete candidate exceeds the limits")
    build = dict(parent_sha256=PARENT, sha256=digest, width=900, instructions=len(circuit),
                 bits=circuit.num_bits, static_paid=circuit.counts.num_toffoli_like,
                 degree=args.degree, flag_width=args.flag_width, sites=sites)
    measure.json_write(args.out / "build.json", build)
    print("full KMB", digest, len(circuit), circuit.num_bits, circuit.counts.num_toffoli_like, flush=True)
    if args.archive:
        save_delta(args.archive, args.parent, parent, circuit, build, patches, geometry)
        print("full KMB independently rebuilt from delta", digest, flush=True)
    if args.audit_errors:
        audit_errors(args, parent, circuit, digest, measure, FoldedRuntime)
        print("compared official error batches with the parent", flush=True)
    if args.build_only:
        return

    with ZipFile(args.history) as history:
        previous = json.loads(history.read("receipts/paired_unfused.json"))
    inputs = [(dict(panel="315763 matched", sample_seed=str(row["sample_seed"])),
               measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"])) for row in previous]
    runtime = FoldedRuntime(args.engine, circuit, scored_only=True, fuse_gray=True, extra_seams=True)
    rows = compact659.evaluate(circuit, runtime, inputs, measure, args.workers)
    if any(row["input_sha256"] != past["after"]["input_sha256"] for row, past in zip(rows, previous, strict=True)):
        raise ValueError("paired input mismatch")
    raw_runtime = FoldedRuntime(args.stock, circuit, scored_only=False, fuse_gray=False)
    unfused = compact659.evaluate(circuit, raw_runtime, inputs[:1], measure, 1)
    if any(unfused[0][key] != rows[0][key] for key in (*compact659.KEYS, "paid")):
        raise ValueError("unfused Native and accelerated Native disagree")
    measure.json_write(args.out / "paired.json", dict(before=previous, after=rows, unfused=unfused))
    print("matched", sum(row["paid"] for row in rows)/1024,
          "value", sum(row["value"] for row in rows), "phase", sum(row["phase"] for row in rows), flush=True)

    if args.official:
        official_both(runtime, circuit, digest, args.out, args.workers, ("", "notebook-verification"), paid_limit=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "parent", "log", "body", "history", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--degree", type=int, choices=range(9, 23), default=18)
    parser.add_argument("--flag-width", type=int, choices=(0, 17, 18, 19, 20), default=0)
    parser.add_argument("--engine", type=Path, default=HERE / "native_multichart_gray.dll")
    parser.add_argument("--stock", type=Path, default=HERE.parent / "dqi-315072/native_gray.dll")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--official", action="store_true")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--build-only", action="store_true")
    parser.add_argument("--audit-errors", action="store_true")
    main(parser.parse_args())
