"""Native and independent serialized replay with per-shot inputs and results."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
from importlib.metadata import version
from pathlib import Path
from random import Random
from struct import Struct, unpack_from
from time import perf_counter
import gzip
import json
import mmap
import sys

import kickmix as km

from packed import BITS, EXP, SIZE, ORDER, examples, first_block, locator, pack, decode_records
from packed import forney, parity_dot, phase, syndrome, unpack


def check_classical(n, reps, seed, output):
    """Independent direct roots and mask phase from the generated locator."""
    rng = Random(seed)
    with output.open("w", encoding="ascii", newline="\n") as stream:
        for case, (kind, errors) in enumerate(examples(n, reps, seed)):
            raw = syndrome(n, errors)
            packed, budget, count, profile = pack(raw)
            p, numerator = decode_records(packed, budget, count)
            recovered_raw = unpack(packed, budget, count)
            full = kind != "random" or case % reps == 0
            decoded = dict(forney(p, numerator, range(4095) if full else errors))
            masks = [rng.randrange(SIZE) for _ in range(4095)]
            expected = phase(errors, masks)
            assert p == locator([EXP[i] for i in errors])
            assert decoded == errors and recovered_raw == raw
            assert phase(decoded, masks) == expected
            stream.write(json.dumps({"case": case, "kind": kind, "weight": len(errors),
                                     "errors": errors, "raw": raw, "profile": profile,
                                     "locator": p, "numerator": numerator, "mask_seed": seed,
                                     "phase": expected, "full_root_scan": full}) + "\n")


def batches_manifest(n, shots_per_weight, seed):
    cases = [(kind, len(errors), syndrome(n, errors), errors)
             for kind, errors in examples(n, shots_per_weight, seed)]
    rng = Random(seed ^ 0xB002)
    for _ in range(max(8, len(cases) // 6)):
        words = [rng.randrange(SIZE) for _ in range(2 * n)]
        gap = rng.randrange(n + 1)
        words[:gap] = [0] * gap
        cases.append(("off-promise", None, words, {}))
    for lane, (kind, weight, words, errors) in enumerate(cases):
        mask = [rng.randrange(SIZE) for _ in words]
        if lane % 7 == 0:
            mask = [0] * len(words)
            mask[rng.randrange(len(words))] = 1 << rng.randrange(BITS)
        front, degree = first_block(words)
        yield {"id": lane, "kind": kind, "weight": weight, "errors": errors, "raw": words,
               "mask": mask, "frontier": front, "d": degree,
               "coefficient_phase": sum(parity_dot(x, y) for x, y in zip(front, mask)) & 1}


def decoder_manifest(points, shots_per_weight, seed):
    rng = Random(seed ^ 0x82)
    for lane, (kind, errors) in enumerate(examples(2, shots_per_weight, seed)):
        masks = [rng.randrange(SIZE) if i < points else 0 for i in range(ORDER)]
        if lane % 5 == 0:
            masks = [0] * ORDER
            for i in errors:
                if i < points:
                    masks[i] = 1 << rng.randrange(BITS)
        words = syndrome(2, errors)
        yield {"id": lane, "kind": kind, "weight": len(errors), "errors": errors,
               "raw": words, "mask": masks, "coefficient_phase": phase(errors, masks)}


def encode(words, width, start, count, field=True):
    for i in range(count):
        coordinate, offset = divmod(i, BITS) if field else (i, 0)
        yield start(i), sum((words(j)[coordinate] >> offset & 1) << j for j in range(width))


def native(tape, rows, seed, phase_tape):
    c = km.Circuit.from_file(tape, format="kmb")
    sim = km.Simulator(len(rows), seed=seed, counting_operations=True, debug_print=False)
    sim.use_same_registers_as(c)
    num_data = BITS * len(rows[0]["raw"])
    mask_width = BITS * len(rows[0]["mask"]) if phase_tape else 0
    expected = "raw" if phase_tape else "frontier"
    for q, lane in encode(lambda j: rows[j]["raw"], len(rows), km.q, num_data):
        sim.write_across_shots(q, lane)
    if phase_tape:
        for b, lane in encode(lambda j: rows[j]["mask"], len(rows), km.b, mask_width):
            sim.write_across_shots(b, lane)
    sim.do(c)
    per_shot = [sim.operation_statistics(j).num_toffoli_like for j in range(len(rows))]
    result = [{"value": 0, "phase": 0, "scratch": 0, "mask": 0, "private": 0,
               "paid": per_shot[j]} for j in range(len(rows))]

    def compare(get, indices, qtype, make):
        mask = (1 << len(rows)) - 1
        for i in indices:
            actual = get(qtype(i), out=int)
            expect = make(i)
            for j in range(len(rows)):
                yield j, ((actual ^ expect) & mask) >> j & 1

    def values():
        return list(encode(lambda j: rows[j][expected], len(rows), int, num_data))

    ref = dict(values())
    for kind, stop, start, qtype, make in (
        ("value", num_data, 0, km.q, ref.__getitem__),
        ("scratch", c.num_qubits, num_data, km.q, lambda i: 0),
        ("mask", mask_width, 0, km.b,
         dict(encode(lambda j: rows[j]["mask"], len(rows), int, mask_width)).__getitem__),
        ("private", c.num_bits, mask_width, km.b, lambda i: 0),
    ):
        for lane, wrong in compare(sim.read_across_shots, range(start, stop), qtype, make):
            result[lane][kind] |= wrong
    ph = sim.read_phase_flipped_across_shots(out=int)
    for j, row in enumerate(rows):
        result[j]["phase"] = (ph >> j & 1) ^ (row["coefficient_phase"] if phase_tape else 0)
    if not phase_tape:
        sim.do(c)
        ref = dict(encode(lambda j: rows[j]["raw"], len(rows), int, num_data))
        for lane, wrong in compare(sim.read_across_shots, range(num_data), km.q, ref.__getitem__):
            result[lane]["restore"] = result[lane].get("restore", 0) | wrong
        for lane, wrong in compare(sim.read_across_shots, range(num_data, c.num_qubits), km.q, lambda i: 0):
            result[lane]["scratch"] |= wrong
        for lane, wrong in compare(sim.read_across_shots, range(c.num_bits), km.b, lambda i: 0):
            result[lane]["private"] |= wrong
        ph = sim.read_phase_flipped_across_shots(out=int)
        for j in range(len(rows)):
            result[j]["phase"] |= ph >> j & 1
    return result


def independent(path, rows, seed, phase_tape, erase_phase=False):
    """Read KMB v2 packets directly. Pack basis states into Python integers."""
    h = Struct("<16s4I9Q")
    k = len(rows)
    mask = (1 << k) - 1
    rng = Random(seed)
    n = len(rows[0]["raw"]) * BITS
    mask_width = BITS * len(rows[0]["mask"]) if phase_tape else 0
    with path.open("rb") as rf, mmap.mmap(rf.fileno(), 0, access=mmap.ACCESS_READ) as blob:
        magic, fmt, width, cbits, nregs, *_ = h.unpack_from(blob)
        assert magic.hex() == "d750c7d5c329d326e3cc9f6834f2b8bf" and fmt == 2
        offset = h.size
        for _ in range(nregs):
            kind, length = unpack_from("<QQ", blob, offset)
            assert kind == 0
            offset += 16 + length
        packets = {}
        for i in range(1, 12):
            kind, length = unpack_from("<QQ", blob, offset)
            assert kind == i and offset + 16 + length <= len(blob)
            packets[i] = (offset + 16, offset + 16 + length)
            offset += 16 + length
        assert offset == len(blob) and sys.byteorder == "little"
        ops = blob[slice(*packets[1])]
        view = memoryview(blob)
        args = [view[slice(*packets[i])].cast("I") for i in range(2, 10)]
        q = [0] * width
        b = [0] * cbits
        for j, lane in encode(lambda at: rows[at]["raw"], k, int, n):
            q[j] = lane
        if phase_tape:
            for j, lane in encode(lambda at: rows[at]["mask"], k, int, mask_width):
                b[j] = lane
        original_q, original_b = q.copy(), b.copy()
        phase_result, paid = 0, 0
        i3 = i2 = i1 = ic = it = 0
        try:
            for op in ops:
                condition = mask
                if op & 128:
                    condition = b[args[7][ic]]
                    ic += 1
                if op == 0x31:
                    q[args[2][i3]] ^= q[args[0][i3]] & q[args[1][i3]]
                    i3 += 1
                    paid += 1
                elif op == 0x21:
                    q[args[4][i2]] ^= q[args[3][i2]]
                    i2 += 1
                elif op == 0x22:
                    a, z = args[3][i2], args[4][i2]
                    q[a], q[z] = q[z], q[a]
                    i2 += 1
                elif op == 0xa0:
                    phase_result ^= condition & q[args[3][i2]] & q[args[4][i2]]
                    i2 += 1
                elif op == 0x11:
                    q[args[5][i1]] ^= mask
                    i1 += 1
                elif op == 0x90:
                    phase_result ^= condition & q[args[5][i1]]
                    i1 += 1
                elif op == 0x50:
                    a, z = args[5][i1], args[6][it]
                    measured = rng.getrandbits(k)
                    b[z] = measured
                    if not erase_phase:
                        phase_result ^= measured & q[a]
                    q[a] = 0
                    i1 += 1
                    it += 1
                elif op == 0x40:
                    b[args[6][it]] = 0
                    it += 1
                elif op == 0xc2:
                    b[args[6][it]] ^= condition
                    it += 1
                else:
                    raise ValueError(f"unexpected opcode {op:#x}")
            assert (i3, i3, i3, i2, i2, i1, it, ic) == tuple(map(len, args))
        finally:
            for arg in args:
                arg.release()
            view.release()
    expected_q = original_q if phase_tape else dict(encode(lambda at: rows[at]["frontier"], k, int, n))
    expected_phase = sum(row["coefficient_phase"] << j for j, row in enumerate(rows)) if phase_tape else 0
    diff = {"value": 0, "phase": phase_result ^ expected_phase, "scratch": 0, "mask": 0, "private": 0}
    for i in range(n):
        diff["value"] |= q[i] ^ expected_q[i]
    for value in q[n:]:
        diff["scratch"] |= value
    for i, (actual, original) in enumerate(zip(b, original_b)):
        diff["mask" if i < mask_width else "private"] |= actual ^ original
    return [{**{key: value >> j & 1 for key, value in diff.items()}, "paid": paid} for j in range(k)]


def run_one(path, raw, reps, seed, replay):
    row = json.loads(path.with_suffix(".json").read_text())
    with path.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == row["sha256"]
    rows = list(decoder_manifest(row["n_phase_points"], reps, seed) if row["mode"] == "decoder"
                else batches_manifest(row["n"], reps, seed))
    is_phase = row["mode"] in ("phase", "decoder")
    times = {}
    start = perf_counter()
    results = native(path, rows, seed + 1, is_phase)
    times["native_seconds"] = perf_counter() - start
    start = perf_counter()
    independent_results = independent(path, rows, seed + 2, is_phase) if replay else None
    if replay:
        times["independent_seconds"] = perf_counter() - start
    counts = Counter()

    def count(result, prefix):
        for key, value in result.items():
            if key == "paid":
                assert value == row["paid"]
            else:
                counts[prefix + key] += value

    # Stable gzip so the raw receipt can be hashed and reproduced.
    with raw.open("wb") as receipt, gzip.GzipFile(filename="", fileobj=receipt, mode="wb", mtime=0) as compressed:
        for j, example in enumerate(rows):
            count(results[j], "native_")
            second = independent_results[j] if replay else None
            if second is not None:
                count(second, "independent_")
            record = {**example, "native": results[j], "independent": second,
                      "measurement_seed_native": seed + 1, "measurement_seed_independent": seed + 2}
            compressed.write((json.dumps(record, separators=(",", ":")) + "\n").encode("ascii"))
    return {**row, **times, "case_seed": seed, "shots": len(rows),
            "legal": sum(x["weight"] is not None for x in rows),
            "off_promise": sum(x["weight"] is None for x in rows),
            "error_counts": dict(counts), "native_distribution": version("kickmix")}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("tapes", type=Path, nargs="*")
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--reps", type=int, default=8)
    cli.add_argument("--seed", type=int, default=20261211)
    cli.add_argument("--classical", type=int, help="run full-rank CPU oracle for this n")
    cli.add_argument("--native-only", action="store_true")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.classical:
        check_classical(args.classical, args.reps, args.seed, args.out / f"all-n{args.classical}.jsonl")
    for path in args.tapes:
        result = run_one(path, args.out / (path.stem + ".jsonl.gz"), args.reps, args.seed, not args.native_only)
        (args.out / (path.stem + "-replay.json")).write_text(json.dumps(result, indent=2) + "\n")
        print(path.name, result["shots"], result["paid"], result["error_counts"], flush=True)
        if any(result["error_counts"].values()):
            raise SystemExit(1)


if __name__ == "__main__":
    main()
