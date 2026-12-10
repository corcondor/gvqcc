"""Choose between two public-mask coordinates on the exact fda70a92 decoder."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np

from audit_basis import PIN, load_baseline
from coin_check import check as check_coins


HERE = Path(__file__).resolve().parent
WORK = HERE.parent
BEGIN, END = 2842069, 112471992
OP_LIMIT = 1 << 28
BIT_LIMIT = 699050
KEYS = ("input_sha256", "raw_phase_bits", "error_bits", "value_bits", "mask", "ancilla", "quantum_sha256")
CHUNK = 1 << 20


def column(pointer, count, ctype):
    return np.ctypeslib.as_array((ctype * int(count)).from_address(int(pointer)))


class Projector:
    def __init__(self, tape, engine, *, nested_carry=False):
        self.lib = ct.CDLL(str(engine.resolve()))
        make_plan = self.lib.make_nested_plan if nested_carry else self.lib.make_plan
        make_plan.argtypes = [ct.c_void_p] * 3 + [ct.c_uint64, ct.c_uint32, ct.c_uint64, ct.c_uint64, ct.c_void_p]
        make_plan.restype = ct.c_void_p
        self.lib.plan_info.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_void_p]
        self.lib.free_plan.argtypes = [ct.c_void_p]
        public = np.zeros(tape.num_bits, dtype=np.uint8)
        self.public = [wire for addresses in tape.reg.values() for wire in addresses if wire < 0x80000000]
        public[self.public] = 1
        self.address = make_plan(tape.ops.ctypes.data, tape.operands[8].ctypes.data,
            tape.operands[9].ctypes.data, len(tape.ops), tape.num_bits, BEGIN, END, public.ctypes.data)
        if not self.address:
            raise ValueError("could not build the public-mask projection")
        sizes = (ct.c_uint64 * 7)()
        addresses = (ct.c_void_p * 4)()
        self.lib.plan_info(self.address, sizes, addresses)
        self.code = column(addresses[0], sizes[0], ct.c_uint8)
        self.target = column(addresses[1], sizes[1], ct.c_uint32)
        self.condition = column(addresses[2], sizes[2], ct.c_uint32)
        self.snapshot = column(addresses[3], sizes[3], ct.c_uint32)
        self.sort_ranges = ()
        if hasattr(self.lib, "plan_sort_ranges"):
            self.lib.plan_sort_ranges.argtypes = [ct.c_void_p, ct.c_void_p]
            self.lib.plan_sort_ranges.restype = ct.c_uint64
            address = ct.c_void_p()
            count = self.lib.plan_sort_ranges(self.address, ct.byref(address))
            self.sort_ranges = tuple(tuple(map(int, row))
                for row in column(address.value, 6*count, ct.c_uint64).reshape(-1, 6))
        self.stats = dict(ops=sizes[0], snapshot_bits=sizes[3], gray_ops_saved_per_projection=sizes[4],
                          phase_cells=sizes[5], fixed_measurement_slots=sizes[6])
        print("projection", json.dumps(self.stats), flush=True)

    def close(self):
        self.lib.free_plan(self.address)


def span(tape, begin, end, name, offsets, piece):
    planes = [tape.planes[tag][a:b] for tag, a, b in zip(range(1, 10), offsets[begin], offsets[end], strict=True)]
    return piece(name, tuple(planes), False)


def mapping(width, plane_arrays, public, start=0):
    used = np.zeros(width, dtype=np.bool_)
    used[public] = True
    for plane in plane_arrays:
        for offset in range(0, len(plane), CHUNK):
            used[plane[offset:offset+CHUNK] & 0x7fffffff] = True
    ids = np.flatnonzero(used)
    table = np.full(width, 0xffffffff, dtype=np.uint32)
    table[ids] = np.arange(start, start+len(ids), dtype=np.uint32)
    return table, start+len(ids)


def remap(words, table):
    for offset in range(0, len(words), CHUNK):
        p = words[offset:offset+CHUNK]
        p[:] = (p & np.uint32(0x80000000)) | table[p & np.uint32(0x7fffffff)]


def translated(piece, bit_map, cls):
    planes = list(piece.planes)
    for tag in (7, 8):
        planes[tag] = memoryview(bytearray(planes[tag]))
        remap(np.frombuffer(planes[tag], dtype="<u4"), bit_map)
    return cls(piece.name, tuple(planes), False)


class Chart:
    def __init__(self, mode, shift, masks, syndrome):
        from emit_selector import mul, linear
        from emit_three_exact import row_ops

        self.masks = masks
        alpha = [1]
        for _ in range(4094):
            alpha.append(mul(alpha[-1], 2))
        unit = tuple(1 << j for j in range(12))
        if mode == "frobenius":
            logs = {value: i for i, value in enumerate(alpha)}
            columns = tuple(alpha[64*logs[v] % 4095] for v in unit)
            rows = [sum(((v >> i) & 1) << j for j, v in enumerate(columns)) for i in range(12)]
            q = [(34 if swap else 33, s[a], s[b]) for s in syndrome for swap, a, b in row_ops(rows)]
            self.permutation = [(64*j) % 4095 for j in range(4095)]
            self.coefficients = [columns]*4095
        elif mode == "reciprocal":
            q = [(34, a, b) for j in range(35) for a, b in zip(syndrome[j], syndrome[69-j], strict=True)]
            self.permutation = [(-j) % 4095 for j in range(4095)]
            self.coefficients = [tuple(mul(alpha[(-71*j) % 4095], u) for u in unit) for j in range(4095)]
        else:
            q = [(kind, s[a], s[b]) for k, s in enumerate(syndrome, 1)
                 for kind, a, b in linear(alpha[(k*shift) % 4095])]
            self.permutation = [(j+shift) % 4095 for j in range(4095)]
            self.coefficients = [unit]*4095
        self.quantum = q
        self.mask_gates = []
        for j, coefficients in enumerate(self.coefficients):
            if coefficients != unit:
                self.mask_gates.extend((swap, masks[j][a], masks[j][b]) for swap, a, b in row_ops(coefficients))

    def prepare(self, ops, target_masks):
        for a, j in enumerate(self.permutation):
            for c, row in enumerate(self.coefficients[a]):
                while row:
                    bit = (row & -row).bit_length()-1
                    ops.cx(self.masks[a][bit], target_masks[j][c])
                    row &= row-1

    def transform(self, ops, scratch, reverse=False):
        def basis(gates):
            for swap, a, b in gates:
                if swap:
                    ops.swap(a,b)
                else:
                    ops.cx(a,b)

        if not reverse:
            for kind, a, b in self.quantum:
                ops.op(kind, a, b)
            basis(self.mask_gates)
        visited = set()
        for j in range(4095):
            if j in visited:
                continue
            indices = []
            v = j
            while v not in visited:
                visited.add(v)
                indices.append(v)
                v = self.permutation[v]
            if len(indices) == 1:
                continue
            if reverse:
                indices.reverse()
            for k in range(12):
                wires = [self.masks[index][k] for index in indices]
                ops.set(scratch)
                ops.cx(wires[-1], scratch)
                for a, b in reversed(list(zip(wires, wires[1:]))):
                    ops.set(b)
                    ops.cx(a, b)
                ops.set(wires[0])
                ops.cx(scratch, wires[0])
                ops.set(scratch)
        if reverse:
            basis(reversed(self.mask_gates))
            for kind, a, b in reversed(self.quantum):
                ops.op(kind, a, b)


def assemble(tape, projection, shift, mode, shared=None):
    from replay659 import Circuit, Ops, Piece, small
    from emit_three_exact import compare

    offsets = tape.geometry([BEGIN, END, len(tape.ops)])
    initial = span(tape, 0, BEGIN, "initial", offsets, Piece)
    decoder = span(tape, END, len(tape.ops), "decoder", offsets, Piece)
    source_columns = (np.frombuffer(plane, dtype="<u4")
                      for part in (initial, decoder) for plane in part.planes[7:])
    body_map, work_start = mapping(tape.num_bits, source_columns, np.r_[projection.public, projection.snapshot])
    snapshot_count = len(projection.snapshot)
    project_map, private_end = mapping(tape.num_bits+12+snapshot_count, (projection.target, projection.condition),
                                       projection.public, start=work_start)
    count_begin = int(project_map[tape.num_bits])
    if not np.array_equal(project_map[tape.num_bits:tape.num_bits+12], np.arange(count_begin, count_begin+12)):
        raise ValueError("price estimate register is not dense")
    snapshots = list(map(int, project_map[tape.num_bits+12:]))
    original_snapshots = list(map(int, body_map[projection.snapshot]))
    public_words = [tape.reg[f"E{i}"] for i in range(4095)]
    masks = [[int(body_map[i]) for i in word] for word in public_words]
    project_masks = [[int(project_map[i]) for i in word] for word in public_words]
    syndrome = [[i & 0x7fffffff for i in tape.reg[f"S{k}"]] for k in range(70)]
    chart = Chart(mode, shift, masks, syndrome)
    best_count = private_end
    cache = best_count+12
    winner, equal, diff, scratch = range(cache+snapshot_count, cache+snapshot_count+4)
    width = scratch + 1
    remap(projection.target, project_map)
    remap(projection.condition, project_map)
    empty = memoryview(b"")
    seam = Piece("seam", (memoryview(projection.code), *((empty,)*6), memoryview(projection.target).cast("B"),
                          memoryview(projection.condition).cast("B")), True)

    def prepare(clear=False):
        ops = Ops()
        if clear:
            for i in range(work_start, private_end):
                ops.set(i)
            chart.prepare(ops, project_masks)
        else:
            for old, new in zip(masks, project_masks, strict=True):
                for a, b in zip(old, new, strict=True):
                    ops.cx(a, b)
        return ops

    def save_first(ops):
        for j in range(12):
            ops.cx(count_begin+j, best_count+j)
        for j, src in enumerate(snapshots):
            ops.cx(src, cache+j)

    first = prepare()
    freeze = Ops()
    save_first(freeze)
    choose = Ops()
    compare(choose, best_count, count_begin, winner, equal, diff)
    choose.push(winner)
    for j, src in enumerate(snapshots):
        choose.set(cache+j)
        choose.cx(src, cache+j)
    chart.transform(choose, scratch)
    choose.pop()
    restore_cache = Ops()
    for j, target in enumerate(original_snapshots):
        restore_cache.set(target)
        restore_cache.cx(cache+j, target)
    restore_frame = Ops()
    restore_frame.push(winner)
    chart.transform(restore_frame, scratch, reverse=True)
    restore_frame.pop()
    restore_frame.set(winner)

    parts = [small("input-a", first), seam, small("save-a", freeze), small("input-b", prepare(True)),
             seam, small("choose", choose, False), translated(initial, body_map, Piece),
             small("cache", restore_cache, False), translated(decoder, body_map, Piece),
             small("restore", restore_frame, False)]
    # In the decoder the original guard from the initial piece is still in scope.
    # The cache piece runs in the quantum simulator to keep that guard.
    result = Circuit(tape, parts, {}, width, body_map)
    if len(result) > OP_LIMIT or result.num_bits > BIT_LIMIT or result.num_qubits != 900:
        raise ValueError(f"invalid submission resources: {len(result)} instructions, {result.num_bits} bits")
    if shared is not None:
        shared.update(count_begin=count_begin, best_count=best_count, snapshots=snapshots, cache=cache,
                      winner=winner, equal=equal, diff=diff, scratch=scratch, work_start=work_start,
                      private_end=private_end, masks=masks, project_masks=project_masks,
                      syndrome=syndrome, second_chart=chart)
    return result


def evaluate(circuit, runtime, panel, m, workers):
    syndrome, mask, scratch = m.official.validate_registers(circuit, m.SPEC)
    wires = m.km.array(syndrome), m.km.array(mask), scratch
    def replay(task):
        label, vectors, seed = task
        row = m.raw_batch(runtime, circuit, wires, *vectors, seed, capture_state=True)
        return label | {"measurement_seed": str(seed)} | row
    with ThreadPoolExecutor(max_workers=workers) as executor:
        return list(executor.map(replay, panel))


def compare_official_failures(folder, digest, baseline, candidate, args, m, runtime):
    receipt = json.loads((folder / "official.json").read_text(encoding="utf-8"))
    if len(receipt) != 2 or any(row["sha256"] != digest for row in receipt):
        raise ValueError("official replay receipts do not match the candidate")
    tasks = []
    for name in ("default", "notebook"):
        for line in (folder / f"{name}.jsonl").read_text(encoding="utf-8").splitlines():
            row = json.loads(line)
            if row["value"] or row["phase"]:
                tasks.append((dict(salt=name, start=row["start"], sample_seed=row["sample_seed"],
                                   official_value=row["value"], official_phase=row["phase"], official_paid=row["paid"]),
                              m.ordinary(int(row["sample_seed"])), int(row["measurement_seed"])))
    old = evaluate(baseline, runtime(args.stock_engine, baseline, scored_only=False, fuse_gray=False), tasks, m, args.workers)
    new = evaluate(candidate, runtime(args.stock_engine, candidate, scored_only=False, fuse_gray=False), tasks, m, args.workers)
    rows = []
    for before, after in zip(old, new, strict=True):
        if any(after[key] != after[f"official_{key}"] for key in ("value", "phase", "paid")):
            raise ValueError("unfused witness did not reproduce the official outcome")
        earlier = m.unpack_hex(before["error_bits"])
        latest = m.unpack_hex(after["error_bits"])
        rows.append(dict(salt=after["salt"], start=after["start"], sample_seed=after["sample_seed"],
                         measurement_seed=after["measurement_seed"],
                         old_lanes=np.flatnonzero(earlier).tolist(), new_lanes=np.flatnonzero(latest).tolist(),
                         introduced=np.flatnonzero(latest & ~earlier).tolist(),
                         old_value=before["value"], new_value=after["value"],
                         old_phase=before["phase"], new_phase=after["phase"],
                         old_paid=before["paid"], new_paid=after["paid"]))
    m.json_write(args.out / "official-failure-pairs.json", dict(baseline=PIN, candidate=digest, batches=rows))
    print("same-seed official failures", json.dumps(rows), flush=True)


def main(args):
    coin_receipt = check_coins(args.stock_engine, args.engine)
    print("measurement RNG matched", coin_receipt, flush=True)
    tape, _ = load_baseline(args.project)
    tape.h, tape.m = tape.header[1:], tape.source
    sys.path[:0] = [str(WORK / "dqi-315072/rebase"), str(WORK / "dqi-315072")]
    from replay659 import Circuit, FoldedRuntime, Piece, official_both, tape_digest
    from port_ledger import comparisons
    import measure_port
    import measure

    if version("kickmix") != "1.0.0" or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("verifier or KickMix changed")
    args.out.mkdir(parents=True, exist_ok=True)
    if args.witnesses:
        measure_port.OLD_PAIRS = args.witnesses
    whole = Piece("baseline", tuple(tape.planes[j] for j in range(1,10)), False)
    baseline = Circuit(tape, [whole], {}, tape.num_bits)
    projection = Projector(tape, args.projector)
    try:
        study = assemble(tape, projection, args.shift, args.mode)
        if baseline.counts.num_toffoli_like != study.counts.num_toffoli_like:
            raise ValueError("the physical decoder's static paid count changed")
        digest = tape_digest(study, tape)
        build = dict(sha256=digest, parent_sha256=PIN, width=study.num_qubits, bits=study.num_bits, ops=len(study),
                     static_paid=study.counts.num_toffoli_like, shift=args.shift if args.mode == "shift" else None,
                     mode=args.mode, projection=projection.stats, measurement_rng=coin_receipt)
        measure.json_write(args.out / "build.json", build)
        print("full candidate", json.dumps(build), flush=True)
        if args.compare_reference:
            ref = [json.loads(line) for line in args.compare_reference.read_text(encoding="utf-8").splitlines()][:2]
            panel = [(dict(panel="reference ordinary", sample_seed=row["sample_seed"]),
                      measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"])) for row in ref]
            runtime = FoldedRuntime(args.engine, study, scored_only=True, fuse_gray=True)
            now = evaluate(study, runtime, panel, measure, args.workers)
            if len(ref) != 2 or any(a["input_sha256"] != b["input_sha256"] for a,b in zip(ref,now,strict=True)):
                raise ValueError("external reference inputs differ")
            rows = [dict(reference=a, candidate=b) for a,b in zip(ref,now,strict=True)]
            totals = [sum(r[key]["paid"] for r in rows)/512 for key in ("reference", "candidate")]
            measure.json_write(args.out / "matched-reference.json", dict(candidate=digest, reference_mean=totals[0],
                               candidate_mean=totals[1], shots=512, rows=rows))
            print("matched external reference", totals, flush=True)
            return
        if args.replay_failures:
            compare_official_failures(args.replay_failures, digest, baseline, study, args, measure, FoldedRuntime)
            return
        panel = list(comparisons())
        stock_engine = args.stock_engine
        reference = evaluate(baseline, FoldedRuntime(stock_engine, baseline, scored_only=False, fuse_gray=False),
                             panel, measure, min(4, args.workers))
        prior_path = args.project / "work/900q-score/reuse/ledger-native.json"
        prior = json.loads(prior_path.read_text(encoding="utf-8"))
        for captured, old in zip(reference, prior["results"], strict=True):
            if any(captured[k] != old["candidate"][k] for k in (*KEYS, "paid")):
                raise ValueError("reconstructed fda70a92 disagrees with its original Native receipt")
        print("verified baseline against all 2,048 prior Native outcomes", flush=True)
        runtime = FoldedRuntime(args.engine, study, scored_only=True, fuse_gray=True)
        candidate = evaluate(study, runtime, panel, measure, args.workers)
        check_indices = (0, len(panel)-2, len(panel)-1)
        stock_rows = evaluate(study, FoldedRuntime(stock_engine, study, scored_only=False, fuse_gray=False),
                              [panel[i] for i in check_indices], measure, min(3,args.workers))
        for i, row in zip(check_indices, stock_rows, strict=True):
            if any(row[k] != candidate[i][k] for k in (*KEYS, "paid")):
                raise ValueError("unfused candidate replay disagrees")
        measure.json_write(args.out / "paired-unfused.json", stock_rows)
        rows = []
        for old, new in zip(reference, candidate, strict=True):
            if any(old[k] != new[k] for k in ("measurement_seed", "input_sha256")):
                raise ValueError("mismatched input or measurement seed")
            new_errors = np.flatnonzero(measure.unpack_hex(new["error_bits"]) & ~measure.unpack_hex(old["error_bits"]))
            rows.append(dict(label=old["panel"], before=old, after=new, new_errors=new_errors.tolist(),
                             equal={key: old[key] == new[key] for key in KEYS}))
        measure.json_write(args.out / "paired.json", rows)
        means = [sum(r[part]["paid"] for r in rows[:2])/512 for part in ("before", "after")]
        print("ordinary mean", means, "new failures", [len(r["new_errors"]) for r in rows], flush=True)
        if means[1] >= means[0] or any(r["new_errors"] or r["after"]["mask"] for r in rows):
            print("candidate did not meet the paired gate", flush=True)
            return
        if args.output:
            if tape_digest(study, tape, args.output) != digest:
                raise ValueError("the saved KMB differs from the measured circuit")
        if args.official:
            official_both(runtime, study, digest, args.out, args.workers, ("", "notebook-verification"), paid_limit=None)
    finally:
        projection.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--projector", type=Path, default=HERE / "project_mask.dll")
    parser.add_argument("--engine", type=Path, default=HERE / "native_fda_gray.dll")
    parser.add_argument("--stock-engine", type=Path, default=WORK / "dqi-315072/native_gray.dll")
    parser.add_argument("--shift", type=int, choices=range(0,4095), metavar="0..4094", default=1)
    parser.add_argument("--mode", choices=("shift", "frobenius", "reciprocal"), default="shift")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--official", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--witnesses", type=Path)
    parser.add_argument("--replay-failures", type=Path)
    parser.add_argument("--compare-reference", type=Path)
    main(parser.parse_args())
