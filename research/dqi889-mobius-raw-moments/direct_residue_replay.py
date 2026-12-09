#!/usr/bin/env python3
"""Generate and replay the raw-to-phase KMB with bounded disk and memory."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import ExitStack
from hashlib import file_digest, sha256
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfileobj, disk_usage
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

import kickmix as km
import numpy as np
import zstandard as zstd

from cartier_raw_abi import inverse_series, moments, direct_phase
from fused_pade_replay import COLHEAD, MAGIC, REGISTERS, fixture_panel, packet, to_bits
from streamed_cyclic_phase import EXP, N, inv, mul

ROOT = Path(__file__).resolve().parent
WIDTH = 889
MASK = 12 * N
CLASSICAL = MASK + 13


def sha256_file(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def quotient_chart(raw):
    """Ordinary continued fraction, with unit numerators and nonmonic quotients."""
    remaining = list(raw)
    qs = []
    paired = []
    while any(remaining):
        k = next(j for j, v in enumerate(remaining, 1) if v)
        if 2*k > len(remaining):
            raise ValueError("input is outside the supported Padé chart")
        reciprocated = inv(remaining[k-1])
        unit = [mul(v, reciprocated) for v in remaining[k-1:]]
        h = [mul(v, reciprocated) for v in inverse_series(unit, len(unit))]
        q = h[:k+1][::-1]
        qs.append(q)
        for j, coefficient in enumerate(q[:-1]):
            paired.extend([q[-1] if j==k-1 else 0, coefficient])
        remaining = h[k+1:]
    return qs, paired + [0] * (len(raw) - len(paired))


def phase_symbol(qs, point):
    """Use only the current row and its Wronskian at one public point."""
    a, b, wronskian = 0, 1, 0
    for q in qs:
        value = derivative = 0
        for c in reversed(q):
            derivative = value ^ mul(point, derivative)
            value = c ^ mul(point, value)
        wronskian ^= mul(derivative, mul(b, b))
        a, b = b, a ^ mul(value,b)
    if b:
        return 0
    assert wronskian and point
    return inv(mul(wronskian,point))


def all_fixtures():
    rows = fixture_panel()
    data = json.loads((ROOT/"cartier_abi_receipt.json").read_text(encoding="utf-8"))
    witness = data["counterexamples"]["same_frontier_nonlinear_s71_mask"]
    first, second = (witness[key] for key in ("support_a","support_b"))
    first_map, second_map = dict(first), dict(second)
    pos = min(j for j in first_map.keys() | second_map.keys()
              if first_map.get(j,0) != second_map.get(j,0))
    value = first_map.get(pos,0) ^ second_map.get(pos,0)
    mask = [0]*N
    mask[pos] = value & -value
    extra = [(f"rank-one-pair-{'AB'[i]}-distinguishing-mask", 35, moments(s), mask,
              direct_phase(s,mask)) for i,s in enumerate((first,second))]
    assert extra[0][-1] != extra[1][-1]
    return rows + extra, pos


def encode_header(sizes):
    q3,q2,q1,b1,conditional = (sizes[i]//4 for i in (1,4,6,7,8))
    return MAGIC + struct.pack(
        "<4I9Q",2,WIDTH,CLASSICAL,70+N,sizes[0],q3,q2,q1,b1,conditional,0,0,0
    ) + REGISTERS


FOOTER = packet(10,0) + packet(11,8) + bytes(8)


def as_kmb(planes):
    sizes = [len(p) for p in planes]
    parts = [encode_header(sizes)]
    for i,p in enumerate(planes):
        parts.extend((packet(i+1,sizes[i]),p))
    return b"".join(parts) + FOOTER


def reverse(planes):
    return [planes[0][::-1]] + [np.frombuffer(p,dtype="<u4")[::-1].tobytes() for p in planes[1:]]


class Builder:
    def __init__(self, executable):
        self.exe = executable

    def __enter__(self):
        self.process = subprocess.Popen([str(self.exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        return self

    def __exit__(self, typ, exc, tb):
        self.process.stdin.close()
        self.process.stdout.close()
        code = self.process.wait()
        if code and exc is None:
            raise RuntimeError(f"builder exited with {code}")

    def planes(self, stage, index):
        self.process.stdin.write(f"{stage} {index}\n".encode("ascii"))
        self.process.stdin.flush()
        header = self.process.stdout.read(COLHEAD.size)
        if len(header)!=COLHEAD.size:
            raise EOFError(f"partial builder header at {stage} {index}")
        planes = [self.process.stdout.read(s) for s in COLHEAD.unpack(header)]
        if tuple(map(len,planes))!=COLHEAD.unpack(header):
            raise EOFError(f"partial builder payload at {stage} {index}")
        return planes


class Assemble:
    """Keep each physical column compressed, then join exact v2 KMB byte order."""
    def __init__(self, out, artifact):
        self.out = out
        self.artifact = artifact
        self.paths = [[] for _ in range(9)]
        self.sizes = [0]*9
        self.streams = None
        self.shards = 0
        self.segments = 0

    def __enter__(self):
        return self

    def open_shard(self):
        self.files = ExitStack()
        self.streams = []
        for i, members in enumerate(self.paths):
            path = self.out/f".direct-plane-{self.shards}-{i}.zst"
            members.append(path)
            file = self.files.enter_context(path.open("wb"))
            stream = zstd.ZstdCompressor(level=4).stream_writer(file,closefd=False)
            self.streams.append(self.files.enter_context(stream))
        self.shards+=1

    def write(self, planes):
        if self.streams is None:
            self.open_shard()
        for i,p in enumerate(planes):
            self.streams[i].write(p)
            self.sizes[i]+=len(p)
        self.segments+=1
        if self.segments%256==0:
            self.files.close()
            self.streams = None

    def __exit__(self, typ, exc, tb):
        if self.streams is not None:
            self.files.close()
        if exc is not None:
            for members in self.paths:
                for path in members:
                    path.unlink(missing_ok=True)

    def finish(self):
        prefix = encode_header(self.sizes)
        digest = sha256()
        total = 0
        c = zstd.ZstdCompressor(level=4)
        with self.artifact.open("wb") as out:
            def put(data):
                nonlocal total
                total+=len(data)
                digest.update(data)
                out.write(c.compress(data))

            put(prefix)
            for i,members in enumerate(self.paths):
                put(packet(i+1,self.sizes[i]))
                for path in members:
                    with path.open("rb") as file:
                        with zstd.ZstdDecompressor().stream_reader(file,closefd=False) as plain:
                            while block:=plain.read(2**22):
                                total+=len(block)
                                digest.update(block)
                        file.seek(0)
                        copyfileobj(file,out,length=2**22)
                    path.unlink()
            put(FOOTER)
        packed = sha256_file(self.artifact)
        checked = sha256()
        nread = 0
        with self.artifact.open("rb") as file:
            with zstd.ZstdDecompressor().stream_reader(file,read_across_frames=True) as unpack:
                while block:=unpack.read(2**22):
                    checked.update(block)
                    nread+=len(block)
        assert checked.digest()==digest.digest() and total==nread
        return dict(raw_sha256=digest.hexdigest(),compressed_sha256=packed,
                    raw_bytes=total,compressed_bytes=self.artifact.stat().st_size,
                    operations=self.sizes[0], column_bytes=self.sizes,
                    paid=self.sizes[1]//4, qubits=WIDTH, classical_bits=CLASSICAL)


def run(args):
    rows, witness_point = all_fixtures()
    qs, pairs = zip(*(quotient_chart(row[2]) for row in rows))
    assert all(sum(len(q)-1 for q in local)==row[1] for local,row in zip(qs,rows))
    sy = to_bits([row[2] for row in rows])
    masks = to_bits([row[3] for row in rows])
    target = np.array([row[4] for row in rows],dtype=np.bool_)
    checkpoints = Counter()
    total = defaultdict(lambda: [0,0,0])
    hist = Counter()
    chain = sha256()
    sim = km.Simulator(batch_size=len(rows),counting_operations=True,seed=args.seed)
    q = km.array([km.q(j) for j in range(840)])
    scratch = km.array([km.q(j) for j in range(840,WIDTH)])
    c = km.array([km.b(j) for j in range(MASK)])
    private = km.array([km.b(j) for j in range(MASK,CLASSICAL)])
    parity = np.zeros(len(rows),dtype=np.bool_)
    ordered = [0,1,31,2047,witness_point]
    points = sorted(set(ordered)) if args.smoke else range(N)

    def validate(got,expected,label):
        diff = (got^expected)
        if diff.any():
            first = int(np.flatnonzero(diff.reshape(-1,len(rows)).any(axis=0))[0])
            raise AssertionError((label,rows[first][0],np.flatnonzero(diff.reshape(-1,len(rows))[:,first])[:24].tolist()))

    def execute(planes, stage, asm):
        data = as_kmb(planes)
        physical_slice.write_bytes(data)
        circ = km.Circuit.from_file(str(physical_slice),format="kmb")
        assert (circ.num_qubits,circ.num_bits)==(WIDTH,CLASSICAL)
        if not total:
            sim.use_same_registers_as(circ)
            sim.write_across_shots(q,sy)
            sim.write_across_shots(c,masks)
        sim.do(circ)
        if asm is not None:
            asm.write(planes)
        chain.update(sha256(data).digest())
        total[stage][0]+=1
        total[stage][1]+=len(planes[0])
        total[stage][2]+=len(planes[1])//4
        if stage=="residue_phase":
            hist[len(planes[1])//4]+=1

    artifact = args.artifact.resolve() if args.artifact else None
    assembly_skip = None
    if artifact and disk_usage(args.out).free < 240 * 2**20:
        assembly_skip = "Insufficient free space for the compressed physical KMB and its column shards"
        print(assembly_skip,flush=True)
        artifact = None
    asm = Assemble(args.out,artifact) if artifact else None
    with ExitStack() as stack:
        physical_slice = Path(stack.enter_context(TemporaryDirectory(dir=args.out))) / "slice.kmb"
        gen = stack.enter_context(Builder(args.builder.resolve()))
        if asm:
            stack.enter_context(asm)
        for p in range(69):
            try:
                execute(gen.planes("extract",p),"raw_to_chart",asm)
            except Exception as exc:
                raise RuntimeError(f"forward pivot {p}") from exc
        execute(gen.planes("cursor",0),"raw_to_chart",asm)
        packed_bits = to_bits(pairs)
        validate(sim.read_across_shots(q),packed_bits,"unit-numerator quotient chart")
        assert not sim.read_across_shots(scratch).any()
        print("raw-to-chart paid",total["raw_to_chart"][2],flush=True)
        for i,j in enumerate(points,1):
            execute(gen.planes("point",j),"residue_phase",asm)
            check_point = args.smoke or i % 127 == 0 or i == len(points)
            if args.smoke or args.point_reference:
                for k,row in enumerate(rows):
                    residue = phase_symbol(qs[k],EXP[j])
                    parity[k] ^= bool((residue & row[3][j]).bit_count() & 1)
            if check_point:
                validate(sim.read_across_shots(q),packed_bits,f"chart restoration after E{j}")
                assert not sim.read_across_shots(scratch).any()
                assert not sim.read_across_shots(private).any()
                if args.smoke or args.point_reference:
                    validate(sim.read_phase_flipped_across_shots(),parity,f"phase after E{j}")
                checkpoints["point_cleanup_checks"]+=1
            if i%128==0 or i==len(points):
                print(f"public points {i}/{len(points)}, phase paid {total['residue_phase'][2]}",flush=True)
        execute(gen.planes("cursor",0),"chart_to_raw",asm)
        for p in reversed(range(69)):
            execute(reverse(gen.planes("extract",p)),"chart_to_raw",asm)
    if args.point_reference and not args.smoke:
        validate(parity,target,"independent direct-support oracle")
    want = parity if args.smoke else target
    errors = {
        "phase":int((sim.read_phase_flipped_across_shots()^want).sum()),
        "syndrome":int((sim.read_across_shots(q)^sy).any(axis=0).sum()),
        "workspace":int(sim.read_across_shots(scratch).any(axis=0).sum()),
        "public_mask":int((sim.read_across_shots(c)^masks).any(axis=0).sum()),
        "private_classical":int(sim.read_across_shots(private).any(axis=0).sum()),
    }
    paid = int(sim.operation_statistics().num_toffoli_like)
    static = sum(x[2] for x in total.values())
    assert not any(errors.values()) and paid==static*len(rows), (errors,paid,static,len(rows))
    receipt = dict(status="SMOKE_POINTS_ONLY" if args.smoke else "RESEARCH_ONLY",
                   input_sha256=sha256(sy.tobytes()+masks.tobytes()+want.tobytes()).hexdigest(),
                   num_points=len(points),smoke_points=list(points) if args.smoke else None,
                   seed=args.seed,qubits=WIDTH,classical_bits=CLASSICAL,
                   assembly_skipped_reason=assembly_skip,
                   data_qubits=840,scratch_qubits=49,official_salts=None,
                   builder_sha256=sha256_file(args.builder),
                   engine=dict(kickmix=version("kickmix"),numpy=np.__version__,
                               python=sys.version.split()[0],module_sha256=sha256_file(Path(km.__file__))),
                   errors=errors, shots=len(rows), native_total_paid=paid, paid_per_shot=static,
                   paid_limit=10000, meets_paid_limit=(not args.smoke and static<=10000),
                   segment_sha256_chain=chain.hexdigest(), checkpoints=dict(checkpoints),
                   phases_with_odd_parity=int(want.sum()),
                   point_paid_histogram=dict(hist),
                   stages={k:dict(zip(("segments","operations","paid"),v)) for k,v in total.items()},
                   cases=[dict(label=r[0],weight=r[1],quotient_degrees=[len(q)-1 for q in lq],
                               phase=int(ans))
                          for r,lq,ans in zip(rows,qs,want)])
    name = "direct_residue_smoke.json" if args.smoke else "direct_residue_native.json"
    path = args.out / name
    path.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(f"native paid per shot {static}, errors {errors}",flush=True)
    if asm:
        physical = asm.finish()
        assert physical["paid"]==static
        (args.out/"direct_residue_manifest.json").write_text(
            json.dumps({"native_segment_sha256_chain":chain.hexdigest(),"physical_kmb":physical},
                       indent=2)+"\n",encoding="utf-8")
        print(physical,flush=True)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--builder",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--artifact",type=Path)
    parser.add_argument("--smoke",action="store_true")
    parser.add_argument("--point-reference",action="store_true")
    parser.add_argument("--seed",type=int,default=812892)
    args = parser.parse_args()
    if args.smoke and args.artifact:
        parser.error("a partial smoke schedule cannot produce the full research artifact")
    args.out.mkdir(parents=True,exist_ok=True)
    run(args)
