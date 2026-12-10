#!/usr/bin/env python3
"""Connect the weighted quartic phase to the pinned 091097cf full KMB."""
from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from functools import cached_property
import ctypes as ct
import hashlib
from importlib.metadata import version
import json
import mmap
from pathlib import Path
from random import Random
import struct
import sys
from zipfile import ZipFile

import kickmix as km
import numpy as np
import zstandard as zstd

from cartier_raw_abi import direct_phase, moments
from cartier_tail_kmb import PhaseTape
from norm_quartic_replay import EXP, inv, mul

PIN = "091097cf3e3817009474ae3d5dbf742a3227e050d1deacef1a690989fa63fa6c"
MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
HEAD = struct.Struct("<16s4I9Q")
PACKET = struct.Struct("<QQ")
PLANES = struct.Struct("<9Q")
MASK = 4095 * 12
MEASUREMENT = 1230401
CHUNK = 4 << 20


def address(buf):
    return np.frombuffer(buf,dtype=np.uint8).ctypes.data if len(buf) else None


@dataclass
class Slice:
    name: str
    planes: list

    @property
    def sizes(self):
        return tuple(len(column) for column in self.planes)

    @cached_property
    def codes(self):
        raw = np.frombuffer(self.planes[0], dtype=np.uint8)
        result = Counter()
        balance = 0
        for start in range(0, len(raw), CHUNK):
            chunk = raw[start:start+CHUNK]
            bins = np.bincount(chunk, minlength=256)
            result.update({int(k): int(bins[k]) for k in np.flatnonzero(bins)})
            edges = chunk[(chunk == 0x81) | (chunk == 0x01)]
            if len(edges):
                levels = np.cumsum(np.where(edges == 0x81, 1, -1))
                if balance + levels.min() < 0:
                    raise ValueError(f"condition crosses slice {self.name}")
                balance += int(levels[-1])
        if balance:
            raise ValueError(f"condition crosses slice {self.name}")
        return result


def geometries(head):
    n, three, two, one, cb, cond, *_ = head
    return n, 4*three, 4*three, 4*three, 4*two, 4*two, 4*one, 4*cb, 4*cond


def read_parent(zip_path, layout):
    memcmp = ct.CDLL("msvcrt").memcmp
    memcmp.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_size_t]
    memcmp.restype = ct.c_int
    digest = hashlib.sha256()
    with ZipFile(zip_path) as archive, archive.open("dqi.kmb") as src:
        def read(n):
            value = src.read(n)
            if len(value) != n:
                raise EOFError("truncated parent KMB")
            digest.update(value)
            return value

        header = HEAD.unpack(read(HEAD.size))
        if header[:4] != (MAGIC, 2, 900, 317401) or any(header[-3:]):
            raise ValueError("unexpected highest-score DQI geometry")
        registers, meta = {}, bytearray()
        for _ in range(header[4]):
            prefix = read(PACKET.size)
            tag, size = PACKET.unpack(prefix)
            payload = read(size)
            chars, count = struct.unpack_from("<II", payload)
            if tag != 0 or size != 8+chars+4*count:
                raise ValueError("invalid register packet")
            name = payload[8:8+chars].decode()
            registers[name] = struct.unpack_from(f"<{count}I", payload, 8+chars)
            meta.extend(prefix)
            meta.extend(payload)
        syndrome = tuple(q for i in range(70) for q in registers[f"S{i}"])
        if len(set(syndrome)) != 840 or any(q>>31 != 1 or (q&0x7fffffff) >= header[2] for q in syndrome):
            raise ValueError("invalid physical raw-syndrome ABI")
        if any(registers[f"E{i}"] != tuple(range(12*i,12*(i+1))) for i in range(4095)):
            raise ValueError("mask register is not the physical raw-syndrome ABI")
        widths = geometries(header[5:])
        boundaries = [(0,) * 9]
        for line in layout.read_text(encoding="ascii").splitlines():
            if line.startswith("seam "):
                _, index, edge, *columns = line.split()
                if (int(index),edge,len(columns)) != ((len(boundaries)-1)//2,"BE"[(len(boundaries)-1)%2],9):
                    raise ValueError("invalid chart layout")
                boundaries.append(tuple(map(int,columns)))
        if len(boundaries) != 11:
            raise ValueError("expected five charts in the score package")
        boundaries.append(widths)
        spans = [tuple(y-x for x,y in zip(a,b,strict=True))
                 for a,b in zip(boundaries,boundaries[1:])]
        sections = [Slice(f"through-{i//2}",[]) if i%2 == 0
                    else Slice("seam",[]) for i in range(len(spans))]
        for col,width in enumerate(widths):
            if PACKET.unpack(read(PACKET.size)) != (col+1,width):
                raise ValueError("invalid parent operand column")
            shared = None
            for index,(part,span) in enumerate(zip(sections,spans,strict=True)):
                size = span[col]
                if size < 0 or (col and size%4):
                    raise ValueError("invalid chart span")
                if index%2 and shared is not None:
                    if len(shared) != size:
                        raise ValueError("chart geometry differs")
                    base = address(shared)
                    for start in range(0,size,CHUNK):
                        piece = read(min(CHUNK,size-start))
                        if memcmp(base+start,piece,len(piece)):
                            raise ValueError(f"chart {index//2} is not byte-identical in column {col}")
                    part.planes.append(shared)
                else:
                    value = bytearray(size)
                    for start in range(0,size,CHUNK):
                        value[start:start+CHUNK] = read(min(CHUNK,size-start))
                    part.planes.append(value)
                    if index%2:
                        shared = value
        if read(40) != PACKET.pack(10,0)+PACKET.pack(11,8)+bytes(8) or src.read(1):
            raise ValueError("invalid KMB trailer")
    if digest.hexdigest() != PIN:
        raise ValueError("parent does not match the highest-score package")
    return header,meta,registers,sections


def read_slice(path):
    with path.open("rb") as f:
        data = mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
    widths = PLANES.unpack_from(data)
    offset = PLANES.size
    columns = []
    for length in widths:
        columns.append(memoryview(data)[offset:offset+length])
        offset += length
    if offset != len(data):
        raise ValueError(f"invalid slice file {path}")
    return Slice(path.stem,columns)


def validate_mask_ports(part, klass):
    controls = np.frombuffer(part.planes[8],dtype="<u4")
    ports = np.unique(controls[controls<MASK])
    expected = np.arange(klass,4095,63,dtype="<u4")[:,None]*12+np.arange(12,dtype="<u4")
    if not np.array_equal(ports,expected.ravel()):
        raise ValueError(f"mask controls in {part.name} differ from norm class {klass}")


def quartic_slice(path, private, klass):
    raw = read_slice(path)
    validate_mask_ports(raw,klass)
    qcols = [np.frombuffer(c,dtype="<u4") for c in raw.planes[1:7]]
    mapping = np.full(889,-1,dtype=np.int32)
    mapping[420:426] = np.arange(889,895)
    for j,base in enumerate((450,462,474,486,426,438,688,700)):
        mapping[base:base+12] = np.arange(895+12*j,907+12*j)
    touched = np.unique(np.concatenate(qcols))
    temps = iter([*range(840,889),*range(992,1400)])
    for q in touched:
        if mapping[q] == -1:
            mapping[q] = next(temps)
    planes = [raw.planes[0]]
    planes.extend(bytearray(mapping[c].astype("<u4").tobytes()) for c in qcols)
    for col in raw.planes[7:9]:
        ids = np.frombuffer(col,dtype="<u4")
        if np.any(ids >= MASK+13):
            raise ValueError("unexpected quartic classical address")
        planes.append(bytearray(np.where(ids < MASK, ids, ids-MASK+private).astype("<u4").tobytes()))
    return Slice(raw.name,planes),max(1028,1+int(mapping.max()))


def mask_transfer(klass, bank, restore):
    circuit = PhaseTape()
    for k,position in enumerate(range(klass,4095,63)):
        for j in range(12):
            dest,src = bank+12*k+j,12*position+j
            if restore:
                dest,src = src,dest
            circuit.gate(0xC2,dest,src)
            circuit.gate(0xC2,src,dest)
    return from_gates("restore-mask" if restore else "split-mask",circuit)


def from_gates(name,circuit):
    return Slice(name,[bytearray(circuit.ops),*[bytearray(circuit.a[j].tobytes()) for j in range(2,10)]])


def syndrome_transfer(registers,width):
    desired = [q&0x7fffffff for i in range(70) for q in registers[f"S{i}"]]
    order, inverse = list(range(width)), list(range(width))
    swaps = []
    for target,physical in enumerate(desired):
        source = inverse[physical]
        if source != target:
            swaps.append((target,source))
            inverse[order[target]] = source
            inverse[physical] = target
            order[target],order[source] = order[source],order[target]
    enter,leave = PhaseTape(),PhaseTape()
    for a,b in swaps:
        enter.gate(0x22,a,b)
    for a,b in reversed(swaps):
        leave.gate(0x22,a,b)
    return from_gates("order-syndromes",enter),from_gates("restore-syndrome-order",leave)


class Image:
    def __init__(self,sections,registers,qubits,bits,folded,stats):
        self.sections = sections
        self.num_qubits, self.num_bits = qubits,bits
        self.register_data = {
            name:[km.q(i&0x7fffffff) if i>>31 else km.b(i) for i in row]
            for name,row in registers.items()
        }
        self.native = (folded.NativeSlice*len(sections))()
        counts, cache = Counter(), {}
        for part,slice_ in zip(sections,self.native,strict=True):
            key = address(part.planes[0])
            if key not in cache:
                cache[key] = part.codes
            codes = cache[key]
            counts.update(codes)
            slice_.instructions = part.sizes[0]
            slice_.pure_classical = set(codes) <= {0x01,0x40,0x41,0x42,0x81,0xc0,0xc1,0xc2}
            for col,value in enumerate(part.planes):
                slice_.columns[col] = address(value)
        bins = np.asarray([counts[k] for k in range(256)],dtype=np.uint64)
        self.counts = stats.operation_counts(bins)
        self.sizes = tuple(map(sum,zip(*(part.sizes for part in sections),strict=True)))

    def __len__(self):
        return self.sizes[0]

    def byte_stream(self,meta):
        sizes = self.sizes
        yield HEAD.pack(MAGIC,2,self.num_qubits,self.num_bits,len(self.register_data),
                        sizes[0],*(sizes[j]//4 for j in (1,4,6,7,8)),0,0,0)
        yield meta
        for column,size in enumerate(sizes):
            yield PACKET.pack(column+1,size)
            for part in self.sections:
                yield part.planes[column]
        yield PACKET.pack(10,0)+PACKET.pack(11,8)+bytes(8)

    def manifest(self,meta):
        digest = hashlib.sha256()
        raw_bytes = 0
        for chunk in self.byte_stream(meta):
            digest.update(chunk)
            raw_bytes += len(chunk)
        return dict(sha256=digest.hexdigest(),raw_bytes=raw_bytes,width=self.num_qubits,bits=self.num_bits,
                    instructions=len(self),static_paid=self.counts.num_toffoli_like)

    def write(self,path,meta,sha):
        tmp = path.with_suffix(path.suffix+".partial")
        try:
            with tmp.open("wb") as sink, zstd.ZstdCompressor(level=3).stream_writer(sink) as zip_out:
                for chunk in self.byte_stream(meta):
                    zip_out.write(chunk)
            with tmp.open("rb") as f, zstd.ZstdDecompressor().stream_reader(f) as reader:
                if hashlib.file_digest(reader,"sha256").hexdigest() != sha:
                    raise ValueError("saved KMB differs from the canonical byte stream")
            tmp.replace(path)
        except Exception:
            tmp.unlink(missing_ok=True)
            raise


def fixtures(klass,seed,local_phase=False):
    rng = Random(seed)
    mask = np.random.default_rng(seed).integers(0,4096,(256,4095),dtype=np.uint16)
    inside = list(range(klass,4095,63))
    outside = [i for i in range(4095) if i%63 != klass]
    rows,phase,groups = [],[],[]
    for lane in range(256):
        local = lane%36 if lane < 72 else (4 if lane < 200 else lane%4)
        extra = 0 if lane < 36 else min(35-local,lane%29)
        pos = rng.sample(inside,local)
        support = []
        if local == 4 and lane%2 == 0:
            for i in pos:
                d = EXP[i]
                for j in pos:
                    if i != j:
                        d = mul(d,EXP[i]^EXP[j])
                support.append((i,inv(d)))
            assert moments(support,3) == [0,0,0]
        else:
            support = [(i,rng.randrange(1,4096)) for i in pos]
        support.extend((i,rng.randrange(1,4096)) for i in rng.sample(outside,extra))
        if lane%4 == 0:
            mask[lane,outside] = 0
        if lane%7 == 0:
            mask[lane,inside] = 0
        rows.append(moments(support,70))
        phase.append(direct_phase(support[:local] if local_phase else support,mask[lane].tolist()))
        groups.append((local,len(support)))
    return np.asarray(rows,dtype=np.uint16),mask,np.asarray(phase,dtype=bool),groups


def run(runtime,image,verifier,task):
    label,sample,seed,sy,mask,phase,groups = task
    syndrome = [q for i in range(70) for q in image.register_data[f"S{i}"]]
    s = km.array(syndrome)
    public = [b for i in range(4095) for b in image.register_data[f"E{i}"]]
    private = [km.b(i) for i in range(317401,image.num_bits)]
    b = km.array(public+private)
    inputs = {q.id for q in syndrome}
    clean = km.array([km.q(i) for i in range(image.num_qubits) if i not in inputs])
    s0 = verifier.to_bits(sy,12)
    m0 = verifier.to_bits(mask,12)
    if private:
        m0 = np.concatenate((m0,np.zeros((len(private),256),dtype=bool)),axis=0)
    sim = runtime.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(image)
    sim.write_across_shots(s,s0)
    sim.write_across_shots(b,m0)
    sim.do(image)
    actual_b = sim.read_across_shots(b)
    value = (sim.read_across_shots(s)^s0).any(axis=0)
    ancilla = sim.read_across_shots(clean).any(axis=0)
    public_error = (actual_b[:MASK]^m0[:MASK]).any(axis=0)
    private_error = actual_b[MASK:].any(axis=0)
    restore = value|ancilla|public_error|private_error
    phase_error = sim.read_phase_flipped_across_shots()^phase
    counts = sim.operation_statistics()
    indices = lambda flags: np.flatnonzero(flags).tolist()
    h = hashlib.sha256(sy.tobytes())
    h.update(mask.tobytes())
    h.update(phase.tobytes())
    return dict(label=label,sample_seed=str(sample),measurement_seed=str(seed),shots=256,
                input_sha256=h.hexdigest(),paid=counts.num_toffoli_like,counts=dict(counts),
                syndrome_errors=indices(value),ancilla_errors=indices(ancilla),
                public_mask_errors=indices(public_error),private_bit_errors=indices(private_error),
                restoration_errors=indices(restore),raw_phase_errors=indices(phase_error),
                phase_errors=indices(phase_error&~restore),
                four_point_lanes=None if groups is None else [k for k,(n,_) in enumerate(groups) if n==4],
                weights=None if groups is None else sorted(set(w for _,w in groups)))


def diagnose(args,folded,stats,verifier,old,registers,forward,width):
    sample,seed = 1202601210,73
    sy,mask,expected,groups = fixtures(args.klass,sample)
    sy_local,mask_local,phase_local,local_groups = fixtures(args.klass,sample,local_phase=True)
    if not np.array_equal(sy,sy_local) or not np.array_equal(mask,mask_local) or groups!=local_groups:
        raise ValueError("diagnostic input differs from the full-image stress panel")
    residual = mask.copy()
    residual[:,args.klass::63] = 0
    parent = run(folded.FoldedRuntime(args.engine,old),old,verifier,
                 ("parent-residual-mask",sample,seed,sy,residual,expected^phase_local,groups))
    natural = dict(registers)
    for i in range(70):
        natural[f"S{i}"] = tuple(range(0x80000000+12*i,0x80000000+12*(i+1)))
    isolated = Image(forward,natural,width,old.num_bits+13,folded,stats)
    norm = run(folded.FoldedRuntime(args.engine,isolated),isolated,verifier,
               ("isolated-norm-class",sample,seed,sy,mask,phase_local,groups))
    args.receipt.write_text(json.dumps([parent,norm],indent=2)+"\n",encoding="utf-8")
    print("diagnostic restoration and phase",[
        (row["label"],len(row["restoration_errors"]),len(row["phase_errors"]))
        for row in (parent,norm)],flush=True)


def main(args):
    if version("kickmix") != "1.0.0":
        raise ValueError("replay requires KickMix 1.0.0")
    if not hasattr(ct.CDLL(str(args.engine.resolve())), "prepare_seam"):
        raise ValueError("use the native_gray adapter built for the current slice interface")
    sys.path[:0] = [str(args.folded),str(args.runtime)]
    import folded_runtime as folded
    import score_native256 as stats
    import verify_submission_dqi as verifier
    header,meta,registers,parent = read_parent(args.zip,args.layout)
    print("highest-score 091097cf verified",flush=True)
    bridge = sorted(args.parts.glob("fraction-??.cols"))
    if len(bridge) != 71:
        raise ValueError("expected initial shuffle and 70 continued fraction stages")
    fraction = [read_slice(p) for p in bridge]
    inverse = [read_slice(p.with_name(p.stem+"-inverse.cols")) for p in reversed(bridge)]
    kernel,width = quartic_slice(args.quartic,header[3],args.klass)
    bank = header[3]+13
    project = read_slice(args.parts/"project.cols")
    project_inverse = read_slice(args.parts/"project-inverse.cols")
    validate_mask_ports(project,args.klass)
    validate_mask_ports(project_inverse,args.klass)
    forward = [*fraction,project,read_slice(args.parts/"nonquartic.cols"),kernel,project_inverse,*inverse]
    bits = bank+65*12
    before,after = mask_transfer(args.klass,bank,False),mask_transfer(args.klass,bank,True)
    order,restore_order = syndrome_transfer(registers,header[2])
    print("read-only bridge slices loaded",flush=True)
    old = Image(parent,registers,header[2],header[3],folded,stats)
    if args.diagnostic:
        diagnose(args,folded,stats,verifier,old,registers,forward,width)
        return
    new = Image([before,*parent,after,order,*forward,restore_order],registers,width,bits,folded,stats)
    spec = verifier.ProblemSpecDQI.benchmark_instance()
    tables = verifier.FieldTables(km.GF2Field(spec.degree))
    weights = verifier.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    tasks = []
    for label,seed in (("paired-832",202612070832),("paired-933",202612070933)):
        sy,mask,phase = verifier.sample_shots(spec,tables,np.random.default_rng(seed),256,weights)
        tasks.append((label,seed,MEASUREMENT,sy,mask,phase,None))
    tasks.append(("norm-class-stress",1202601210,73,*fixtures(args.klass,1202601210)))
    result = dict(parent_sha256=PIN,parent_width=header[2],class_index=args.klass,
                  width=width,bits=bits,instructions=len(new),static_paid=new.counts.num_toffoli_like,
                  comparisons=[],serialized_verified=False)
    baseline = folded.FoldedRuntime(args.engine,old)
    candidate = folded.FoldedRuntime(args.engine,new)

    def save():
        args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")

    def compare(task):
        before_row = run(baseline,old,verifier,task)
        after_row = run(candidate,new,verifier,task)
        if before_row["input_sha256"] != after_row["input_sha256"]:
            raise ValueError("comparison inputs differ")
        result["comparisons"].append(dict(baseline=before_row,candidate=after_row))
        save()
        print(task[0], "paid/shot", before_row["paid"]/256,after_row["paid"]/256,
              "candidate value/phase",len(after_row["restoration_errors"]),len(after_row["phase_errors"]),flush=True)
    save()
    for task in tasks:
        compare(task)
    receipt = new.manifest(meta)
    result.update(receipt)
    save()
    print("canonical full image",receipt,flush=True)
    if args.salt_smoke:
        for salt in ("","notebook-verification"):
            seed = verifier._initial_seed(receipt["sha256"],salt)
            pool = np.random.SeedSequence(seed,pool_size=8).generate_state(8,dtype=np.uint64)
            sample,rng = int.from_bytes(pool[:4],"little"),int.from_bytes(pool[4:],"little")
            sy,mask,phase = verifier.sample_shots(spec,tables,np.random.default_rng(sample),256,weights)
            compare((salt or "default",sample,rng,sy,mask,phase,None))
    new.write(args.out,meta,receipt["sha256"])
    result["serialized_verified"] = True
    save()
    print("saved KMB verified",receipt["sha256"],flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for field in ("zip","layout","parts","quartic","receipt","folded","runtime","engine"):
        parser.add_argument("--"+field,type=Path,required=True)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--klass",type=int,choices=range(63),default=7)
    parser.add_argument("--salt-smoke",action="store_true")
    parser.add_argument("--diagnostic",action="store_true")
    args = parser.parse_args()
    if not args.diagnostic and args.out is None:
        parser.error("--out is required for a full KMB run")
    main(args)
