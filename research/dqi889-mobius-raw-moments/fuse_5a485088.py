#!/usr/bin/env python3
"""Splice the raw syndrome-linear phase into 5a485088 and replay the exact slice order."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from copy import copy
import ctypes as ct
import json
import struct
import sys
from types import SimpleNamespace

import kickmix as km
import numpy as np
import zstandard as zstd

from direct_mask_seam import boundary
from direct_residue_replay import all_fixtures, sha256_file

PARENT = "5a4850885ac1a8860de264cc52aaeb4315084fe9e88b4637c609a231882dc831"
SHOT_SEED = 1230401


def physical(circuit, write=None):
    """Stream canonical v2 bytes from the same planes used for Native replay."""
    from full_tape import HEADER, MAGIC, PACKET

    digest = sha256()
    count = 0
    widths = [sum(section.sizes[j] for section in circuit.sections) for j in range(9)]
    header = HEADER.pack(MAGIC,2,circuit.num_qubits,circuit.num_bits,
                         len(circuit.register_data),widths[0],
                         *(widths[j]//4 for j in (1,4,6,7,8)),0,0,0)

    def emit(data):
        nonlocal count
        count+=len(data)
        digest.update(data)
        if write is not None:
            write(data)

    emit(header)
    for name, wires in circuit.register_data.items():
        name = name.encode("utf-8")
        addresses = [wire.id | (0x80000000 if type(wire) is km.q else 0) for wire in wires]
        payload = struct.pack("<2I",len(name),len(wires)) + name
        payload += struct.pack(f"<{len(wires)}I",*addresses)
        emit(PACKET.pack(0,len(payload)))
        emit(payload)
    for i in range(9):
        emit(PACKET.pack(i+1,widths[i]))
        for block in circuit.byte_planes(i):
            emit(block)
    emit(PACKET.pack(10,0) + PACKET.pack(11,8) + bytes(8))
    return dict(sha256=digest.hexdigest(),raw_bytes=count,column_bytes=widths,
                operations=widths[0],static_paid=widths[1]//4)


def fuse(parent, entry, exit_, *, use_boundary):
    """Give the existing KickMix replay a view with two additional slices."""
    from folded_runtime import NativeSlice, Section
    from score_native256 import operation_counts

    class Fused:
        def __init__(self):
            self.register_data = parent.register_data
            self.num_qubits = parent.num_qubits
            self.num_bits = parent.num_bits + (12 if use_boundary else 0)
            self.num_registers = parent.num_registers
            self.sections = list(parent.sections)
            self.frames = {}
            self.counts = copy(parent.operation_statistics())
            if use_boundary:
                for name,tape in (("syndrome-phase",entry),("restore-mask",exit_)):
                    planes = [bytearray(tape.ops)]
                    planes.extend(bytearray(tape.a[j].tobytes()) for j in range(2,10))
                    self.frames[name] = planes
                    raw = np.bincount(np.frombuffer(tape.ops,dtype=np.uint8),minlength=256)
                    for op,count in operation_counts(raw).items():
                        self.counts[op] = self.counts.get(op,0)+count
                for name,j in (("syndrome-phase",0),("restore-mask",len(self.sections)+1)):
                    self.sections.insert(j,Section(name,tuple(map(len,self.frames[name]))))
            self.num_ops = sum(section.sizes[0] for section in self.sections)
            self.native = (NativeSlice*len(self.sections))()
            skip = int(use_boundary)
            for i,section in enumerate(self.sections):
                if section.name in self.frames:
                    # Interpret both wrappers with the existing native gate dispatch.
                    self.native[i].instructions = section.sizes[0]
                    for j,p in enumerate(self.frames[section.name]):
                        self.native[i].columns[j] = ct.addressof(ct.c_uint8.from_buffer(p)) if p else None
                else:
                    self.native[i] = parent.native[i-skip]

        def byte_planes(self,i):
            for section in self.sections:
                if section.name in self.frames:
                    yield self.frames[section.name][i]
                else:
                    storage = parent.cache if section.name=="seam" else parent.planes
                    yield storage[section.name,i+1]

        def __len__(self):
            return self.num_ops

        def operation_statistics(self):
            return self.counts

    return Fused()


def result(runtime, circuit, wires, rows, seed, private=()):
    from measure import bits_low_memory

    sy, mask, work = wires
    raw, masks, expected = rows
    ins = bits_low_memory(raw,12)
    inm = bits_low_memory(masks,12)
    b = km.array([*mask,*private])
    inm = np.concatenate([inm,np.zeros((len(private),len(raw)),dtype=np.bool_)],axis=0)
    sim = runtime.Simulator(batch_size=len(raw),debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(sy,ins)
    sim.write_across_shots(b,inm)
    sim.do(circuit)
    actual_s = sim.read_across_shots(sy)
    actual_m = sim.read_across_shots(b)
    actual_w = sim.read_across_shots(work)
    actual_p = sim.read_phase_flipped_across_shots()
    syndrome_error = (actual_s^ins).any(axis=0)
    scratch_error = actual_w.any(axis=0)
    mask_error = (actual_m[:len(mask)]^inm[:len(mask)]).any(axis=0)
    phase_error = actual_p^expected
    stats = dict(sim.operation_statistics())
    paid = sum(stats.get(op,0) for op in ("CCX","CCZ","CSWAP"))
    report = dict(shots=len(raw), seed=seed, paid=paid, mean_paid=paid/len(raw),
                  syndrome_errors=np.flatnonzero(syndrome_error).tolist(),
                  scratch_errors=np.flatnonzero(scratch_error).tolist(),
                  public_mask_errors=np.flatnonzero(mask_error).tolist(),
                  seam_private_errors=np.flatnonzero(actual_m[len(mask):].any(axis=0)).tolist(),
                  phase_errors_all=np.flatnonzero(phase_error).tolist(),
                  phase_errors_on_restored=np.flatnonzero(phase_error & ~(syndrome_error|scratch_error)).tolist(),
                  rank_one=[],
                  paid_breakdown={op:stats.get(op,0) for op in ("CCX","CCZ","CSWAP","HMR")})
    return report,(actual_s,actual_w,actual_m[:len(mask)],actual_p)


def emit_artifact(parent, path, anchor):
    from contextlib import ExitStack
    from full_tape import HEADER, MAGIC, PACKET, Reader, geometries
    from full_delta import output_stream
    from measure import match_interface

    compressed = path.suffix==".zst"
    params = zstd.ZstdCompressionParameters.from_level(
        3,window_log=29,hash_log=19,chain_log=19,enable_ldm=True,
        ldm_hash_log=21,ldm_min_match=64,threads=0)
    digest = sha256()
    size = 0
    with ExitStack() as stack:
        src = stack.enter_context(parent.open("rb"))
        raw = stack.enter_context(zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(src))
        reader = Reader(raw)
        header = list(HEADER.unpack(reader.read(HEADER.size)))
        if header[:3]!=[MAGIC,2,900] or any(header[-3:]):
            raise ValueError("unexpected parent header")
        regs = bytearray()
        registry = {}
        for _ in range(header[4]):
            packet_data = reader.read(PACKET.size)
            kind,length = PACKET.unpack(packet_data)
            payload = reader.read(length)
            if kind!=0:
                raise ValueError("malformed parent register section")
            chars,words = struct.unpack_from("<II",payload)
            ids = struct.unpack_from(f"<{words}I",payload,8+chars)
            registry[payload[8:8+chars].decode("utf-8")] = [
                km.q(q & 0x7fffffff) if q>>31 else km.b(q) for q in ids]
            regs.extend(packet_data)
            regs.extend(payload)
        shape = SimpleNamespace(num_qubits=header[2],num_bits=header[3],
                                num_registers=header[4],register_data=registry)
        sy, mask, _ = match_interface(shape)
        public = [[m.id for m in mask[i:i+12]] for i in range(0,len(mask),12)]
        tapes = boundary([q.id for q in sy[:12]],public,range(header[3],header[3]+12),anchor)
        planes = [[bytes(tape.ops)]+[tape.a[i].tobytes() for i in range(2,10)] for tape in tapes]
        geometry = geometries(header[5:])
        widths = [geometry[i+1]+len(planes[0][i])+len(planes[1][i]) for i in range(9)]
        header[3]+=12
        header[5:11] = [widths[0],*(widths[i]//4 for i in (1,4,6,7,8))]
        stream = stack.enter_context(output_stream(path,params) if compressed else path.open("xb"))

        def emit(data):
            nonlocal size
            size+=len(data)
            digest.update(data)
            stream.write(data)

        emit(HEADER.pack(*header))
        emit(regs)
        for i in range(9):
            if PACKET.unpack(reader.read(PACKET.size))!=(i+1,geometry[i+1]):
                raise ValueError("unexpected parent KMB plane")
            emit(PACKET.pack(i+1,widths[i]))
            emit(planes[0][i])
            reader.transfer(geometry[i+1],emit)
            emit(planes[1][i])
        footer = reader.read(2*PACKET.size+8)
        if raw.read(1) or reader.sha.hexdigest()!=PARENT:
            raise ValueError("parent KMB SHA mismatch")
        emit(footer)
    receipt = dict(sha256=digest.hexdigest(),raw_bytes=size,column_bytes=widths,
                   operations=widths[0],static_paid=widths[1]//4)
    if compressed:
        check = sha256()
        with path.open("rb") as file:
            with zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(file) as reader:
                while block:=reader.read(4<<20):
                    check.update(block)
        if check.hexdigest()!=receipt["sha256"]:
            raise ValueError("the emitted compressed KMB differs from the attested columns")
    elif sha256_file(path)!=receipt["sha256"]:
        raise ValueError("the emitted KMB differs from the attested columns")
    return dict(**receipt,stored_bytes=path.stat().st_size,stored_sha256=sha256_file(path))


def main(args):
    from folded_runtime import FoldedCircuit, FoldedRuntime
    from measure import match_interface, ordinary

    artifact = emit_artifact(args.parent,args.kmb,args.anchor) if args.kmb else None
    if args.emit_only:
        args.receipt.write_text(json.dumps(dict(fused=artifact),indent=2)+"\n",encoding="utf-8")
        print(f"exact emitted KMB {artifact['sha256']}, {artifact['stored_bytes']} bytes",flush=True)
        return
    parent = FoldedCircuit(args.parent,PARENT,args.layout)
    wires = match_interface(parent)
    s1 = [q.id for q in wires[0][:12]]
    mask_ids = [b.id for b in wires[1]]
    assert len(mask_ids)==4095*12
    public = [mask_ids[i:i+12] for i in range(0,len(mask_ids),12)]
    private = range(parent.num_bits,parent.num_bits+12)
    entrance, exit_ = boundary(s1,public,private,args.anchor)
    original = fuse(parent,entrance,exit_,use_boundary=False)
    candidate = fuse(parent,entrance,exit_,use_boundary=True)
    source = physical(original)
    assert source["sha256"]==PARENT
    target = physical(candidate)
    if artifact and artifact["sha256"]!=target["sha256"]:
        raise ValueError("emitted and replayed KMB bytes differ")
    print(f"exact fused KMB {target['sha256']}, {candidate.num_qubits}Q, {target['operations']} ops",flush=True)
    assert source["static_paid"]==target["static_paid"]
    run_original = FoldedRuntime(args.engine,original,scored_only=True)
    run_candidate = FoldedRuntime(args.engine,candidate,scored_only=True)
    data = []
    panel, _ = all_fixtures()
    for label,sample in (("matched-ordinary",202612070832),("all-weights-and-rank-one",202612070933)):
        raw,masks,expected = ordinary(sample)
        if label!="matched-ordinary":
            raw[:len(panel)] = [row[2] for row in panel]
            masks[:len(panel)] = [row[3] for row in panel]
            expected[:len(panel)] = [row[4] for row in panel]
        model = (raw,masks,expected)
        left,left_out = result(run_original,original,wires,model,SHOT_SEED)
        right,right_out = result(run_candidate,candidate,wires,model,SHOT_SEED,
                                 [km.b(j) for j in private])
        diff = {}
        for name,a,b in zip(("syndrome","workspace","mask","phase"),left_out,right_out,strict=True):
            nonzero = (a^b).reshape(-1,len(raw)).any(axis=0)
            diff[name] = np.flatnonzero(nonzero).tolist()
        if label!="matched-ordinary":
            for p,row in enumerate(panel):
                if not row[0].startswith("rank-one-"):
                    continue
                for record,observed in ((left,left_out),(right,right_out)):
                    record["rank_one"].append(dict(label=row[0],lane=p,expected=int(row[4]),
                                                  observed=int(observed[-1][p]),
                                                  raw_restored=p not in record["syndrome_errors"]))
        data.append(dict(panel=label,sample_seed=sample,parent=left,fused=right,
                         input_sha256=sha256(raw.tobytes()+masks.tobytes()+expected.tobytes()).hexdigest(),
                         paid_delta=right["mean_paid"]-left["mean_paid"],different_lanes=diff))
        print(f"{label}: parent {left['mean_paid']:.3f}, fused {right['mean_paid']:.3f},"
              f" differing phase {len(diff['phase'])}, syndrome {len(diff['syndrome'])}",flush=True)
    receipt = dict(status="RESEARCH_ONLY",scope="Physical KMB splice and paired 256-lane Native panels",
                   target_315072_met=all(r["fused"]["mean_paid"]<=315072 for r in data),
                   official_candidate_salts=None,width=candidate.num_qubits,
                   parent_compressed_sha256=sha256_file(args.parent),
                   replay_engine_sha256=sha256_file(args.engine),kickmix=version("kickmix"),
                   layout_sha256=sha256_file(args.layout),anchor=args.anchor,extra_classical_bits=12,
                   parent=source,fused=target,panels=data)
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--parent",required=True,type=Path)
    p.add_argument("--layout",required=True,type=Path)
    p.add_argument("--existing-tools",required=True,type=Path,
                   help="Directory containing the existing 5a485088 folded_runtime.py and its pinned DLL")
    p.add_argument("--engine",required=True,type=Path)
    p.add_argument("--receipt",required=True,type=Path)
    p.add_argument("--anchor",type=int,default=0)
    p.add_argument("--kmb",type=Path,help="Write a new canonical KMB artifact, compressed if its suffix is .zst")
    p.add_argument("--emit-only",action="store_true",help="Generate a KMB and verify its bytes without repeating Native replay")
    args = p.parse_args()
    if args.emit_only and not args.kmb:
        p.error("--emit-only requires --kmb")
    sys.path.append(str(args.existing_tools.resolve()))
    main(args)
