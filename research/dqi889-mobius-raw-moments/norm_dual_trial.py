#!/usr/bin/env python3
"""Replay the syndrome-linear norm mask change around the pinned full DQI tape."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from copy import copy
import ctypes as ct
from hashlib import file_digest, sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys
from threading import local
from zipfile import ZipFile

import kickmix as km
import numpy as np
import zstandard as zstd

from norm_chart_connect import (
    CHUNK, HEAD, MAGIC, MASK, MEASUREMENT, PACKET, PIN, Image, fixtures,
    geometries, read_parent, read_slice,
)

CLASSICAL_BANK = 1561
BATCH = 256
SALTS = ("", "notebook-verification")


class CircuitImage(Image):
    @property
    def num_registers(self):
        return len(self.register_data)

    def operation_statistics(self):
        return self.counts

    def reaction_depth(self):
        return None


def boundary(parts):
    return tuple(read_slice(parts/(name+".cols")) for name in
                 ("interpolate","syndrome-phase","evaluate","clear-coefficients"))


def materialize(path, parent_path, parts):
    """Stream the canonical parent and new columns with a long-match Zstd window."""
    setup,phase,update,wipe = parts
    first,last = (setup,phase,update),(update,wipe)
    digest,parent_digest = sha256(),sha256()
    params = zstd.ZstdCompressionParameters.from_level(
        3,window_log=29,enable_ldm=1,ldm_hash_log=22)
    tmp = path.with_suffix(path.suffix+".partial")
    try:
        with ZipFile(parent_path) as arc, arc.open("dqi.kmb") as src, tmp.open("wb") as dst:
            with zstd.ZstdCompressor(compression_params=params).stream_writer(dst) as out:
                def read(count):
                    block = src.read(count)
                    if len(block)!=count:
                        raise EOFError("truncated parent DQI")
                    parent_digest.update(block)
                    return block

                def emit(block):
                    digest.update(block)
                    out.write(block)

                header = HEAD.unpack(read(HEAD.size))
                if header[:4]!=(MAGIC,2,900,317401) or any(header[-3:]):
                    raise ValueError("unexpected parent tape ABI")
                widths = geometries(header[5:])
                added = tuple(map(sum,zip(*(part.sizes for part in (*first,*last)),strict=True)))
                full = tuple(a+b for a,b in zip(widths,added,strict=True))
                emit(HEAD.pack(MAGIC,2,header[2],header[3]+CLASSICAL_BANK,header[4],
                               full[0],*(full[j]//4 for j in (1,4,6,7,8)),0,0,0))
                for _ in range(header[4]):
                    packet = read(PACKET.size)
                    tag,size = PACKET.unpack(packet)
                    if tag:
                        raise ValueError("unexpected register packet")
                    emit(packet)
                    emit(read(size))
                for j,(old,new) in enumerate(zip(widths,full,strict=True)):
                    if PACKET.unpack(read(PACKET.size))!=(j+1,old):
                        raise ValueError("unexpected parent operand column")
                    emit(PACKET.pack(j+1,new))
                    for part in first:
                        emit(part.planes[j])
                    for pos in range(0,old,CHUNK):
                        emit(read(min(CHUNK,old-pos)))
                    for part in last:
                        emit(part.planes[j])
                footer = read(40)
                if footer != PACKET.pack(10,0)+PACKET.pack(11,8)+bytes(8) or src.read(1):
                    raise ValueError("unexpected parent footer")
                emit(footer)
        if parent_digest.hexdigest()!=PIN:
            raise ValueError("highest-score parent hash differs")
        expected = digest.hexdigest()
        with tmp.open("rb") as src, zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(src) as r:
            if file_digest(r,"sha256").hexdigest()!=expected:
                raise ValueError("saved KMB differs from the canonical image")
        tmp.replace(path)
        return dict(sha256=expected,compressed_bytes=path.stat().st_size,operations=full[0])
    except Exception:
        tmp.unlink(missing_ok=True)
        raise


def runtime_factory(folded,engine,image,accelerated):
    journal = local()

    class AuditBatch(folded.FoldedBatch):
        def write_across_shots(self,rows,data):
            if type(rows[0]) is km.b and isinstance(data,folded.PackedMask):
                private = image.num_bits-317401
                self.mask_words = data.words
                if private:
                    data = copy(data)
                    data.words = np.pad(data.words,((0,private),(0,0)))
                    rows = km.array([*rows,*(km.b(i) for i in range(317401,image.num_bits))])
            super().write_across_shots(rows,data)

        def do(self,circuit):
            super().do(circuit)
            public = (self.b[:MASK]^self.mask_words).any(axis=0)
            private = self.b[MASK:].any(axis=0)
            journal.mask_errors = (
                int(np.unpackbits(np.bitwise_or.reduce(self.b[:MASK]^self.mask_words,axis=0)).sum())
                if public.any() else 0
            )
            journal.private_errors = (
                int(np.unpackbits(np.bitwise_or.reduce(self.b[MASK:],axis=0)).sum())
                if private.any() else 0
            )

    class Runtime(folded.FoldedRuntime):
        def Simulator(self,*,batch_size,debug_print,counting_operations,seed):
            if batch_size!=BATCH or debug_print or not counting_operations:
                raise ValueError("expected counted 256-lane native verification")
            return AuditBatch(self,seed)

    return Runtime(engine,image,scored_only=accelerated),journal


def replay_batch(image,runtime,folded,verifier,sy,mask,phase,seed):
    s,mb,a = verifier.validate_registers(image,verifier.ProblemSpecDQI.benchmark_instance())
    s0 = verifier.to_bits(sy,12)
    sim = runtime.Simulator(batch_size=BATCH,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(image)
    sim.write_across_shots(km.array(s),s0)
    sim.write_across_shots(km.array(mb),folded.PackedMask(mask,12))
    sim.do(image)
    diff = (sim.read_across_shots(km.array(s))^s0).any(axis=0)
    junk = sim.read_across_shots(a).any(axis=0)
    raw_phase = sim.read_phase_flipped_across_shots()^phase
    paid = sim.operation_statistics().num_toffoli_like
    by_op = {op: sim.operation_statistics().get(op,0) for op in ("CCX","CCZ","CSWAP","HMR")}
    fingerprint = sha256(sim.q.tobytes()+sim.b.tobytes()+sim.phase.tobytes()).hexdigest()
    indices = lambda x:np.flatnonzero(x).tolist()
    return dict(shots=BATCH,paid=paid,counts=by_op,restoration_errors=indices(diff|junk),
                syndrome_errors=indices(diff),ancilla_errors=indices(junk),
                raw_phase_errors=indices(raw_phase),phase_errors=indices(raw_phase&~(diff|junk)),
                output_sha256=fingerprint)


def official(verifier,folded,fast,journal,image,sha,out,workers):
    """Use the pinned verifier's own sampling, seeds, per-shot checks and score."""
    spec = verifier.ProblemSpecDQI.benchmark_instance()
    original_bits, original_km = verifier.to_bits,verifier.km
    original_seed, original_dispatch = verifier._circuit_sha256,verifier._run_parallel
    verifier.km = fast
    verifier.to_bits = lambda a,degree: (
        folded.PackedMask(a,degree) if a.shape==(BATCH,4095) else original_bits(a,degree)
    )
    verifier._circuit_sha256 = lambda c: sha if c is image else None
    summaries = []
    try:
        for salt in SALTS:
            label = "notebook" if salt else "default"
            ledger = out/(label+".jsonl")
            rows = [json.loads(line) for line in ledger.read_text().splitlines()] if ledger.exists() else []

            def dispatch(fn,tasks,max_workers):
                if [(r["start"],int(r["sample_seed"]),int(r["measurement_seed"])) for r in rows] != tasks[:len(rows)]:
                    raise ValueError("resume ledger and official seed sequence differ")
                if any(r["sha256"]!=sha for r in rows):
                    raise ValueError("resume ledger belongs to another circuit")

                def one(task):
                    start,sample,measurement = task
                    value,phase,paid,counts = fn(task)
                    return dict(sha256=sha,start=start,sample_seed=str(sample),measurement_seed=str(measurement),
                                value_errors=value,phase_errors=phase,paid=paid,
                                public_mask_errors=journal.mask_errors,private_bit_errors=journal.private_errors,
                                counts={op:counts.get(op,0) for op in ("CCX","CCZ","CSWAP","HMR")})

                with ThreadPoolExecutor(max_workers=workers) as pool, ledger.open("a",encoding="utf-8") as f:
                    for row in pool.map(one,tasks[len(rows):]):
                        rows.append(row)
                        f.write(json.dumps(row,separators=(",",":"))+"\n")
                        f.flush()
                        if len(rows)%16==0 or len(rows)==len(tasks):
                            print(f"{label} {len(rows)*BATCH}/{len(tasks)*BATCH}",flush=True)
                return [(r["value_errors"],r["phase_errors"],r["paid"],r["counts"]) for r in rows]

            verifier._run_parallel = dispatch
            try:
                result = verifier.verify(image,spec,salt=salt,max_workers=workers)
            except AssertionError as error:
                result = dict(status="FAIL",reason=str(error),circuit_sha256=sha)
            if len(rows)*BATCH!=spec.num_shots:
                raise RuntimeError("partial official run")
            result.update(salt=salt,verified_shots=spec.num_shots,
                          mean_paid=sum(r["paid"] for r in rows)/spec.num_shots)
            for field in ("value_errors","phase_errors","public_mask_errors","private_bit_errors"):
                result[field] = sum(r[field] for r in rows)
            summaries.append(result)
            (out/"official.json").write_text(json.dumps(summaries,indent=2)+"\n",encoding="utf-8")
            print(label,result,flush=True)
    finally:
        verifier.to_bits,verifier.km = original_bits,original_km
        verifier._circuit_sha256,verifier._run_parallel = original_seed,original_dispatch


def fixtures_for(verifier):
    spec = verifier.ProblemSpecDQI.benchmark_instance()
    tables = verifier.FieldTables(km.GF2Field(spec.degree))
    weights = verifier.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    return spec,tables,weights


def main(args):
    parts = boundary(args.parts)
    if args.materialize_only:
        print(json.dumps(materialize(args.kmb,args.zip,parts)),flush=True)
        return
    if version("kickmix")!="1.0.0" or not hasattr(ct.CDLL(str(args.engine.resolve())),"prepare_seam"):
        raise ValueError("use the current KickMix 1.0.0 Native slice adapter")
    sys.path[:0] = [str(args.folded),str(args.runtime)]
    import folded_runtime as folded
    import score_native256 as stats
    import verify_submission_dqi as verifier
    header,meta,registers,parent = read_parent(args.zip,args.layout)
    print("pinned highest-score 091097cf read",flush=True)
    setup,phase,update,wipe = parts
    image = CircuitImage([setup,phase,update,*parent,update,wipe],registers,
                         header[2],header[3]+CLASSICAL_BANK,folded,stats)
    original = CircuitImage(parent,registers,header[2],header[3],folded,stats)
    # The full operand stream is the one used by the Native slice adapter.
    manifest = image.manifest(meta)
    args.receipts.mkdir(parents=True,exist_ok=True)
    receipt = dict(parent_sha256=PIN,klass=args.klass,**manifest,rows=[])

    def save():
        (args.receipts/"native.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")

    save()
    print("full image",manifest,flush=True)
    native,_ = runtime_factory(folded,args.engine,image,False)
    fast,journal = runtime_factory(folded,args.engine,image,True)
    base,base_journal = runtime_factory(folded,args.engine,original,True)
    spec,tables,weights = fixtures_for(verifier)

    def compare(label,sample,measurement,sy,mask,expected,validate_speed=False):
        before = replay_batch(original,base,folded,verifier,sy,mask,expected,measurement)
        before.update(public_mask_errors=base_journal.mask_errors,private_bit_errors=base_journal.private_errors)
        after = replay_batch(image,fast,folded,verifier,sy,mask,expected,measurement)
        after.update(public_mask_errors=journal.mask_errors,private_bit_errors=journal.private_errors)
        if validate_speed:
            reference = replay_batch(image,native,folded,verifier,sy,mask,expected,measurement)
            if reference["output_sha256"]!=after["output_sha256"] or reference["counts"]!=after["counts"]:
                raise ValueError("accelerated and full Native run differ")
        receipt["rows"].append(dict(label=label,sample_seed=str(sample),measurement_seed=str(measurement),
                                    baseline=before,candidate=after,full_native_match=validate_speed))
        save()
        print(label,after["paid"]/BATCH,len(after["restoration_errors"]),
              len(after["phase_errors"]),after["public_mask_errors"],after["private_bit_errors"],flush=True)

    for pos,sample in enumerate((202612070832,202612070933)):
        data = verifier.sample_shots(spec,tables,np.random.default_rng(sample),BATCH,weights)
        compare(f"matched-{sample}",sample,MEASUREMENT,*data,validate_speed=pos==0)
    sy,mask,expected,groups=fixtures(args.klass,1202601210)
    compare("all-weights",1202601210,73,sy,mask,expected)
    receipt["rows"][-1]["weights"] = sorted({w for _,w in groups})
    save()
    if args.official:
        with args.kmb.open("rb") as f,zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(f) as raw:
            if file_digest(raw,"sha256").hexdigest()!=manifest["sha256"]:
                raise ValueError("the saved KMB does not match the Native image")
        receipt["physical_kmb_verified"] = True
        save()
        official(verifier,folded,fast,journal,image,manifest["sha256"],args.receipts,args.workers)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    for label in ("zip","parts","kmb"):
        parser.add_argument("--"+label,type=Path,required=True)
    native_paths = ("layout","folded","runtime","engine","receipts")
    for label in native_paths:
        parser.add_argument("--"+label,type=Path)
    parser.add_argument("--klass",type=int,default=7,choices=range(63))
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--materialize-only",action="store_true")
    parser.add_argument("--official",action="store_true")
    args = parser.parse_args()
    if not args.materialize_only:
        missing = [f"--{label}" for label in native_paths if getattr(args,label) is None]
        if missing:
            parser.error("Native replay needs " + ", ".join(missing))
    main(args)
