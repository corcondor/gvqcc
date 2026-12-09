#!/usr/bin/env python3
"""Build one KMB on disk and replay its consecutive segments on a single simulator."""
from argparse import ArgumentParser
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from importlib.metadata import version
import io
import json
from pathlib import Path
from random import Random
import struct
import subprocess
import sys

import numpy as np
import zstandard as zstd

from cartier_raw_abi import direct_phase, make_masks, moments
from fused_pade_reference import expand, extract, phase, series
from streamed_cyclic_phase import EXP, N, W, bitdual, inv, mask_coeff, mul, power

MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
PHASE_WIDTH = 889
MASK_WIDTH = 12*N
CWIDTH = 7*MASK_WIDTH + 13
COLHEAD = struct.Struct("<9Q")
ROOT = Path(__file__).resolve().parent


def packet(kind, size):
    return struct.pack("<2Q",kind,size)


def registers():
    out = bytearray()
    for i in range(70+N):
        q = i<70
        j = i if q else i-70
        name = (("S" if q else "E")+str(j)).encode("ascii")
        data = struct.pack("<2I",len(name),12)+name
        data += struct.pack("<12I",*(12*j+k+(0x80000000 if q else 0) for k in range(12)))
        out += packet(0,len(data))+data
    return out


REGISTERS = registers()


def kmb_header(sizes):
    q3,q2,q1,b1,cond = (sizes[i]//4 for i in (1,4,6,7,8))
    return MAGIC + struct.pack(
        "<4I9Q",2,PHASE_WIDTH,CWIDTH,70+N,sizes[0],q3,q2,q1,b1,cond,0,0,0
    ) + REGISTERS


def kmb_segment(columns):
    total = [len(p) for p in columns]
    parts = [kmb_header(total)]
    for i,p in enumerate(columns,1):
        parts.extend((packet(i,len(p)),p))
    return b"".join(parts) + packet(10,0) + packet(11,8) + bytes(8)


@dataclass(frozen=True)
class Segment:
    stage: str
    index: int
    inverse: bool = False

    @property
    def key(self):
        return self.stage, 0 if self.stage=="phase" else self.index


def schedule():
    fft = [Segment("fft",i) for i in range(5,-1,-1)]
    extract_steps = [Segment("extract",i) for i in range(69)]
    expand_steps = [Segment("expand",i) for i in range(68,-1,-2)]
    prefix = fft + extract_steps + expand_steps + [Segment("moments",0),Segment("scale",0)]
    return prefix+[Segment("phase",i) for i in range(N//W)]+[
        Segment(s.stage,s.index,True) for s in reversed(prefix)
    ]


class Store:
    def __init__(self, builder, directory):
        self.builder = builder
        self.directory = directory
        # Tapes are reproducible. Keep a bounded memory cache to serve repeated phase blocks.
        self.base = lru_cache(maxsize=4)(self._read)

    def _path(self,key):
        return self.directory / f"{key[0]}_{key[1]}.columns.zst"

    def generate(self,key):
        path = self._path(key)
        raw = path.with_suffix(".tmp")
        result = subprocess.run([str(self.builder),key[0],str(key[1]),str(raw)],
                                check=True,capture_output=True,text=True)
        operations,paid = map(int,result.stdout.split())
        data = raw.read_bytes()
        sizes = COLHEAD.unpack_from(data)
        assert sizes[0]==operations and sizes[1]==4*paid and len(data)==COLHEAD.size+sum(sizes)
        path.write_bytes(zstd.ZstdCompressor(level=5).compress(data))
        raw.unlink()
        return dict(stage=key[0],index=key[1],operations=operations,paid=paid,
                    columns=list(sizes),columns_sha256=sha256(data).hexdigest())

    def _read(self,key):
        data = zstd.ZstdDecompressor().decompress(self._path(key).read_bytes())
        bounds = np.cumsum([COLHEAD.size,*COLHEAD.unpack_from(data)])
        view = memoryview(data)
        return [view[a:b] for a,b in zip(bounds,bounds[1:])]

    def plane(self,s,i):
        p = self.base(s.key)[i]
        if s.inverse:
            return p[::-1].tobytes() if i==0 else np.frombuffer(p,dtype="<u4")[::-1].tobytes()
        if s.stage=="phase" and i==8 and s.index:
            # Only the leading W*12 phase conditions move to the next public block.
            ids = np.frombuffer(p,dtype="<u4").copy()
            assert ids[:12*W].tolist()==list(range(6*MASK_WIDTH,6*MASK_WIDTH+12*W))
            ids[:12*W]+=12*W*s.index
            return ids.tobytes()
        return p

    def segment(self,s):
        return kmb_segment([self.plane(s,i) for i in range(9)])


def build_store(builder, directory):
    root = directory / "columns"
    root.mkdir(exist_ok=True)
    store = Store(builder,root)
    file = root/"manifest.json"
    builder_sha = sha256(builder.read_bytes()).hexdigest()
    if file.exists():
        previous = json.loads(file.read_text(encoding="utf-8"))
        if previous["builder_sha256"]==builder_sha:
            receipts = {(v["stage"],v["index"]):v for v in previous["blocks"]
                        if store._path((v["stage"],v["index"])).is_file()}
        else:
            receipts = {}
    else:
        receipts = {}
    keys = list(dict.fromkeys(s.key for s in schedule()))
    for i,key in enumerate(keys,1):
        if key not in receipts:
            receipts[key]=store.generate(key)
        if i%10==0 or i==len(keys):
            file.write_text(json.dumps({"builder_sha256":builder_sha,"blocks":list(receipts.values())},
                                       indent=2)+"\n",encoding="utf-8")
            print(f"generated {i}/{len(keys)} distinct segments",flush=True)
    return store,receipts,builder_sha


def concatenate(store, receipts, directory):
    """Use the v2 column order for a single native KMB byte stream."""
    digest = sha256()
    segs = schedule()
    sizes = [sum(receipts[s.key]["columns"][i] for s in segs) for i in range(9)]
    out = directory / "fused-cartier.kmb.zst"
    count=0
    with out.open("wb") as file, zstd.ZstdCompressor(level=5).stream_writer(file,closefd=False) as compressed:
        def emit(data):
            nonlocal count
            compressed.write(data)
            digest.update(data)
            count+=len(data)
        emit(kmb_header(sizes))
        for i,size in enumerate(sizes):
            emit(packet(i+1,size))
            for s in segs:
                emit(store.plane(s,i))
        emit(packet(10,0)+packet(11,8)+bytes(8))
    physical = sha256()
    with out.open("rb") as file,zstd.ZstdDecompressor().stream_reader(file) as raw:
        while block:=raw.read(2**23):
            physical.update(block)
    assert physical.hexdigest()==digest.hexdigest()
    with out.open("rb") as file:
        packed_sha = sha256_file(file)
    return dict(raw_sha256=digest.hexdigest(),raw_bytes=count,compressed_bytes=out.stat().st_size,
                compressed_sha256=packed_sha,operations=sizes[0],qubits=PHASE_WIDTH,
                classical_bits=CWIDTH,paid=sizes[1]//4,segments=len(segs))


def sha256_file(file):
    h=sha256()
    while data:=file.read(2**22):
        h.update(data)
    return h.hexdigest()


def to_bits(rows):
    a = np.array(rows,dtype=np.uint16)
    return ((a[:,:,None]>>np.arange(12))&1).transpose(1,2,0).reshape(-1,len(rows)).astype(np.bool_)


def fixture_panel():
    rng = Random(20261210)
    masks = make_masks(rng)
    witness = json.loads((ROOT/"cartier_abi_receipt.json").read_text(encoding="utf-8"))[
        "counterexamples"]["same_frontier_nonlinear_s71_mask"]
    rank_one = [bitdual(mul(71,power(x,71))) for x in EXP[:N]]
    rows = []
    for w in range(36):
        for forced in (False,True):
            pos = rng.sample(range(N),w)
            if forced:
                amps = []
                for i in pos:
                    v = EXP[i]
                    for j in pos:
                        if i!=j:
                            v=mul(v,EXP[i]^EXP[j])
                    amps.append(inv(v))
            else:
                amps = [rng.randrange(1,4096) for _ in pos]
            support = list(zip(pos,amps))
            m = masks[(w+2*forced)%len(masks)]
            rows.append((f"w{w}-{'max-gap' if forced else 'uniform'}",w,
                         moments(support),m,direct_phase(support,m)))
    for key in ("support_a","support_b"):
        e=witness[key]
        rows.append((f"rank-one-{key}",35,moments(e),rank_one,direct_phase(e,rank_one)))
    legacy = json.loads((ROOT/"cartier_legacy_inputs.json").read_text(encoding="utf-8"))
    for v in legacy["old_physical_witnesses_used_as_inputs_only"]:
        mask=list(struct.unpack("<4095H",bytes.fromhex(v["mask_uint16_le_hex"])))
        rows.append((v["label"],v["weight"],v["syndromes"],mask,v["expected_phase"]))
    return rows


def model(rows):
    matrices = {}
    degrees, packets, rational, first, dual = [],[],[],[],[]
    for label,weight,raw,mask,answer in rows:
        key = tuple(mask)
        if key not in matrices:
            matrices[key]=mask_coeff(mask)
        spectrum=matrices[key]
        packed, local_degrees=extract(raw)
        p,d=expand(packed)
        assert series(d,p,70)==raw, label
        assert phase(d,p,spectrum)==answer, label
        assert sum(local_degrees)==weight and d[-1]!=0, label
        flat=lambda x,y:[v for pair in zip(x,y) for v in pair]
        degrees.append(local_degrees)
        packets.append(packed)
        rational.append(flat(p,d[1:]))
        first.append(flat(series(d,p,W),d[1:]))
        dual.append([bitdual(x) for x in spectrum])
    return degrees,packets,rational,first,dual


def native(store, receipts, directory, probe=False, seed=812892):
    import kickmix as km
    from streamed_cyclic_phase import advance, dot, tr

    rows = fixture_panel()
    if probe:
        rows = [rows[j] for j in (0,3,35,68,70,71,72,73,74,75)]
    degrees,packed,pd,ds,dual=model(rows)
    sy=to_bits([r[2] for r in rows])
    masks=to_bits([r[3] for r in rows])
    expected=np.array([r[-1] for r in rows],dtype=np.bool_)
    stages=schedule()
    sim=km.Simulator(batch_size=len(rows),counting_operations=True,seed=seed)
    sim.use_same_registers_as(km.Circuit.from_file(io.BytesIO(store.segment(stages[0])),format="kmb"))
    q=km.array([km.q(k) for k in range(840)])
    scratch=km.array([km.q(k) for k in range(840,889)])
    public=km.array([km.b(k) for k in range(MASK_WIDTH)])
    private=km.array([km.b(k) for k in range(MASK_WIDTH,CWIDTH)])
    compiled_mask=km.array([km.b(k) for k in range(6*MASK_WIDTH,7*MASK_WIDTH)])
    sim.write_across_shots(q,sy)
    sim.write_across_shots(public,masks)

    def compare(actual,want,label):
        failures=np.flatnonzero((actual^want).any(axis=0))
        if len(failures):
            col=int(failures[0])
            delta=np.flatnonzero((actual^want)[:,col])[:30].tolist()
            raise AssertionError((label,len(failures),rows[col][0],delta))

    cycle_states=[v[::2] for v in ds]
    den=[[1]+v[1::2] for v in ds]
    ref_c=[mask_coeff(r[3]) for r in rows] if probe else None
    prog=[]
    accumulated_paid=0
    segment_sha=sha256()
    for i,s in enumerate(stages,1):
        data=store.segment(s)
        segment_sha.update(sha256(data).digest())
        circ=km.Circuit.from_file(io.BytesIO(data),format="kmb")
        assert circ.num_qubits==PHASE_WIDTH and circ.num_bits==CWIDTH
        assert circ.operation_statistics().num_toffoli_like==receipts[s.key]["paid"]
        sim.do(circ)
        accumulated_paid+=receipts[s.key]["paid"]
        if s==Segment("fft",0):
            compare(sim.read_across_shots(compiled_mask),to_bits(dual),"in-circuit mask DFT")
        if s==Segment("extract",68):
            compare(sim.read_across_shots(q),to_bits(packed),"packed quotients")
            assert not sim.read_across_shots(scratch).any()
        if s==Segment("expand",0):
            compare(sim.read_across_shots(q),to_bits(pd),"interleaved P/D")
            assert not sim.read_across_shots(scratch).any()
        if s==Segment("moments",0):
            compare(sim.read_across_shots(q),to_bits(ds),"interleaved S/D")
        if s.stage=="phase" and probe:
            if s.index==0:
                phase_bits=[0]*len(rows)
            phase_bits=[bit^tr(dot(v,c[W*s.index:W*(s.index+1)]))
                        for bit,v,c in zip(phase_bits,cycle_states,ref_c)]
            cycle_states=[advance(d,v) for d,v in zip(den,cycle_states)]
            state=[[v for pair in zip(u,d[1:]) for v in pair] for u,d in zip(cycle_states,den)]
            compare(sim.read_across_shots(q),to_bits(state),f"phase step {s.index}")
            assert np.array_equal(sim.read_phase_flipped_across_shots(),phase_bits),s.index
        if s==Segment("phase",N//W-1):
            compare(sim.read_across_shots(q),to_bits(ds),"after one cycle")
            assert np.array_equal(sim.read_phase_flipped_across_shots(),expected)
        if i%30==0 or i==len(stages):
            print(f"executed {i}/{len(stages)} on {len(rows)} lanes, paid per shot so far {accumulated_paid}",flush=True)
            prog.append(dict(segments=i, paid=accumulated_paid))
    errors = {
        "phase":int((sim.read_phase_flipped_across_shots()^expected).sum()),
        "syndrome":int((sim.read_across_shots(q)^sy).any(axis=0).sum()),
        "scratch":int(sim.read_across_shots(scratch).any(axis=0).sum()),
        "public_mask":int((sim.read_across_shots(public)^masks).any(axis=0).sum()),
        "private_classical":int(sim.read_across_shots(private).any(axis=0).sum()),
    }
    paid=int(sim.operation_statistics().num_toffoli_like)
    assert not any(errors.values()) and paid==accumulated_paid*len(rows)
    with Path(km.__file__).open("rb") as file:
        engine=sha256_file(file)
    packed_inputs=sha256()
    packed_inputs.update(sy.tobytes())
    packed_inputs.update(masks.tobytes())
    packed_inputs.update(expected.tobytes())
    return dict(cases=[dict(label=r[0],weight=r[1],quotient_degrees=d,phase=r[-1])
                       for r,d in zip(rows,degrees)],
                width=PHASE_WIDTH,seed=seed,errors=errors,paid_per_shot=accumulated_paid,
                total_paid=paid,input_sha256=packed_inputs.hexdigest(),
                native_kmb_segment_sha256_chain=segment_sha.hexdigest(),
                engine=dict(kickmix=version("kickmix"),numpy=np.__version__,
                            python=sys.version.split()[0],sha256=engine),
                progress=prog)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--builder",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--probe",action="store_true")
    p.add_argument("--assemble",action="store_true")
    p.add_argument("--assembly-only",action="store_true")
    p.add_argument("--seed",type=int,default=812892)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    store,receipts,builder_sha=build_store(args.builder.resolve(),args.out)
    stages=schedule()
    result={"status":"RESEARCH_ONLY","builder_sha256":builder_sha,
            "scope":"Single example decoder KMB, no official benchmark salts",
            "qubits":PHASE_WIDTH,"official_salts":None,
            "segments":len(stages),"operations":sum(receipts[s.key]["operations"] for s in stages),
            "static_paid_by_stage":{name:sum(receipts[s.key]["paid"] for s in stages if s.stage==name)
                                    for name in ("fft","extract","expand","moments","scale","phase")}}
    if not args.assembly_only:
        result["native"]=native(store,receipts,args.out,args.probe,args.seed)
        (args.out/("fused_probe_receipt.json" if args.probe else "fused_native_receipt.json")).write_text(
            json.dumps(result,indent=2)+"\n",encoding="utf-8")
    if args.assemble or args.assembly_only:
        result["full_kmb"]=concatenate(store,receipts,args.out)
        (args.out/"fused_manifest_receipt.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print({k:v for k,v in result.items() if k!="native"},flush=True)


if __name__=="__main__":
    main()
