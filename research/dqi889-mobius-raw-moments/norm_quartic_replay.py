#!/usr/bin/env python3
"""Pair signed-moment phase circuits on a common norm count and mask ABI."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from random import Random
import json
import struct
import subprocess
from tempfile import TemporaryDirectory

import kickmix as km
import numpy as np

from cartier_raw_abi import direct_phase, moments
from cartier_tail_kmb import PhaseTape
from fused_pade_replay import COLHEAD, MAGIC, REGISTERS, packet, to_bits
from norm_counts_kmb import (
    BASES, CLASSES, DEGREES, MASK, WIDTH, bitplanes, enc,
    norm_front, polynomial, write_word,
)
from streamed_cyclic_phase import EXP, N, bitdual, inv, mul, power

COUNT = tuple(range(420,426))
PHASE_WORK = (498,688)
PRIVATE = 13
SCOPE = (
    "One public norm class. Exact multiplicity guard from supplied bitplanes or G. "
    "Either eight weighted local moments or p1,p3 and four weighted local moments. "
    "Arbitrary mask phase for multiplicity four, identity on other counts."
)


def build(builder, directory, klass, family, variant):
    name = f"{family}-{variant}-{klass}"
    section = directory / (name+".columns")
    run = subprocess.run([str(builder),variant,str(klass),str(section)],
                         check=True,capture_output=True,text=True)
    phase_ops,phase_paid = map(int,run.stdout.split())
    data = section.read_bytes()
    sizes = COLHEAD.unpack_from(data)
    parts = []
    j = COLHEAD.size
    for size in sizes:
        parts.append(data[j:j+size])
        j+=size
    assert j==len(data) and sizes[0]==phase_ops and sizes[1]//4==phase_paid
    section.unlink()

    t = PhaseTape()
    if family=="G":
        norm_front(t,{klass:COUNT})
    else:
        bitplanes(t,True,{klass:COUNT})
    count = [bytes(t.ops)]+[t.a[j].tobytes() for j in range(2,10)]
    all_count_paid = 2*len(t.a[2])
    # Appending X twice retains the declared physical resource width.
    t = PhaseTape()
    t.gate(0x11,888)
    t.gate(0x11,888)
    sentinel = [bytes(t.ops)]+[t.a[j].tobytes() for j in range(2,10)]
    planes = [b"".join(x) for x in zip(count,parts,count,sentinel,strict=True)]
    sizes = [len(x) for x in planes]
    header = MAGIC+struct.pack("<4I9Q",2,WIDTH,MASK+PRIVATE,4165,sizes[0],
                                *(sizes[j]//4 for j in (1,4,6,7,8)),0,0,0)
    kmb = directory/(name+".kmb")
    with kmb.open("wb") as f:
        f.write(header+REGISTERS)
        for j,col in enumerate(planes,1):
            f.write(packet(j,len(col)))
            f.write(col)
        f.write(packet(10,0)+packet(11,8)+bytes(8))
    weighted = variant.startswith("weighted-")
    work_bits = PHASE_WORK[1]-PHASE_WORK[0] + (177 if weighted else 0)
    return kmb,dict(sha256=sha256(kmb.read_bytes()).hexdigest(),qubits=WIDTH,operations=sizes[0],
                    count_roundtrip_paid=all_count_paid,phase_paid=phase_paid,
                    static_paid=sizes[1]//4,phase_work_bits=work_bits)


def panel(klass,seed):
    rng = Random(20261210+klass+8191*seed)
    rs=[]
    for c in [*range(36),*[4]*36]:
        local = rng.sample(range(klass,N,63),c)
        if c!=35:
            between = rng.sample([j for j in range(N) if j%63!=klass],rng.randrange(36-c))
        else:
            between=[]
        if c==4 and len(rs)%2==0:
            # An invertible H_4 with the first three leading moments all zero.
            support=[]
            for j in local:
                x = EXP[j]
                d = x
                for k in local:
                    if k!=j:
                        d = mul(d,x^EXP[k])
                support.append((j,inv(d)))
            assert moments(support,3)==[0,0,0]
        else:
            support = [(j,rng.randrange(1,4096)) for j in local]
        rs.append((support,between))
    bits = np.random.default_rng(seed+klass+981).integers(0,4096,(len(rs),N),dtype=np.uint16)
    for j,(support,_) in enumerate(rs):
        if j%23==0:
            bits[j,:]=0
        elif len(support)==4 and j%23==1:
            bits[j,:]=0
            pos,value=support[0]
            bits[j,pos]=value & -value
        elif len(support)==4 and j%23==2:
            bits[j,:]=[bitdual(mul(71,power(x,71))) for x in EXP[:N]]
    return rs,bits


def expect_case(support,mask):
    return direct_phase(support,mask) if len(support)==4 else 0


def physical_case(support,between,family,weighted,rng):
    count=[0]*63
    for j in [*(i for i,_ in support),*between]:
        count[j%63]+=1
    q=[rng.randrange(2) for _ in range(840)]+[0]*49
    if family=="G":
        roots = [u for u,c in zip(CLASSES,count,strict=True) for _ in range(c)]
        for j,value in enumerate(polynomial(roots,35)):
            write_word(q,12*j,value,12)
    else:
        for k,(base,d) in enumerate(zip(BASES,DEGREES,strict=True)):
            roots = [u for u,c in zip(CLASSES,count,strict=True) if c>>k&1]
            for j,value in enumerate(polynomial(roots,d)):
                write_word(q,base+6*j,enc(value),6)
    q[COUNT[0]:COUNT[-1]+1]=[0]*6
    q[PHASE_WORK[0]:PHASE_WORK[1]]=[0]*(PHASE_WORK[1]-PHASE_WORK[0])
    if weighted:
        q[712:]=[0]*(WIDTH-712)
        addresses = (450,462,474,486,426,438,688,700)
        for start,value in zip(addresses,moments(support,8),strict=True):
            write_word(q,start,value,12)
    else:
        for j,k in enumerate((1,3)):
            value=0
            for pos,_ in support:
                value ^= power(EXP[pos],k)
            write_word(q,426+12*j,value,12)
        for j,value in enumerate(moments(support,4)):
            write_word(q,450+12*j,value,12)
    return q


def replay(kmb, shape, klass, family, variant, seed):
    weighted = variant.startswith("weighted-")
    rng = Random(998+seed)
    cs,mask = panel(klass,seed)
    ini = np.array([physical_case(a,b,family,weighted,rng) for a,b in cs],dtype=bool).T
    wanted = np.array([expect_case(a,ms) for (a,_),ms in zip(cs,mask,strict=True)],dtype=bool)
    maskbits=to_bits(mask)
    n=len(wanted)
    circuit = km.Circuit.from_file(str(kmb),format="kmb")
    sim = km.Simulator(batch_size=n,counting_operations=True,seed=seed)
    qs = km.array([km.q(i) for i in range(WIDTH)])
    ms = km.array([km.b(i) for i in range(MASK)])
    cs_tmp = km.array([km.b(i) for i in range(MASK,MASK+PRIVATE)])
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(qs,ini)
    sim.write_across_shots(ms,maskbits)
    sim.do(circuit)
    actual = sim.read_phase_flipped_across_shots()
    changed = sim.read_across_shots(qs)^ini
    work = changed[712:] if weighted else changed[840:]
    end_data = changed[688:712] if weighted else changed[688:840]
    err=dict(phase=int((actual^wanted).sum()),
             input_and_untouched=int(np.concatenate([changed[:420],changed[426:498],
                                                     end_data]).any(axis=0).sum()),
             count_restoration=int(changed[420:426].any(axis=0).sum()),
             work=int(np.concatenate([changed[498:688],work]).any(axis=0).sum()),
             public_mask=int((sim.read_across_shots(ms)^maskbits).any(axis=0).sum()),
             private_classical=int(sim.read_across_shots(cs_tmp).any(axis=0).sum()))
    assert not any(err.values()), (klass,family,seed,err,
                                  np.flatnonzero(actual^wanted).tolist(),
                                  np.flatnonzero(changed.any(axis=0)).tolist())
    st = sim.operation_statistics()
    paid=int(st.num_toffoli_like)
    assert paid==n*shape["static_paid"]
    return dict(seed=seed,shots=n,enabled_four=sum(len(a)==4 for a,_ in cs),
                zero_three_leading_moments=sum(len(a)==4 and moments(a,3)==[0,0,0] for a,_ in cs),
                phase_ones=int(wanted.sum()),errors=err,mean_paid=paid/n,
                input_sha256=sha256(ini.tobytes()+maskbits.tobytes()+wanted.tobytes()).hexdigest(),
                native_stats=dict(st))


def main(builder,out):
    out.mkdir(parents=True,exist_ok=True)
    rec=dict(scope=SCOPE,num_classes_replayed=3,circuits=[],official_salts=None,
             supplied_inputs_include_local_moments=True)
    for klass in (0,7,62):
        for family in ("bitplanes","G"):
            for variants in (("full","subfield"),("weighted-full","weighted-subfield")):
                paired=[]
                for variant in variants:
                    kmb, shape = build(builder,out,klass,family,variant)
                    raw=dict(class_index=klass,family=family,variant=variant,**shape,
                             native=[replay(kmb,shape,klass,family,variant,seed) for seed in (17,73)])
                    paired.append(raw)
                    rec["circuits"].append(raw)
                    print(klass,family,variant,shape,flush=True)
                assert [v["input_sha256"] for v in paired[0]["native"]] == [
                    v["input_sha256"] for v in paired[1]["native"]]
    (out/"quartic_receipt.json").write_text(json.dumps(rec,indent=2)+"\n",encoding="utf-8")


def sweep(builder,out):
    out.mkdir(parents=True,exist_ok=True)
    records=[]
    with TemporaryDirectory(dir=out) as scratch:
        for klass in range(63):
            kmb,shape=build(builder,Path(scratch),klass,"bitplanes","weighted-subfield")
            result=replay(kmb,shape,klass,"bitplanes","weighted-subfield",17)
            records.append(dict(class_index=klass,**shape,native=result))
            kmb.unlink()
    receipt=dict(scope=SCOPE,configuration="bitplanes + weighted-subfield, one public class per KMB",
                 class_count=len(records),shots=sum(v["native"]["shots"] for v in records),
                 classes=records)
    (out/"quartic_all_classes_receipt.json").write_text(
        json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print("classes",len(records),"native shots",receipt["shots"],flush=True)


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--builder",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--all-classes",action="store_true",
                   help="Check the optimized weighted ABI in every public class")
    args = p.parse_args()
    (sweep if args.all_classes else main)(args.builder.resolve(),args.out.resolve())
