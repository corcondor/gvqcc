"""Track which coordinates feed the packed products in the physical normalizer."""

import argparse
import json
import mmap
from pathlib import Path

from integrate_polynomial_karatsuba import (ANCESTOR_BLOB, ARCHIVE, BASE, BODY_START, PROJECT,
                                            ROOT, SEAMS, STEM, WIRING, active_cut, map_boundaries,
                                            measure_module)
from audit_basis import Tape
from phase_projection import read_rows, read_shared_parent
from polynomial_karatsuba import Basis, bits, parse, word_geometry


WORK = ROOT/"work/wronskian_phase/locator-weight-full"
START = 17090650
ENDS = ((17136813,17163814), (17244222,17270742), (17359166,17386271),
        (17463573,17490881), (17553737,17580517), (17630665,17657540),
        (17695139,17722209))
AFFINE = (1 << 901)-1


def rank(forms):
    basis = Basis()
    for form in forms:
        basis.add(form)
    return len(basis.vectors)


def linear_forms(chart, cut, key):
    edges = chart["edges"]
    registers = [int(v,16) for v in edges.get(cut,edges.get(str(cut)))[key]["columns"]]
    out = [0]*max(v.bit_length() for v in registers)
    for q,word in enumerate(registers[:900]):
        for bit in bits(word):
            out[bit] |= 1<<q
    return out


def track(tape, start, cuts):
    state = [1<<q for q in range(900)]
    product_ports = {}
    measurements = {}
    classical_epoch = 0
    points = sorted({start,*cuts})
    geometry = tape.geometry(points)
    frames = {start:tuple(state)}
    for lo,hi in zip(points,points[1:]):
        for opcode,left,right,target,measurement,guard in read_rows(tape,lo,hi,geometry):
            if opcode == 33:
                state[right] ^= state[left]
            elif opcode == 34:
                state[left],state[right] = state[right],state[left]
            elif opcode == 17:
                state[left] ^= 1<<900
            elif opcode in (18,80):
                state[left] = 0
                if opcode==80:
                    measurements[measurement] = measurements.get(measurement,0)+1
            elif opcode==49:
                a,b = state[left],state[right]
                if a==b or b==1<<900:
                    state[target] ^= a
                elif a==1<<900:
                    state[target] ^= b
                elif a and b:
                    key = tuple(sorted((a,b)))
                    number = product_ports.setdefault(key,901+len(product_ports))
                    state[target] ^= 1<<number
            elif opcode == 161:
                if state[left]:
                    key = ("classical control",classical_epoch,guard,measurements.get(guard,0),state[left])
                    number = product_ports.setdefault(key,901+len(product_ports))
                    state[right] ^= 1<<number
            elif opcode in (64,194):
                classical_epoch += 1
            elif opcode in (144,160,176):
                # Diagonal phases leave the Q values unchanged.
                continue
            else:
                raise ValueError(f"Unsupported value/phase effect at {opcode}")
        frames[hi] = tuple(state)
    return frames,product_ports


def relation(ports, locator):
    form = [x & ((1<<900)-1) for x in ports]
    affine = rank(form)
    joint = rank(form+locator)
    return dict(input_rank=affine, joint_locator_rank=joint,
                intersection=affine+rank(locator)-joint)


def analyze(tape, locator, move, sha, endpoint=None):
    spans=[(move(a-90),move(b+110)) for a,b in ENDS]
    geometry=tape.geometry([x for segment in spans for x in segment])
    local=[]
    for (a,b),(lo,hi) in zip(ENDS,spans,strict=True):
        begin,end,rows=active_cut(list(read_rows(tape,lo,hi,geometry)),lo,move(a),move(b))
        _,left,right,output,tensor=word_geometry(parse(rows))
        delta=sum(((tensor[1][1][0]>>q)&1)<<i for i,q in enumerate(output[:12]))
        local.append((begin,end,left,right,delta))
    start=move(START)
    frames,products=track(tape,start,[a for a,*_ in local])
    empty,_=track(tape,move(16820000),[start])
    zeros=[i for i,v in enumerate(empty[start]) if not v]
    if endpoint is not None:
        end = move(17754780)
        all_frames,_=track(tape,start,[end])
        for source, row in zip(locator,endpoint,strict=True):
            value = 0
            for q in bits(row):
                value ^= all_frames[end][q]
            if value & ~(1<<900) != source:
                raise ValueError("The locator ports depend on normalization or measurement")
    report=[]
    combined={"left":[],"right":[]}
    for begin,end,left,right,delta in local:
        inputs={"left":[frames[begin][q] for q in left],
                "right":[frames[begin][q] for q in right]}
        for key,xs in inputs.items():
            combined[key].extend(xs)
        report.append(dict(start=begin,end=end,delta=delta,nonlinear={key:sum(x>AFFINE for x in xs)
                            for key,xs in inputs.items()},
                            locator_overlap={key:relation(xs,locator) for key,xs in inputs.items()},
                            coordinates={k:[hex(x) for x in xs] for k,xs in inputs.items()}))
    return dict(start=start,sha256=sha,locator_rank=rank(locator),sites=report,clean_at_start=zeros,
                symbolic_locator_round_trip=endpoint is not None,
                locator=[hex(x) for x in locator],
                products_before_last=len(products),
                combined={k:dict(relation(v,locator),affine=len([x for x in v if x<=AFFINE]))
                          for k,v in combined.items()})


def run(decoder,out,parent):
    if parent is None:
        chart=json.loads((WORK/"normalization-seam.json").read_text(encoding="utf-8"))
        locator=linear_forms(chart,START,"locator")
        with decoder.open("rb") as fh, mmap.mmap(fh.fileno(),0,access=mmap.ACCESS_READ) as mm:
            result=analyze(Tape(mm,len(mm)),locator,lambda x:x,None)
    else:
        from normalization_seam import locus

        measure_module(PROJECT)
        tape,_,_=read_shared_parent(parent,WIRING,expected_sha=BASE,expected_bytes=None)
        inputs = {START,19107119,16820000,17754780,*(x for a,b in ENDS for x in (a-90,a,b,b+110))}
        positions = map_boundaries(ARCHIVE/(STEM+"_delta.zip"),[SEAMS+BODY_START+x for x in inputs])
        move=lambda n:positions[SEAMS+BODY_START+n]-SEAMS
        chart=json.loads((WORK/"paired-physical-chart.json").read_text(encoding="utf-8"))
        maps=locus(chart,tape,move(19107119),move(START),{move(START),move(17754780)})
        locator=linear_forms(maps,move(START),"locator")
        endpoint=linear_forms(maps,move(17754780),"locator")
        result=analyze(tape,locator,move,BASE,endpoint)
    out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    for row in result["sites"]:
        print(row["delta"],row["nonlinear"],row["locator_overlap"],flush=True)
    print(result["combined"],"clean work",len(result["clean_at_start"]),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--decoder",type=Path,default=ANCESTOR_BLOB)
    parser.add_argument("--parent",type=Path)
    parser.add_argument("--out",type=Path,default=WORK/"normalization-block-inputs.json")
    args=parser.parse_args()
    run(args.decoder,args.out,args.parent)
