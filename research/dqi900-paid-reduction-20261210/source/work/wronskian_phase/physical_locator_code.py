"""Extract the locator and amplitude linear codes from the native Chien walk."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
import mmap
from pathlib import Path

import numpy as np

from full_residue_phase import find_cells
from integrate_polynomial_karatsuba import ANCESTOR_BLOB, ROOT
from phase_projection import read_rows
from polynomial_karatsuba import Basis
from audit_basis import Tape


@dataclass
class Walk:
    bits: list
    conditional: list
    one: int

    @classmethod
    def initialize(cls,width):
        return cls([1 << j for j in range(width)], [False]*width, 1 << width)

    def gate(self,row):
        op,a,b,t,_,_ = row
        if op == 33:
            self.bits[b] ^= self.bits[a]
            self.conditional[b] |= self.conditional[a]
        elif op == 34:
            self.bits[a],self.bits[b] = self.bits[b],self.bits[a]
            self.conditional[a],self.conditional[b] = self.conditional[b],self.conditional[a]
        elif op == 17:
            self.bits[a] ^= self.one
        elif op in (18,80):
            self.bits[a] = 0
            self.conditional[a] = False
        elif op & 127 == 33:
            self.conditional[b] = True
        elif op & 127 == 34:
            self.conditional[a] = self.conditional[b] = True
        elif op & 127 in (17,18,80):
            self.conditional[a] = True
        elif op & 127 in (49,50):
            raise ValueError("A nonlinear gate remains between the root-test macros")


def subspace(vectors):
    base = Basis()
    for v in vectors:
        base.add(v)
    return base


def audit(tape,cell_path,limit):
    table = np.loadtxt(cell_path,dtype=int)
    sites = list(find_cells(tape,cell_path,body_start=0))[:limit]
    geometry = tape.geometry([p for a,b,_,_ in sites for p in (a,b)])
    walk = Walk.initialize(900)
    cursor = sites[0][0]
    all_locator,all_payload,output,gaps = [],[],[],Counter()
    for index,(a,b,rows,cell) in enumerate(sites):
        for row in read_rows(tape,cursor,a,geometry):
            gaps[row[0]] += 1
            walk.gate(row)
        origin = a-cell.swaps_in[0]
        first,last = map(int,table[index,:2])
        root_ops = rows[first-origin:last-origin+1]
        phase = next(j for j,row in enumerate(root_ops) if row[0]==48)
        locator = tuple(dict.fromkeys(row[1] for row in root_ops[:phase] if row[0]==17))
        if len(locator)!=12:
            raise ValueError("The roots are not computed by twelve binary linear forms")
        clean_locator = not any(walk.conditional[q] for q in locator)
        clean_payload = not any(walk.conditional[q] for q in cell.amplitude)
        locator_bits = [walk.bits[q] for q in locator]
        payload = [walk.bits[q] for q in cell.amplitude]
        if clean_locator:
            all_locator.extend(v & (walk.one-1) for v in locator_bits)
        if clean_payload:
            all_payload.extend(v & (walk.one-1) for v in payload)
        output.append(dict(index=index,entry=a,exit=b,locator=locator,amplitude=cell.amplitude,
                           locator_forms=[hex(x) for x in locator_bits] if clean_locator else None,
                           payload_forms=[hex(x) for x in payload] if clean_payload else None))
        cursor = b
    bases = [subspace(rows) for rows in (all_locator,all_payload,all_locator+all_payload)]
    return dict(start=sites[0][0],width=900,locator_rank=len(bases[0].vectors),
                payload_rank=len(bases[1].vectors),joint_rank=len(bases[2].vectors),
                gaps=dict(gaps),sites=output)


def run(out,decoder,limit):
    import hashlib

    with decoder.open("rb") as handle:
        if hashlib.file_digest(handle,"sha256").hexdigest() != (
                "a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571"):
            raise ValueError("Unexpected physical decoder body")
        storage=mmap.mmap(handle.fileno(),0,access=mmap.ACCESS_READ)
        tape=Tape(storage,len(storage))
        result=audit(tape,ROOT/"work/norm900/baseline-phase-cells.tsv",limit)
    out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print({key:value for key,value in result.items() if key!="sites"},flush=True)
    print("Affine sites",*[sum(row[k] is not None for row in result["sites"]) for k in ("locator_forms","payload_forms")],
          flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--decoder",type=Path,default=ANCESTOR_BLOB)
    p.add_argument("--limit",type=int,default=73)
    a=p.parse_args()
    run(a.out,a.decoder,a.limit)
