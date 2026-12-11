"""Apply any public linear phase functional of the full 35-by-34 product."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import struct

import kickmix as km
import numpy as np

from native_phase import bits as bit_matrix, multiplication_rows
from residues import TRACE, gf, product


A, B = 35, 34
WIDTH = 900
WORD = 12
OUTPUT = A+B-1
LEFT = WORD*(A+B)
RIGHT = LEFT+WORD
PAIRING = RIGHT+WORD
WEIGHT = WORD*OUTPUT
MASK = WEIGHT+WORD
CLASSICAL = MASK+2*WORD-1
REGS = {
    "Numerator": [0x80000000+i for i in range(WORD*A)],
    "Cofactor": [0x80000000+i for i in range(WORD*A, LEFT)],
    "ProductDual": list(range(WEIGHT)),
}


def polynomial_branches():
    a_even, a_odd = [(j,) for j in range(0,A,2)], [(j,) for j in range(1,A,2)]
    b_even, b_odd = [(A+j,) for j in range(0,B,2)], [(A+j,) for j in range(1,B,2)]
    mixed = lambda even, odd: [(*row, *(odd[j] if j<len(odd) else ())) for j,row in enumerate(even)]
    return ((a_even,b_even,(0,1)),
            (a_odd,b_odd,(1,2)),
            (mixed(a_even,a_odd),mixed(b_even,b_odd),(1,)))


class Emitter(gf.PowerBuilder):
    def __init__(self):
        super().__init__()
        self.histogram = Counter()

    def g(self, code, *wires, me=None, c=None):
        self.histogram[code] += 1
        super().g(code,*wires,me=me,c=c)

    def evaluation(self, polynomial, point, target):
        for degree, word_indices in enumerate(polynomial):
            for word in word_indices:
                for i, column in enumerate(multiplication_rows(gf.pw(point,degree))):
                    for j in gf.bits(column):
                        self.g(33,WORD*word+i,target+j)

    def weight(self, coefficients, offsets, point_index):
        for i, row in enumerate(coefficients):
            columns = multiplication_rows(row[point_index])
            for offset in offsets:
                output = 2*i+offset
                if output >= OUTPUT:
                    continue
                for a, column in enumerate(columns):
                    for b in gf.bits(column):
                        self.g(66,me=WEIGHT+b,c=WORD*output+a)
        for diag in range(2*WORD-1):
            for i in range(WORD):
                if TRACE[gf.m(gf.pw(2,diag),1<<i)]:
                    self.g(66,me=MASK+diag,c=WEIGHT+i)

    def phase_pairing(self):
        for i in range(WORD):
            for j in range(WORD):
                self.g(33,RIGHT+j,PAIRING+i,c=MASK+i+j)
        for i in range(WORD):
            self.g(32,LEFT+i,PAIRING+i)
        for i in reversed(range(WORD)):
            for j in reversed(range(WORD)):
                self.g(33,RIGHT+j,PAIRING+i,c=MASK+i+j)

    def generate(self):
        sizes = []
        for left, right, offsets in polynomial_branches():
            size = len(left)+len(right)-1
            points, rows = gf.nodes(size)
            sizes.append(size)
            for j, point in enumerate(points):
                self.weight(rows, offsets, j)
                self.evaluation(left,point,LEFT)
                self.evaluation(right,point,RIGHT)
                self.phase_pairing()
                self.evaluation(right,point,RIGHT)
                self.evaluation(left,point,LEFT)
                for k in range(WEIGHT,CLASSICAL):
                    self.g(64,me=k)
        # Give the direct physical artifact a 900-qubit interface.
        self.g(18,WIDTH-1)
        return sizes

    def write_kmb(self, path):
        with path.open("wb") as handle:
            handle.write(bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf"))
            sizes = [len(self.a[tag]) for tag in (2,5,7,8,9)]
            handle.write(struct.pack("<4I9Q",2,WIDTH,CLASSICAL,len(REGS),len(self.code),*sizes,0,0,0))
            for name, address in REGS.items():
                record = struct.pack("<II",len(name),len(address))+name.encode()+struct.pack(f"<{len(address)}I",*address)
                handle.write(struct.pack("<QQ",0,len(record)))
                handle.write(record)
            handle.write(struct.pack("<QQ",1,len(self.code)))
            handle.write(self.code)
            for tag in range(2,10):
                handle.write(struct.pack("<QQ",tag,4*len(self.a[tag])))
                self.a[tag].tofile(handle)
            handle.write(struct.pack("<5Q",10,0,11,8,0))


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    emitter = Emitter()
    sizes = emitter.generate()
    path = out/"Karatsuba35x34PublicPhase900.kmb"
    emitter.write_kmb(path)
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle,"sha256").hexdigest()
    circuit = km.Circuit.from_file(str(path),format="kmb")
    rng = np.random.default_rng(99173534)
    q = km.array([km.q(j) for j in range(WIDTH)])
    b = km.array([km.b(j) for j in range(CLASSICAL)])
    saved = []
    for seed in (16431,32825,36997,2848782):
        random_words = rng.integers(4096,size=(256,A+B+OUTPUT),dtype=np.uint16)
        q_state = np.zeros((WIDTH,256),dtype=bool)
        q_state[:LEFT] = bit_matrix(random_words[:,:A+B])
        mask_state = np.zeros((CLASSICAL,256),dtype=bool)
        mask_state[:WEIGHT] = bit_matrix(random_words[:,A+B:])
        expected = []
        for row in random_words:
            direct = product(list(map(int,row[:A])),list(map(int,row[A:A+B])))
            expected.append(bool(sum(TRACE[gf.m(x,int(weight))]
                                     for x,weight in zip(direct,row[A+B:])) % 2))
        sim = km.Simulator(batch_size=256,counting_operations=True,debug_print=False,seed=seed)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(q,q_state)
        sim.write_across_shots(b,mask_state)
        sim.do(circuit)
        errors = dict(phase=int(np.count_nonzero(sim.read_phase_flipped_across_shots()!=expected)),
                      value=int(np.count_nonzero((sim.read_across_shots(q)!=q_state).any(axis=0))),
                      classical=int(np.count_nonzero((sim.read_across_shots(b)!=mask_state).any(axis=0))))
        record = dict(shots=256,measurement_seed=seed,errors=errors,
                      executed_paid=sim.operation_statistics().num_toffoli_like)
        if any(errors.values()):
            raise ValueError(f"Native rectangular-product phase mismatch: {record}")
        saved.append(record)
    receipt = dict(sha256=digest,qubits=circuit.num_qubits,words=[A,B,OUTPUT],
                   operation="public dual phase of the full product", instructions=len(circuit),
                   used_helpers=36,multipoint_evaluations=sizes,shots=1024,
                   static_paid=circuit.operation_statistics().num_toffoli_like,batches=saved)
    (out/"rectangular-native.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    run(parser.parse_args().out)
