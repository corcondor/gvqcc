"""Generate and compare streaming Wronskian phase contractions in a 900Q KMB."""
import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import struct

import kickmix as km
import numpy as np

from residues import DEGREE_LIMIT, TRACE, case, gf, sqrt, square_root_numerator


BITS = 12
WIDTH = 900
D_WORDS = DEGREE_LIMIT + 1
N_WORDS = DEGREE_LIMIT
N_START = BITS*D_WORDS
LEFT = N_START + BITS*N_WORDS
RIGHT = LEFT + BITS
WORK = RIGHT + BITS
PAD = WIDTH - 1
LAMBDA_BITS = BITS*DEGREE_LIMIT
POINT_WEIGHT = LAMBDA_BITS
DIAGONALS = POINT_WEIGHT + BITS
COINS = DIAGONALS + 2*BITS-1
CLASSICAL_BITS = COINS+BITS
PAID = frozenset((48,49,50))
POINTS,INTERPOLATION = gf.nodes(DEGREE_LIMIT)


@lru_cache(None)
def multiplication_rows(constant):
    return tuple(gf.m(constant,1<<i) for i in range(BITS))


@lru_cache(None)
def eval_rows(coefficient):
    return tuple(gf.m(coefficient,sqrt(1<<i)) for i in range(BITS))


def bits(values):
    matrix = np.asarray(values,dtype=np.uint16).T
    return ((matrix[:,None,:]>>np.arange(BITS,dtype=np.uint16)[None,:,None])&1).reshape(-1,matrix.shape[1]).astype(bool)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


class CircuitBuilder(gf.PowerBuilder):
    def __init__(self):
        super().__init__()
        self.ops = Counter()

    def g(self,k,*w,me=None,c=None):
        super().g(k,*w,me=me,c=c)
        self.ops[k] += 1

    def weights_at(self,index,interpolation=INTERPOLATION,reverse=False):
        for j,column in enumerate(interpolation[:DEGREE_LIMIT]):
            address = (DEGREE_LIMIT-1-j if reverse else j)*BITS
            for i,result in enumerate(multiplication_rows(column[index])):
                for bit in gf.bits(result):
                    self.g(66,me=POINT_WEIGHT+bit,c=address+i)
        for power in range(2*BITS-1):
            constant = gf.pw(2,power)
            for i in range(BITS):
                if TRACE[gf.m(constant,1<<i)]:
                    self.g(66,me=DIAGONALS+power,c=POINT_WEIGHT+i)

    def evaluate(self,word_count,start,parity,point,result_word):
        for i in range(parity,word_count,2):
            weight = gf.pw(point,i//2)
            for bit,value in enumerate(eval_rows(weight)):
                for target in gf.bits(value):
                    self.g(33,start+BITS*i+bit,result_word+target)

    def weighted_xor(self):
        for i in range(BITS):
            for j in range(BITS):
                self.g(33,RIGHT+j,WORK+i,c=DIAGONALS+i+j)

    def contracted(self):
        self.weighted_xor()
        for i in range(BITS):
            self.g(32,LEFT+i,WORK+i)
        self.weighted_xor()
        for _ in range(BITS):
            self.g(18,PAD)

    def materialized(self):
        self.product(LEFT,RIGHT,WORK)
        for i in range(BITS):
            self.g(16,WORK+i,c=DIAGONALS+i)
            self.g(80,WORK+i,me=COINS+i)
        for left,right,value in gf.T:
            a = gf.pivot(self,LEFT,left)
            b = gf.pivot(self,RIGHT,right)
            for j in gf.bits(value):
                self.g(32,a,b,c=COINS+j)
            gf.pivot(self,RIGHT,right)
            gf.pivot(self,LEFT,left)
        for i in range(BITS):
            self.g(64,me=COINS+i)

    def generate(self,use_projection):
        apply_phase = self.contracted if use_projection else self.materialized
        for index,point in enumerate(POINTS):
            self.weights_at(index)
            for parity in (0,1):
                self.evaluate(D_WORDS,0,parity,point,LEFT)
                self.evaluate(N_WORDS,N_START,1-parity,point,RIGHT)
                apply_phase()
                self.evaluate(N_WORDS,N_START,1-parity,point,RIGHT)
                self.evaluate(D_WORDS,0,parity,point,LEFT)
            for address in range(POINT_WEIGHT,COINS):
                self.g(64,me=address)
        # Fix the output width of the materialized reference as well.
        self.g(17,PAD)
        self.g(17,PAD)

    def write_kmb(self,path,second="N"):
        self.g(64,me=CLASSICAL_BITS-1)
        registers = {
            "D": [0x80000000+i for i in range(N_START)],
            second: [0x80000000+i for i in range(N_START,LEFT)],
            "Lambda": list(range(LAMBDA_BITS)),
        }
        with path.open("wb") as out:
            out.write(bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf"))
            arity_lengths = [len(self.a[tag]) for tag in (2,5,7,8,9)]
            out.write(struct.pack("<4I9Q",2,WIDTH,CLASSICAL_BITS,len(registers),
                                  len(self.code),*arity_lengths,0,0,0))
            for name,addresses in registers.items():
                entry = struct.pack("<II",len(name),len(addresses))+name.encode()+struct.pack(f"<{len(addresses)}I",*addresses)
                out.write(struct.pack("<QQ",0,len(entry)))
                out.write(entry)
            out.write(struct.pack("<QQ",1,len(self.code)))
            out.write(self.code)
            for j in range(2,10):
                out.write(struct.pack("<QQ",j,4*len(self.a[j])))
                self.a[j].tofile(out)
            out.write(struct.pack("<5Q",10,0,11,8,0))
        return dict(sha256=sha(path),width=WIDTH,classical_bits=CLASSICAL_BITS,
                    instructions=len(self.code),static_paid=sum(self.ops[op] for op in PAID),
                    CZ=self.ops[32],HMR=self.ops[80],reset=self.ops[18],scratch_qubits=36,
                    public_projection_points=len(POINTS),mask_coefficients=DEGREE_LIMIT)


def probe(out):
    """One shared measurement to compare the random stream after the cut."""
    builder = CircuitBuilder()
    builder.g(80,PAD,me=COINS)
    builder.write_kmb(out)
    return km.Circuit.from_file(str(out),format="kmb")


def simulate(circuit, after, seed, q_state, b_state, truth):
    q = km.array([km.q(j) for j in range(WIDTH)])
    b = km.array([km.b(j) for j in range(CLASSICAL_BITS)])
    engine = km.Simulator(batch_size=q_state.shape[1],counting_operations=True,
                          debug_print=False,seed=seed)
    engine.use_same_registers_as(circuit)
    engine.write_across_shots(q,q_state)
    engine.write_across_shots(b,b_state)
    engine.do(circuit)
    phase = engine.read_phase_flipped_across_shots()
    q_after = engine.read_across_shots(q)
    b_after = engine.read_across_shots(b)
    counts = engine.operation_statistics()
    errors = dict(state=int((q_after[:LEFT]!=q_state[:LEFT]).any(axis=0).sum()),
                  ancilla=int(q_after[LEFT:].any(axis=0).sum()),
                  mask=int((b_after[:LAMBDA_BITS]!=b_state[:LAMBDA_BITS]).any(axis=0).sum()),
                  private=int(b_after[LAMBDA_BITS:].any(axis=0).sum()),
                  phase=int(np.count_nonzero(phase!=truth)))
    engine.do(after)
    return errors,counts,phase,engine.read_across_shots(b)[COINS]


def build_and_verify(destination):
    destination.mkdir(parents=True,exist_ok=True)
    tapes = {}
    for name,optimized in (("interpolated_materialized",False),("interpolated_direct_phase",True)):
        generator = CircuitBuilder()
        generator.generate(optimized)
        path = destination/f"{name}.kmb"
        stats = generator.write_kmb(path)
        circuit = km.Circuit.from_file(str(path),format="kmb")
        if (circuit.num_qubits!=WIDTH or len(circuit)!=stats["instructions"] or
                circuit.operation_statistics().num_toffoli_like!=stats["static_paid"]):
            raise ValueError("the real KMB geometry or operation statistics differ")
        tapes[name] = (circuit,stats)
    after = probe(destination/"measurement_probe.kmb")
    import random
    rng = random.Random(202612110958)
    tested = []
    for i in range(256):
        d,n,_,_ = case(rng,i%(DEGREE_LIMIT+1))
        tested.append((d,n))
    mask_rng = np.random.default_rng(202612110958)
    data = [[*d,*([0]*(D_WORDS-len(d))),*n,*([0]*(N_WORDS-len(n)))] for d,n in tested]
    q_state = np.zeros((WIDTH,len(tested)),dtype=bool)
    q_state[:LEFT] = bits(data)
    rows = []
    for seed in (31,127):
        weights = mask_rng.integers(0,4096,size=(len(tested),DEGREE_LIMIT),dtype=np.uint16)
        b_state = np.zeros((CLASSICAL_BITS,len(tested)),dtype=bool)
        b_state[:LAMBDA_BITS] = bits(weights)
        expected = []
        for (d,n),weight in zip(tested,weights,strict=True):
            w = square_root_numerator(d,n)
            expected.append(sum(TRACE[gf.m(value,int(lam))] for value,lam in zip(w,weight))%2)
        truth = np.asarray(expected,dtype=bool)
        row = dict(seed=seed,input_sha256=hashlib.sha256(np.packbits(q_state).tobytes()+
                                                       np.packbits(b_state).tobytes()).hexdigest())
        measurements = []
        for name,(circuit,stats) in tapes.items():
            errors, counts, phase, coin = simulate(circuit,after,seed,q_state,b_state,truth)
            if any(errors.values()) or counts.num_toffoli_like!=stats["static_paid"]*len(tested):
                raise ValueError(f"Native phase or paid failed for {name}: {errors}")
            row[name] = dict(errors=errors,paid_per_shot=counts.num_toffoli_like/len(tested))
            measurements.append((phase,coin))
        if not all(np.array_equal(a,b) for a,b in zip(*measurements,strict=True)):
            raise ValueError("the same-seed circuits do not retain the phase and measurement stream")
        rows.append(row)
    result = dict(shots=2*len(tested),width=WIDTH,engine="Native KickMix",
                  circuits={name:stats for name,(_,stats) in tapes.items()},
                  matched_phase_mismatches=0,post_cut_measurement_mismatches=0,batches=rows)
    (destination/"native.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    build_and_verify(parser.parse_args().destination)
