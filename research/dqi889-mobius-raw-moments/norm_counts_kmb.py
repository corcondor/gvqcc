#!/usr/bin/env python3
"""Reversible norm multiplicities, with the published six-plane ABI."""
from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from random import Random
import json
import struct

import kickmix as km
import numpy as np

from cartier_tail_kmb import PhaseTape
from fused_pade_replay import MAGIC, REGISTERS, packet
from streamed_cyclic_phase import EXP, N, mul, power

WIDTH = 889
MASK = 12 * N
MEASUREMENT = MASK
DEGREES = (35, 17, 8, 4, 2, 1)
BASES = tuple(6 * sum(DEGREES[:i]) for i in range(6))
PLANES_OUT = 402
NORM_OUT = 420
SCRATCH = tuple(range(840, 845))
# The exact projected GF(64) basis from 6a42938's native_bitplanes.py.
PROJECTION = (0, 1, 2, 3, 5, 6)
COMPLEMENT = tuple(i for i in range(12) if i not in PROJECTION)
CLASSES = tuple(EXP[65*j] for j in range(63))
PINNED = "0d9a21d806841fe0957dc69329dc12a4fe8e04d67eac3b8f7b9a6a0fe86b6cf4"


def enc(value):
    return sum((value>>i&1)<<j for j,i in enumerate(PROJECTION))


DECODE = {enc(x):x for x in range(4096) if power(x,64)==x}
assert len(DECODE)==64


@lru_cache(None)
def multiplication_columns(constant):
    return tuple(enc(mul(constant, DECODE[1<<j])) for j in range(6))


def flips(tape, word, value):
    for j,q in enumerate(word):
        if value>>j&1:
            tape.gate(0x11,q)


def add_scale(tape, source, target, factor):
    for q,column in zip(source,multiplication_columns(factor),strict=True):
        for j,t in enumerate(target):
            if column>>j&1:
                tape.cx(q,t)


def release_and(tape, output, left, right):
    tape.gate(0x50,output,MEASUREMENT)
    tape.gate(0xA0,left,right,MEASUREMENT)


def xor_zero(tape, word, dest, scratch=SCRATCH):
    """XOR the zero test into a possibly occupied output bit."""
    flips(tape,word,(1<<len(word))-1)
    path = [(word[0],word[1],scratch[0])]
    for j in range(2,len(word)):
        path.append((scratch[j-2],word[j],scratch[j-1]))
    for a,b,t in path:
        tape.cc(a,b,t)
    tape.cx(path[-1][2],dest)
    for a,b,t in reversed(path):
        release_and(tape,t,a,b)
    flips(tape,word,(1<<len(word))-1)
    tape.gate(0x40,MEASUREMENT)


def taylor_shift(tape, words, shift):
    """In-place Taylor shift of a monic polynomial, low coefficients first."""
    if shift==0:
        return
    degree = len(words)
    for i,target in enumerate(words):
        for j in range(i+1,degree):
            if i&j==i:
                add_scale(tape,words[j],target,power(shift,j-i))
        if i&degree==i:
            flips(tape,target,enc(power(shift,degree-i)))


def visit_value(tape, words, previous, point):
    """Update only the constant word from B(previous) to B(point)."""
    for k in range(1,len(words)):
        c = power(previous,k)^power(point,k)
        if c:
            add_scale(tape,words[k],words[0],c)
    k = len(words)
    flips(tape,words[0],enc(power(previous,k)^power(point,k)))


def linear_polynomial_plane(tape, word, target, scratch=SCRATCH):
    """Decode B_5(Y)=Y+a_0 by sharing equality prefixes."""
    labels = {enc(u):target+6*j for j,u in enumerate(CLASSES)}

    def visit(prefix, index, label):
        if index==6:
            if label in labels:
                tape.cx(prefix,labels[label])
            return
        q,t = word[index],scratch[index-1]
        tape.cc(prefix,q,t)
        visit(t,index+1,label|(1<<index))
        # The other child is prefix XOR (prefix AND q).
        tape.cx(prefix,t)
        visit(t,index+1,label)
        tape.cx(prefix,t)
        release_and(tape,t,prefix,q)

    visit(word[0],1,1)
    tape.gate(0x11,word[0])
    visit(word[0],1,0)
    tape.gate(0x11,word[0])
    tape.gate(0x40,MEASUREMENT)


def bitplanes(tape, optimized, destinations=None, degree_bases=BASES):
    """XOR six count bits for each requested public norm class.

    destinations maps a public class index to six output IDs. None gives the
    original 378 dirty targets. All coefficient word IDs follow the pinned ABI.
    """
    full = destinations is None
    if full:
        destinations = {j:tuple(range(PLANES_OUT+6*j,PLANES_OUT+6*j+6))
                        for j in range(63)}
    for b,(base,d) in enumerate(zip(degree_bases,DEGREES,strict=True)):
        words = [tuple(range(base+6*i,base+6*i+6)) for i in range(d)]
        if optimized and full and d==1:
            linear_polynomial_plane(tape,words[0],PLANES_OUT+b)
            continue
        previous = 0
        for j,output in destinations.items():
            point = CLASSES[j]
            if optimized:
                visit_value(tape,words,previous,point)
            else:
                taylor_shift(tape,words,previous^point)
            xor_zero(tape,words[0],output[b])
            previous = point
        if optimized:
            visit_value(tape,words,previous,0)
        else:
            taylor_shift(tape,words,previous)


def norm_front(tape, destinations=None, base=0):
    """XOR exact counts from G directly, using the clean subfield complements."""
    if destinations is None:
        destinations = {j:tuple(range(NORM_OUT+6*j,NORM_OUT+6*j+6))
                        for j in range(63)}
    words = [tuple(base+12*i+p for p in PROJECTION) for i in range(35)]
    free = [base+12*i+p for i in range(35) for p in COMPLEMENT]
    decode = PhaseTape()
    for i in range(35):
        for r,q in enumerate(words[i]):
            lift = DECODE[1<<r]
            for p in COMPLEMENT:
                if lift>>p&1:
                    decode.cx(q,base+12*i+p)
    append_linear(tape,decode)
    previous = 0
    for j,output in destinations.items():
        point = CLASSES[j]
        taylor_shift(tape,words,previous^point)
        controls = [q for word in words for q in word]
        flips(tape,controls,(1<<len(controls))-1)
        chain = [(controls[0],controls[1],free[0])]
        chain.extend((free[k-2],controls[k],free[k-1]) for k in range(2,len(controls)))
        for i,(a,b,t) in enumerate(chain,2):
            tape.cc(a,b,t)
            if i%6==0:
                threshold = i//6
                for digit in range(6):
                    if threshold%(1<<digit)==0:
                        tape.cx(t,output[digit])
        for a,b,t in reversed(chain):
            release_and(tape,t,a,b)
        flips(tape,controls,(1<<len(controls))-1)
        tape.gate(0x40,MEASUREMENT)
        previous = point
    taylor_shift(tape,words,previous)
    append_linear(tape,decode,reverse=True)


def append_linear(tape, linear, reverse=False):
    assert len(linear.a[5])==len(linear.ops) and set(linear.ops)<={0x21}
    pairs = list(zip(linear.a[5],linear.a[6],strict=True))
    for a,b in reversed(pairs) if reverse else pairs:
        tape.cx(a,b)


def serialize(tape, path, private=1):
    tape.gate(0x11,WIDTH-1)
    tape.gate(0x11,WIDTH-1)
    p = [bytes(tape.ops),*(tape.a[i].tobytes() for i in range(2,10))]
    sizes = [len(x) for x in p]
    header = MAGIC + struct.pack("<4I9Q",2,WIDTH,MASK+private,4165,sizes[0],
                                 *(sizes[i]//4 for i in (1,4,6,7,8)),0,0,0)
    with path.open("wb") as out:
        out.write(header+REGISTERS)
        for i,col in enumerate(p,1):
            out.write(packet(i,len(col)))
            out.write(col)
        out.write(packet(10,0)+packet(11,8)+bytes(8))
    h = sha256(path.read_bytes()).hexdigest()
    return dict(sha256=h,qubits=WIDTH,operations=sizes[0],static_paid=sizes[1]//4)


def polynomial(roots, capacity):
    p = [1]
    for u in roots:
        nxt = [0]*(len(p)+1)
        for a,b in enumerate(p):
            nxt[a]^=mul(u,b)
            nxt[a+1]^=b
        p = nxt
    return [0]*(capacity-(len(p)-1))+p[:-1]


def write_word(q, base, value, width):
    for j in range(width):
        q[base+j] = (value>>j)&1


def cases(seed):
    rng = Random(seed)
    rows = []
    for w in range(36):
        for kind in range(4):
            j = (w+seed)%63
            pool = (range(N), range(j,N,63), range(71,N), range(N))
            xs = rng.sample(pool[kind],w)
            count = [0]*63
            for x in xs:
                count[x%63]+=1
            rows.append((f"w{w}-shape{kind}",count))
    return rows


def decode_test(path, seed, family):
    rows = cases(seed)
    rng = Random(seed+890)
    ini, want = [], []
    for _,count in rows:
        q = [rng.randrange(2) for _ in range(840)]+[0]*49
        if family=="G":
            roots = [u for u,c in zip(CLASSES,count,strict=True) for _ in range(c)]
            for j,v in enumerate(polynomial(roots,35)):
                write_word(q,12*j,v,12)
            out = NORM_OUT
        else:
            for b,(base,d) in enumerate(zip(BASES,DEGREES,strict=True)):
                roots = [u for u,c in zip(CLASSES,count,strict=True) if c>>b&1]
                for j,v in enumerate(polynomial(roots,d)):
                    write_word(q,base+6*j,enc(v),6)
            out = PLANES_OUT
        expected = q[:]
        for j,c in enumerate(count):
            for k in range(6):
                expected[out+6*j+k]^=c>>k&1
        ini.append(q)
        want.append(expected)
    ini = np.asarray(ini,dtype=bool).T
    want = np.asarray(want,dtype=bool).T
    n = len(rows)
    m = np.random.default_rng(seed+891).integers(0,2,(MASK,n),dtype=np.uint8).astype(bool)
    c = km.Circuit.from_file(str(path),format="kmb")
    sim = km.Simulator(batch_size=n,counting_operations=True,seed=seed)
    qs = km.array([km.q(i) for i in range(WIDTH)])
    ms = km.array([km.b(i) for i in range(MASK)])
    sim.use_same_registers_as(c)
    sim.write_across_shots(qs,ini)
    sim.write_across_shots(ms,m)
    sim.do(c)
    seen = sim.read_across_shots(qs)
    errors = dict(input_or_untouched=int((seen[:out]^want[:out]).any(axis=0).sum())+
                  int((seen[out+378:840]^want[out+378:840]).any(axis=0).sum()),
                  count=int((seen[out:out+378]^want[out:out+378]).any(axis=0).sum()),
                  ancilla=int(seen[840:].any(axis=0).sum()),
                  mask=int((sim.read_across_shots(ms)^m).any(axis=0).sum()),
                  phase=int(sim.read_phase_flipped_across_shots().sum()),
                  private=int(sim.read_across_shots(km.array([km.b(MEASUREMENT)])).any(axis=0).sum()))
    assert not any(errors.values()), errors
    stats = sim.operation_statistics()
    return dict(shots=n,seed=seed,mean_paid=int(stats.num_toffoli_like)/n,
                totals=dict(stats),errors=errors)


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    result = dict(source_commit="6a42938bbb8b7894fd7803ae3d829ab76398afa1",
                  scope="multiplicity from supplied polynomials",circuits={})
    for name,emit,scope in (("baseline",lambda t:bitplanes(t,False),"six bitplanes"),
                            ("shared",lambda t:bitplanes(t,True),"six bitplanes"),
                            ("norm",norm_front,"G monic padded GF(64) polynomial in 12-bit words")):
        t = PhaseTape()
        emit(t)
        path = out/f"{name}.kmb"
        shape = serialize(t,path)
        if name=="baseline":
            assert shape["sha256"]==PINNED,shape
        runs = [decode_test(path,seed,"G" if name=="norm" else "planes") for seed in (17,73)]
        result["circuits"][name]=dict(**shape,input=scope,native=runs)
        print(name,shape,flush=True)
    (out/"counts_receipt.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    run(p.parse_args().out)
