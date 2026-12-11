"""Variable 2/3 radix schedule over the pinned full-domain 34Q oracle."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

import kickmix as km

from narrow import A, Gates, constant, first_shift, lane_move, load, move, normalize
from narrow import restore_move, square, ternary


def weights_for(radices):
    weight = 1
    weights = []
    for radix in radices:
        weights.append(weight)
        weight *= radix
    return weights


def binary_group(g, outputs, weights, skips):
    v, history = move(g, 1)
    for lane in range(4):
        upper = []
        for i in reversed(range(8 + lane, 18, 4)):
            lane_move(g, 24, v[i], v[i + 4] if i + 4 < 18 else 29, i + 4 >= 18, upper)
        for q, weight, skip in zip(outputs, weights, skips, strict=True):
            for i in range(lane, 22, 4):
                if i < skip:
                    continue
                d = v[i] if i < 18 else 29
                if q is None:
                    g.z(d, Fraction(-weight, 1 << (49 - i)))
                    continue
                g.ccx(q, d, 30)
                g.z(30, Fraction(-weight, 1 << (49 - i)))
                g.erase(q, d, 30)
        restore_move(g, upper)
    restore_move(g, history)


def emit(g, rows, radices, skips, bias=0, compress_digits=False):
    old = [0] * 128
    digit_tables = []
    rem = [r[1] - bias for r in rows]
    if min(rem) < 0:
        raise ValueError("The common slope exceeds a coefficient")
    for radix in radices:
        digit_tables.append([x % radix for x in rem])
        rem = [x // radix for x in rem]
    if any(rem):
        raise ValueError("The radix capacity is too small for the coefficient table")
    weights = weights_for(radices)
    paid_hist = {}

    def step(values, width, parked=False):
        nonlocal old
        addr = A + ((22,) if len(values) == 256 else ())
        if len(old) * 2 == len(values):
            old *= 2
        if len(old) != len(values):
            raise ValueError("Mismatched coefficient addresses")
        new = [v << (3 - width) for v in values]
        n = 3 if width == 3 or any(v & 1 for v in old) else 2
        load(g, addr, list(range(34 - n, 34)), [(a ^ b) >> (3 - n) for a, b in zip(old, new)], parked)
        old = new

    def measured(label, first):
        paid_hist[label] = dict(Counter(line.split()[0] for line in g.rows[first:]))

    start_segment = len(g.rows)
    for start in range(0,30,3):
        step([(r[0] >> start) & 7 for r in rows],3)
        constant(g,[31,32,33],[30-start-i for i in range(3)])
    measured("constant", start_segment)

    start_segment = len(g.rows)
    binaries = []
    trits = []
    for i,radix in enumerate(radices):
        values = digit_tables[i]
        alphabet = set(values)
        if alphabet == {0}:
            continue
        if compress_digits and len(alphabet) <= 2 and 0 in alphabet:
            digit = max(alphabet)
            binaries.append(([int(x != 0) for x in values], weights[i]*digit,
                             max(0,skips[i]-(digit.bit_length()-1))))
        elif compress_digits and len(alphabet) == 1:
            digit = values[0]
            binaries.append((None, weights[i]*digit, max(0,skips[i]-(digit.bit_length()-1))))
        elif radix==2:
            binaries.append((values,weights[i],skips[i]))
        else:
            trits.append(i)
    if bias:
        binaries.append((None,bias,0))
    for start in range(0,len(binaries),3):
        group = binaries[start:start+3]
        if any(values is not None for values,_,_ in group):
            step([sum(values[row] << j for j,(values,_,_) in enumerate(group) if values is not None)
                  for row in range(128)],3)
        binary_group(g,[None if values is None else 31+j for j,(values,_,_) in enumerate(group)],
                     [weight for _,weight,_ in group],[skip for _,_,skip in group])
    measured("binary",start_segment)

    start_segment = len(g.rows)
    history = []
    for k,i in enumerate(trits):
        step(digit_tables[i],2,k>0)
        if k==0:
            first_shift(g,history,False)
        ternary(g,Fraction(weights[i],64),skips[i])
    first_shift(g,history,True)
    measured("ternary",start_segment)

    start_segment = len(g.rows)
    for start in range(0,10,2):
        step([(r[i] >> start) & 3 for i in (2,3) for r in rows],2)
        square(g,[32,33],[10-start,9-start],40,40)
    step([0]*256,2)
    measured("square",start_segment)
    return paid_hist


def build(rows, radices, skips, destination, bias=0, compress_digits=False):
    if (len(rows) != 128 or not radices or any(r not in (2, 3) for r in radices) or
            len(radices) != len(skips) or any(not 0 <= s <= 18 for s in skips) or
            any(len(r) != 4 or not 0 <= r[0] < 1 << 30 or
                not 0 <= r[1] - bias < math.prod(radices) or
                any(not 0 <= c < 1 << 10 for c in r[2:]) for r in rows)):
        raise ValueError("A coefficient is outside its physical register")
    g=Gates()
    normalize(g)
    segments=emit(g,rows,radices,skips,bias,compress_digits)
    normalize(g,True)
    c=km.Circuit("\n".join(g.rows)+"\n")
    c.to_file(str(destination),format="kmb")
    counts=dict(Counter(row.split()[0] for row in g.rows))
    return dict(sha256=sha256(destination.read_bytes()).hexdigest(),radices=radices,skips=skips,
                effective_radix=math.prod(radices)**(1/len(radices)),capacity=math.prod(radices),
                bias=bias,compressed_digit_alphabets=compress_digits,
                width=c.num_qubits,operations=len(c),paid=counts.get("CCX",0)+counts.get("CSWAP",0),
                histogram=counts,segments=segments)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("radices")
    parser.add_argument("table",type=Path)
    parser.add_argument("circuit",type=Path)
    parser.add_argument("--cut-threshold",type=int,default=11)
    parser.add_argument("--skips",help="Comma-separated truncation at each digit, least significant first")
    parser.add_argument("--bias",type=int,default=0)
    parser.add_argument("--compress-digits",action="store_true")
    args=parser.parse_args()
    if not args.radices or set(args.radices)-{"2","3"}:
        raise ValueError("The schedule must contain only binary and ternary bases")
    radices=tuple(map(int,args.radices))
    skips=(tuple(map(int,args.skips.split(","))) if args.skips else
           tuple(max(0,args.cut_threshold-(w.bit_length()-1)) for w in weights_for(radices)))
    rows=json.loads(args.table.read_text())
    record=build(rows,radices,skips,args.circuit,args.bias,args.compress_digits)
    args.circuit.with_suffix(".build.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record))


if __name__=="__main__":
    main()
