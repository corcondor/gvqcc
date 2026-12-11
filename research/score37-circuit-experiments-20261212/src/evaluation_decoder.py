"""Physical evaluation-point adapter and two modular updates for GF(4096) DQI."""

from __future__ import annotations

import argparse
from functools import cache
import hashlib
import json
from pathlib import Path

import kickmix as km
import numpy as np

from circuit import Circuit
from gf12_tensor import append_product


FIELD = km.GF2Field(12)
BITS = 12
POINTS = tuple(FIELD.pow(FIELD.primitive_element, i) for i in range(70))


def mul(a, b):
    return int(FIELD.mul(int(a), int(b)))


def inv(a):
    if not a:
        raise ZeroDivisionError("zero field pivot")
    return int(FIELD.invert(int(a)))


def z_at_points():
    result = []
    for point in POINTS:
        derivative = 1
        for other in POINTS:
            if other != point:
                derivative = mul(derivative, point ^ other)
        # Product over all nonzero field elements has derivative 1/a at a.
        result.append(inv(mul(point, derivative)))
    return tuple(result)


def evaluate(poly, point):
    value = 0
    for coef in reversed(poly):
        value = mul(value, point) ^ coef
    return value


def trim(poly):
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def scale_sum(a, fa, b, fb):
    result = [0] * max(len(a), len(b))
    for i, coef in enumerate(a):
        result[i] = mul(coef, fa)
    for i, coef in enumerate(b):
        result[i] ^= mul(coef, fb)
    return trim(result)


def mod_update(row, pivot, row_discrepancy, pivot_discrepancy):
    return [scale_sum(a, pivot_discrepancy, b, row_discrepancy)
            for a, b in zip(row, pivot, strict=True)]


def leading_term(row):
    p, b = row
    return max((len(p)-1 if any(p) else -1,0), (len(b) if any(b) else -1,1))


def advance(rows, point, value):
    discrepancies = [mul(evaluate(p,point),value)^evaluate(b,point) for p,b in rows]
    pivot = min((i for i in range(2) if discrepancies[i]), key=lambda i:leading_term(rows[i]))
    other = 1-pivot
    rows[other] = mod_update(rows[other], rows[pivot], discrepancies[other], discrepancies[pivot])
    rows[pivot] = [scale_sum(poly, point, [0]+poly, 1) for poly in rows[pivot]]
    return pivot


def modular_approach(scaled):
    """Inversion-free MA reference, with nonzero pivot and degree-drop support."""
    rows = [[[1], [0]], [[0], [1]]]
    trace = []
    for point, value in zip(POINTS, scaled, strict=True):
        trace.append(advance(rows, point, value))
    p,b = min((r for r in rows if any(r[0])), key=leading_term)
    scale = inv(p[-1])
    return [mul(k, scale) for k in p], [mul(k, scale) for k in b], trace


@cache
def matrix_rows():
    scales = z_at_points()
    width = BITS*len(POINTS)
    target = [0] * width
    for i, (point, factor) in enumerate(zip(POINTS, scales, strict=True)):
        value = factor
        for moment in range(len(POINTS)):
            value = mul(value, point)
            for ib in range(BITS):
                column = mul(value, 1 << ib)
                for ob in range(BITS):
                    if (column >> ob) & 1:
                        target[BITS*moment+ob] |= 1 << (BITS*i+ib)
    return target


def linear_inverse(rows):
    """Circuit implementing the binary inverse without a second data register."""
    rows = list(rows)
    n = len(rows)
    gates = []
    for col in range(n):
        pivot = next(k for k in range(col,n) if (rows[k] >> col)&1)
        if pivot != col:
            rows[pivot],rows[col] = rows[col],rows[pivot]
            gates.append(("SWAP", pivot, col))
        selected = rows[col]
        for row in range(n):
            if row != col and (rows[row] >> col)&1:
                rows[row] ^= selected
                gates.append(("CX", col, row))
    if any(row != 1<<i for i,row in enumerate(rows)):
        raise AssertionError("The public Vandermonde matrix lost rank")
    return gates


def add_multiple(circuit, word, coefficient, output, flag=None):
    for i in range(BITS):
        value = mul(1 << i, coefficient)
        for j in range(BITS):
            if (value >> j)&1:
                controls = (word[i],) if flag is None else (flag,word[i])
                circuit.toggle(controls,output[j])


def add_product(circuit,a,b,coefficient,out,workspace,bit,flag,field_kernel):
    """A full field product into a clean word, then guarded accumulation."""
    begin = len(circuit.gates)
    if field_kernel!="schoolbook":
        append_product(circuit,a,b,workspace)
    else:
        for i in range(BITS):
            for j in range(BITS):
                product = mul(1<<i,1<<j)
                circuit.gate("CCX",a[i],b[j],bit)
                for k in range(BITS):
                    if (product>>k)&1:
                        circuit.gate("CX",bit,workspace[k])
                circuit.gate("CCX",a[i],b[j],bit)
    end = len(circuit.gates)
    add_multiple(circuit,workspace,coefficient,out,flag)
    circuit.gates.extend(reversed(circuit.gates[begin:end]))


def toggle_zero(circuit, word, chain, indicator):
    begin = len(circuit.gates)
    for wire in word:
        circuit.gate("X",wire)
    circuit.gate("CCX",word[0],word[1],chain[0])
    for i in range(2,BITS):
        circuit.gate("CCX",chain[i-2],word[i],chain[i-1])
    end = len(circuit.gates)
    circuit.gate("CX",chain[-1],indicator)
    circuit.gates.extend(reversed(circuit.gates[begin:end]))


def build(point_index,field_kernel):
    if not 2 <= point_index < len(POINTS):
        raise ValueError("The witness must be a remaining point after the two pivots")
    circuit = Circuit()
    data = [circuit.wires(BITS, f"S{i}") for i in range(len(POINTS))]
    out_left = circuit.wires(BITS,"residual_P")
    out_right = circuit.wires(BITS,"residual_B")
    chain = circuit.wires(BITS-1)
    zero_first,zero_second,flag,term = circuit.wires(4)
    product = circuit.wires(BITS)
    transform = linear_inverse(matrix_rows())
    circuit.gates.extend(transform)
    first, second, remaining = data[0], data[1], data[point_index]
    a0,a1,remaining_point = POINTS[0],POINTS[1],POINTS[point_index]
    d, v, pivot = remaining_point^a1, remaining_point^a0, a0^a1
    toggle_zero(circuit,first,chain,zero_first)
    toggle_zero(circuit,second,chain,zero_second)
    for first_is_zero in (False,True):
        for second_is_zero in (False,True):
            setup = []
            for wire,expected in ((zero_first,first_is_zero),(zero_second,second_is_zero)):
                if not expected:
                    setup.append(("X",wire))
            setup.append(("CCX",zero_first,zero_second,flag))
            circuit.gates.extend(setup)
            if first_is_zero and second_is_zero:
                add_multiple(circuit,remaining,pivot,out_left,flag)
                for i in range(BITS):
                    if (mul(d,v)>>i)&1:
                        circuit.gate("CX",flag,out_right[i])
            elif first_is_zero:
                add_multiple(circuit,remaining,d,out_left,flag)
                add_multiple(circuit,second,v,out_right,flag)
                add_multiple(circuit,remaining,pivot,out_right,flag)
            elif second_is_zero:
                if field_kernel!="rank42-shared":
                    add_product(circuit,first,remaining,v,out_left,product,term,flag,field_kernel)
                add_multiple(circuit,remaining,d,out_right,flag)
                add_multiple(circuit,first,d,out_right,flag)
            else:
                # After the first pivot the evaluated rows are
                # (a_i XOR a0)u_i and u_i XOR u0. Apply the second
                # elimination as three products in the input words.
                add_multiple(circuit,remaining,mul(d,v),out_left,flag)
                if field_kernel=="rank42-shared":
                    # Combine u1*d*ui and u1*pivot*u0 before multiplication,
                    # borrowing ui as an invertible public linear combination.
                    scale = mul(pivot,inv(d))
                    add_multiple(circuit,first,scale,remaining)
                    add_product(circuit,second,remaining,d,out_right,product,term,flag,field_kernel)
                    add_multiple(circuit,first,scale,remaining)
                else:
                    add_product(circuit,second,remaining,pivot^v,out_right,product,term,flag,field_kernel)
                    add_product(circuit,second,first,pivot,out_right,product,term,flag,field_kernel)
                    add_product(circuit,first,remaining,v,out_right,product,term,flag,field_kernel)
            circuit.gates.extend(reversed(setup))
    if field_kernel=="rank42-shared":
        # u0*ui vanishes on the two branches with u0=0. The others use
        # the same product, on different output registers.
        begin = len(circuit.gates)
        append_product(circuit,first,remaining,product)
        end = len(circuit.gates)
        add_multiple(circuit,product,v,out_left,zero_second)
        circuit.gate("X",zero_second)
        add_multiple(circuit,product,v,out_right,zero_second)
        circuit.gate("X",zero_second)
        circuit.gates.extend(reversed(circuit.gates[begin:end]))
    toggle_zero(circuit,second,chain,zero_second)
    toggle_zero(circuit,first,chain,zero_first)
    circuit.gates.extend(reversed(transform))
    return circuit, {"field_modulus":hex(FIELD.modulus),"point_index":point_index,
                     "samples_per_syndrome":len(POINTS), "basis_gates_one_way":len(transform),
                     "field_kernel":field_kernel,
                     "scope":"70 raw syndrome words, two pivots, one projectively scaled residual pair"}


def syndrome(frequencies, amplitudes):
    points = [FIELD.pow(FIELD.primitive_element,int(i)) for i in frequencies]
    values = [int(v) for v in amplitudes]
    s = []
    for _ in range(len(POINTS)):
        value = 0
        for j, point in enumerate(points):
            values[j] = mul(values[j], point)
            value ^= values[j]
        s.append(value)
    return s


def l_inverse_matrix():
    # Rows after applying each elementary operation to an identity register.
    n = BITS*len(POINTS)
    rows = [1<<i for i in range(n)]
    for gate,a,b in linear_inverse(matrix_rows()):
        if gate == "SWAP":
            rows[a],rows[b] = rows[b],rows[a]
        else:
            rows[b] ^= rows[a]
    return rows


def unpack(word, size):
    return [(word >> (BITS*i)) & ((1<<BITS)-1) for i in range(size)]


def native_check(path, index):
    rnd = np.random.default_rng(371208)
    circuit = km.Circuit.from_file(str(path),format="kmb")
    inverse = l_inverse_matrix()
    inputs = []
    values = []
    # Cover every supported weight and deliberately populate the pivot-zero
    # branch. Extra arbitrary inputs are separate from valid RS syndromes.
    for lane in range(256):
        weight = lane % 36
        if lane < 216:
            positions = rnd.choice(4095,weight,replace=False).tolist()
            amps = rnd.integers(1,4096,size=weight).tolist()
            source = syndrome(positions,amps)
            pack = sum(v << (BITS*i) for i,v in enumerate(source))
            scaled = unpack(sum(((pack&r).bit_count()&1)<<i for i,r in enumerate(inverse)),70)
            p,b,_ = modular_approach(scaled)
            assert len(p)-1 == weight
            assert all(evaluate(p, FIELD.pow(FIELD.primitive_element,i))==0 for i in positions)
            assert all(mul(evaluate(p,a), u)==evaluate(b,a)
                       for a,u in zip(POINTS,scaled,strict=True))
        else:
            scaled = rnd.integers(0,4096,size=70).tolist()
            if lane % 2 == 0:
                scaled[0] = 0
            if (lane//2) % 2 == 0:
                scaled[1] = 0
            base = sum(v << (BITS*i) for i,v in enumerate(scaled))
            forward = matrix_rows()
            source = unpack(sum(((base&r).bit_count()&1)<<i for i,r in enumerate(forward)),70)
        inputs.append(source)
        state = [[[1],[0]],[[0],[1]]]
        for point,value in zip(POINTS[:2],scaled[:2],strict=True):
            advance(state,point,value)
        point = POINTS[index]
        values.append(tuple(mul(evaluate(p,point),scaled[index])^evaluate(b,point)
                            for p,b in state))
    input_bits = np.array(inputs,dtype=np.uint16).T
    bits = np.arange(BITS,dtype=np.uint16)
    packed = ((input_bits[:,None,:]>>bits[None,:,None])&1).astype(bool).reshape(840,-1)
    input_digest = hashlib.sha256(np.asarray(inputs,dtype="<u2").tobytes()).hexdigest()
    residual_digest = hashlib.sha256(np.asarray(values,dtype="<u2").tobytes()).hexdigest()
    reg = km.array([q for i in range(70) for q in circuit.register_data[f"S{i}"]])
    sim = km.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=371208)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(reg,packed)
    sim.do(circuit)
    assert np.array_equal(sim.read_across_shots(reg),packed)
    for i,name in enumerate(("residual_P","residual_B")):
        data = sim.read_across_shots(circuit.register_data[name])
        observed = np.sum(data.astype(np.uint16) << bits[:,None],axis=0)
        assert observed.tolist() == [row[i] for row in values]
    named = {q for reg in circuit.register_data.values() for q in reg}
    work = km.array([km.q(i) for i in range(circuit.num_qubits) if km.q(i) not in named])
    assert not np.any(sim.read_across_shots(work))
    return dict(native_shots=len(inputs), sparse_support_shots=216, weights=[0,35],
                deliberate_branch_panel_shots=40,input_sha256=input_digest,
                residual_sha256=residual_digest,restoration_errors=0,residual_errors=0,
                clean_work_errors=0, full_dqi_official_shots=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--point-index",type=int,default=42)
    parser.add_argument("--field-kernel",choices=("schoolbook","rank42","rank42-shared"),default="rank42-shared")
    args = parser.parse_args()
    circuit,details = build(args.point_index,args.field_kernel)
    receipt = dict(circuit.save(args.path),**details,**native_check(args.path,args.point_index))
    args.path.with_suffix(".json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt),flush=True)


if __name__ == "__main__":
    main()
