"""Emit and check the clean-work coefficient lookups used by two InvSqrt profiles."""

import argparse
import hashlib
from itertools import permutations
import json
from pathlib import Path

import kickmix as km
import numpy as np

from invsqrt_chebyshev import PROFILES, WORK_BITS, table


def lookup(words, label_width, data_width, payload_width):
    """XOR the selected word into a target and erase every temporary product."""
    flags = list(range(data_width, data_width + label_width - 1))
    targets = list(range(data_width + len(flags), data_width + len(flags) + payload_width))
    program = ["X q35", "X q35"]
    coins = 0

    def cnot(select, word):
        for bit, target in enumerate(targets):
            if (word >> bit) & 1:
                program.append(f"CX q{select} q{target}")

    def branch(select, remaining, row):
        nonlocal coins
        rows = words[row:row+(1 << remaining)]
        if all(word == rows[0] for word in rows):
            cnot(select, rows[0])
            return
        control = remaining - 1
        flag = flags[label_width - 1 - remaining]
        program.extend((f"X q{control}", f"CCX q{select} q{control} q{flag}", f"X q{control}"))
        branch(flag, control, row)
        program.append(f"CX q{select} q{flag}")
        branch(flag, control, row+(1 << control))
        program.extend((f"HMR q{flag} b{coins}", f"CZ q{select} q{control} if b{coins}", f"BIT_STORE0 b{coins}"))
        coins += 1

    first = label_width - 1
    program.append(f"X q{first}")
    branch(first, first, 0)
    program.append(f"X q{first}")
    branch(first, first, 1 << first)
    return km.Circuit("\n".join(program)+"\n"), targets, coins


def boolean_coefficients(words,label_width):
    coefficients = [int(word) for word in words]
    for i in range(label_width):
        for mask in range(1 << label_width):
            if mask & (1 << i):
                coefficients[mask] ^= coefficients[mask ^ (1 << i)]
    return coefficients


def product_order(coefficients,label_width,compute_leaf):
    nonlinear = [mask for mask in range(1, len(coefficients)) if mask.bit_count()>1 and coefficients[mask]]

    def needed(order):
        masks = set()
        for term in nonlinear:
            prefix = 0
            for variable in order:
                bit = 1 << variable
                if term & bit:
                    if prefix and (compute_leaf or (prefix | bit)!=term):
                        masks.add(prefix | bit)
                    prefix |= bit
        return masks

    return min(((order, needed(order)) for order in permutations(range(label_width))),key=lambda p:len(p[1]))


def polynomial_lookup(words, label_width, data_width, payload_width):
    """Share the ANDs for the exact Boolean coefficients across all output bits."""
    coefficients=boolean_coefficients(words,label_width)
    order, shared=product_order(coefficients,label_width,compute_leaf=True)
    targets = list(range(data_width+label_width-1,data_width+label_width-1+payload_width))
    program = ["X q35","X q35"]
    coins = 0

    def emit(word, select=None):
        for i,target in enumerate(targets):
            if word & (1 << i):
                program.append(f"X q{target}" if select is None else f"CX q{select} q{target}")

    def descend(mask, select, first, depth):
        nonlocal coins
        emit(coefficients[mask],select)
        flag=data_width+depth
        for at in range(first,label_width):
            variable=order[at]
            child=mask | (1 << variable)
            if child in shared:
                program.append(f"CCX q{select} q{variable} q{flag}")
                descend(child,flag,at+1,depth+1)
                program.extend((f"HMR q{flag} b{coins}",f"CZ q{select} q{variable} if b{coins}",
                                f"BIT_STORE0 b{coins}"))
                coins+=1

    emit(coefficients[0])
    for at,variable in enumerate(order):
        descend(1 << variable,variable,at+1,0)
    if coins!=len(shared):
        raise ValueError("some polynomial products were counted twice or omitted")
    return km.Circuit("\n".join(program)+"\n"), targets, coins


def erase_lookup(words,label_width,data_width,payload_width):
    """Erase a looked-up word, applying its measurement phase through the same Boolean table."""
    coefficients=boolean_coefficients(words,label_width)
    order,shared=product_order(coefficients,label_width,compute_leaf=False)
    targets=list(range(data_width+label_width-1,data_width+label_width-1+payload_width))
    program=["X q35","X q35"]
    program.extend(f"HMR q{q} b{i}" for i,q in enumerate(targets))
    coin=payload_width

    def phase(mask,command):
        word=coefficients[mask]
        for i in range(payload_width):
            if word & (1 << i):
                program.append(f"{command} if b{i}")

    def descend(mask,select,first,depth):
        nonlocal coin
        flag=data_width+depth
        for at in range(first,label_width):
            variable=order[at]
            child=mask | (1 << variable)
            phase(child,f"CZ q{select} q{variable}")
            if child in shared:
                program.append(f"CCX q{select} q{variable} q{flag}")
                descend(child,flag,at+1,depth+1)
                program.extend((f"HMR q{flag} b{coin}",f"CZ q{select} q{variable} if b{coin}",
                                f"BIT_STORE0 b{coin}"))
                coin+=1

    phase(0,"NEG")
    for at,variable in enumerate(order):
        phase(1 << variable,f"Z q{variable}")
        descend(1 << variable,variable,at+1,0)
    program.extend(f"BIT_STORE0 b{i}" for i in range(payload_width))
    if coin-payload_width!=len(shared):
        raise ValueError("some erasure products were counted twice or omitted")
    return km.Circuit("\n".join(program)+"\n"), targets, len(shared)


def validate(path, words, label_width, targets, ccx, erasing=False):
    circuit = km.Circuit.from_file(path)
    checks = 0
    addresses = np.tile(np.arange(len(words), dtype=np.uint64), 8)
    qubits = km.array([km.q(i) for i in range(36)])
    for seed in (17, 31):
        generator = np.random.default_rng(seed)
        written = generator.integers(0, 2, size=(36,len(addresses)), dtype=np.uint8).astype(bool)
        written[:22] = np.vstack([((addresses >> i) & 1) != 0 if i < label_width else written[i]
                                  for i in range(22)])
        written[22:22 + label_width - 1] = False
        if erasing:
            for i,target in enumerate(targets):
                written[target]=((words[addresses] >> i) & 1)!=0
        expected = written.copy()
        for i, target in enumerate(targets):
            expected[target] ^= ((words[addresses] >> i) & 1) != 0
        sim = km.Simulator(batch_size=len(addresses), counting_operations=True, seed=seed)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(qubits, np.ascontiguousarray(written))
        sim.do(circuit)
        if not np.array_equal(sim.read_across_shots(qubits), expected) or sim.read_phase_flipped_across_shots().any():
            raise ValueError("coefficient lookup changed a quantum wire or left a phase debt")
        counts = dict(sim.operation_statistics())
        hmr=ccx+(len(targets) if erasing else 0)
        if counts.get("CCX", 0) != ccx*len(addresses) or counts.get("HMR", 0) != hmr*len(addresses):
            raise ValueError(f"the measured nonlinear or HMR cost changed: {counts}")
        checks += len(addresses)
    with path.open("rb") as handle:
        sha = hashlib.file_digest(handle, "sha256").hexdigest()
    return dict(qubits=circuit.num_qubits, checks=checks, ccx=ccx, hmr=hmr,
                instructions=len(circuit), sha256=sha, filename=path.name)


def compile_profile(profile, output):
    label_width = profile.address_bits + 1
    payload_bits = 36 - 22 - (label_width-1)
    rows = table(profile)
    measurements = []
    for j, width in enumerate(profile.coefficient_bits):
        magnitudes = (np.abs(rows[:,j]) >> (WORK_BITS - width)).astype(np.uint64)
        for left in range(0,width,payload_bits):
            size = min(width-left, payload_bits)
            slice_words = (magnitudes >> left) & ((1 << size) - 1)
            unary = lookup(slice_words,label_width,22,size)
            polynomial = polynomial_lookup(slice_words,label_width,22,size)
            implementation = "polynomial" if polynomial[2] < unary[2] else "unary"
            circuit, targets, coins = polynomial if implementation=="polynomial" else unary
            path = output/f"{profile.name}-A{j}-{left:02d}.kmb"
            circuit.to_file(path, format="kmb")
            uncompute, erase_targets, erase_ccx=erase_lookup(slice_words,label_width,22,size)
            erase_path=output/f"{profile.name}-A{j}-{left:02d}-erase.kmb"
            uncompute.to_file(erase_path,format="kmb")
            erasure=validate(erase_path,slice_words,label_width,erase_targets,erase_ccx,erasing=True)
            measurements.append(dict(coefficient=j, first_bit=left, bits=size, implementation=implementation,
                                     unary_ccx=unary[2], polynomial_ccx=polynomial[2],
                                     erasure=erasure,
                                     **validate(path,slice_words,label_width,targets,coins)))
    return dict(profile=profile.name, rows=len(rows), label_bits=label_width,
                ccx_one_read=sum(r["ccx"] for r in measurements),
                ccx_one_erase=sum(r["erasure"]["ccx"] for r in measurements),
                checks=sum(r["checks"]+r["erasure"]["checks"] for r in measurements),
                unary_ccx_one_read=sum(r["unary_ccx"] for r in measurements),
                slices=measurements)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    results = [compile_profile(next(p for p in PROFILES if p.name==name),args.output) for name in
               ("taylor-32-cubic-variable","chebyshev-16-cubic-36")]
    (args.output/"native.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    for row in results:
        print(row["profile"], row["rows"], row["ccx_one_read"], row["ccx_one_erase"], row["checks"])
