"""Shared ANGLE QROM with an affine/lookup decision inside each prefix block."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np

from circuit import Circuit


def support(mask):
    while mask:
        atom = mask & -mask
        yield atom.bit_length()-1
        mask ^= atom


def xor_into(circuit, enable, word, output):
    for bit in support(word):
        circuit.gate("CX",enable,output[bit])


def monomial(circuit,controls,work,word,output):
    if not word:
        return
    if len(controls) == 1:
        xor_into(circuit,controls[0],word,output)
        return
    if len(controls)==2 and word.bit_count()==1:
        circuit.gate("CCX",*controls,output[word.bit_length()-1])
        return
    begin = len(circuit.gates)
    circuit.gate("CCX",controls[0],controls[1],work[0])
    for i in range(2,len(controls)):
        circuit.gate("CCX",work[i-2],controls[i],work[i-1])
    prep = circuit.gates[begin:]
    xor_into(circuit,work[len(controls)-2],word,output)
    circuit.gates.extend(reversed(prep))


def leaf_gates(circuit,row,enable,tail,work,output,mode):
    if mode=="affine":
        coefficients = list(row)
        for i in range(len(tail)):
            for mask in range(len(row)):
                if (mask>>i)&1:
                    coefficients[mask] ^= coefficients[mask ^ (1<<i)]
        for mask,coefficient in enumerate(coefficients):
            monomial(circuit,(enable,*(tail[i] for i in support(mask))),work,coefficient,output)
    else:
        for mask,value in enumerate(row):
            if value:
                toggles = [q for i,q in enumerate(tail) if not ((mask>>i)&1)]
                for q in toggles:
                    circuit.gate("X",q)
                monomial(circuit,(enable,*tail),work,value,output)
                for q in reversed(toggles):
                    circuit.gate("X",q)


def build_table(words,brot,tail_width=3):
    circuit = Circuit()
    address = circuit.wires((len(words)-1).bit_length(),"selection")
    output = sum((circuit.wires(brot,f"word_{j}") for j in range(words.shape[1])),())
    flags = circuit.wires(len(address)-tail_width+1)
    work = circuit.wires(tail_width)
    encoded = [sum(int(x) << (j*brot) for j,x in enumerate(row)) for row in words]
    encoded += [0] * ((1 << len(address))-len(words))
    stats = Counter()
    circuit.gate("X",flags[0])

    def emit(lo,bits,level):
        if not any(encoded[lo:lo+(1<<bits)]):
            return
        if bits == tail_width:
            options = []
            for mode in ("affine","lookup"):
                split = len(circuit.gates)
                leaf_gates(circuit,encoded[lo:lo+(1<<bits)],flags[level],
                           address[:bits],work,output,mode)
                payload = circuit.gates[split:]
                del circuit.gates[split:]
                options.append((sum(g[0]=="CCX" for g in payload),len(payload),mode,payload))
            _,_,mode,payload = min(options)
            stats[mode] += 1
            circuit.gates.extend(payload)
            return
        unit = 1 << (bits-1)
        q = address[bits-1]
        for choice in (0,1):
            child = lo + choice*unit
            if not any(encoded[child:child+unit]):
                continue
            prefix = [("X",q)] if not choice else []
            prefix.append(("CCX",flags[level],q,flags[level+1]))
            if not choice:
                prefix.append(("X",q))
            circuit.gates.extend(prefix)
            emit(child,bits-1,level+1)
            circuit.gates.extend(reversed(prefix))

    emit(0,len(address),0)
    circuit.gate("X",flags[0])
    # A fully constant bank may never touch the highest allocated scratch.
    # Use only the actual width to keep KMB register dimensions canonical.
    circuit.width = 1+max(w for gate in circuit.gates for w in gate[1:])
    circuit.width = max(circuit.width,1+output[-1])
    if circuit.width>128:
        raise ValueError("ANGLE bank exceeds 128 qubits")
    return circuit,dict(stats)


def save_family(directory, data, brot, batch_size, tail_width=3):
    directory = Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    words = np.asarray(data["angle_words"])
    padding = (-words.shape[1])%batch_size
    padded = np.pad(words,((0,0),(0,padding)))
    record = []
    previous = np.zeros((len(words),batch_size),dtype=np.int64)
    for bank,left in enumerate(range(0,padded.shape[1],batch_size)):
        current = padded[:,left:left+batch_size]
        # ANGLE_k is a transition from the previous batch as well as its
        # own inverse. The outputs are not cleared between official banks.
        circuit,blocks = build_table(current^previous,brot,tail_width)
        info = circuit.save(directory/f"angle_k_{bank}.kmb")
        record.append(dict(info,blocks=blocks,bank=bank))
        previous = current
    np.savez_compressed(directory/"submission.npz",**data)
    return record
