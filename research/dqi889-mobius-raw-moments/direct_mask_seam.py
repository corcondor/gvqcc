#!/usr/bin/env python3
"""Split one syndrome-linear phase from a parent using existing KMB primitives."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import io
import json

import kickmix as km
import numpy as np

from cartier_tail_kmb import PhaseTape
from direct_residue_replay import CLASSICAL, MASK, N, WIDTH, all_fixtures, as_kmb, to_bits
from streamed_cyclic_phase import EXP, inv, mul, pull


def boundary(s1, public, temporary, anchor):
    """Return the KMB planes that surround a residual-mask phase oracle.

    s1 has the parent's 12 quantum IDs for sum(e_i*x_i).
    public has 4095 entries in powers-of-2 order, each with 12 classical IDs.
    temporary has 12 clean classical IDs outside the parent's live range.
    """
    if not 0<=anchor<N or len(public)!=N or len(s1)!=12 or len(temporary)!=12:
        raise ValueError("unexpected raw DQI ABI")
    entrance, exit_ = PhaseTape(), PhaseTape()
    source = public[anchor]
    inverse_anchor = inv(EXP[anchor])
    actions = [(dst,src) for i,src in enumerate(source)
               for bit,dst in enumerate(temporary) if pull(1<<i,inverse_anchor)>>bit&1]
    for dst,src in actions:
        entrance.gate(0xC2,dst,src)
    for q,saved in zip(s1,temporary,strict=True):
        entrance.gate(0x90,q,saved)

    # Transposed multiplication by the primitive element is a cyclic relabeling
    # of the working bit IDs plus feedback into the former first bit.
    top = mul(2,1<<11)
    assert top&1 and EXP[1]==2
    work = tuple(temporary)
    walk = []
    for j,targets in enumerate(public):
        walk.extend(zip(targets,work,strict=True))
        if j!=N-1:
            walk.extend((work[0],work[k]) for k in range(1,12) if top>>k&1)
            work = work[1:] + work[:1]
    for dst,src in walk:
        entrance.gate(0xC2,dst,src)
    for dst,src in reversed(walk):
        exit_.gate(0xC2,dst,src)
    for dst,src in reversed(actions):
        exit_.gate(0xC2,dst,src)
    return entrance, exit_


def demonstrate(anchor, seed):
    """Exercise the emitted boundary with the raw fixtures. No parent is loaded."""
    rows, _ = all_fixtures()
    raw = to_bits([r[2] for r in rows])
    masks = to_bits([r[3] for r in rows])
    expected_phases, residual_masks = [], []
    inverse_anchor = inv(EXP[anchor])
    for _,_,s,m,_ in rows:
        e = m[anchor]
        linear = [(x ^ pull(e,mul(EXP[j],inverse_anchor))) for j,x in enumerate(m)]
        assert linear[anchor]==0
        residual_masks.append(linear)
        expected_phases.append(bool((e & mul(s[0],inverse_anchor)).bit_count()&1))
    public = [tuple(range(12*j,12*j+12)) for j in range(N)]
    entrance,exit_ = boundary(range(12),public,range(MASK,MASK+12),anchor)
    data = []
    for tape in (entrance,exit_):
        # Preserve the original fixture's width and private bit namespace for replay.
        tape.gate(0x11,WIDTH-1)
        tape.gate(0x11,WIDTH-1)
        tape.gate(0x42,CLASSICAL-1)
        tape.gate(0x42,CLASSICAL-1)
        data.append(as_kmb([bytes(tape.ops)]+[tape.a[i].tobytes() for i in range(2,10)]))
    sim = km.Simulator(batch_size=len(rows),seed=seed,counting_operations=True)
    before,after = [km.Circuit.from_file(io.BytesIO(blob),format="kmb") for blob in data]
    for circuit in (before,after):
        assert circuit.num_qubits==WIDTH and not circuit.operation_statistics().num_toffoli_like
    sim.use_same_registers_as(before)
    q = km.array([km.q(i) for i in range(840)])
    c = km.array([km.b(i) for i in range(MASK)])
    scratch = km.array([km.q(i) for i in range(840,WIDTH)])
    private = km.array([km.b(i) for i in range(MASK,CLASSICAL)])
    sim.write_across_shots(q,raw)
    sim.write_across_shots(c,masks)
    sim.do(before)
    error_before = int((sim.read_across_shots(c)^to_bits(residual_masks)).any(axis=0).sum())
    sim.do(after)
    errors = dict(residual_mask=error_before,
                  linear_phase=int((sim.read_phase_flipped_across_shots()^expected_phases).sum()),
                  syndrome=int((sim.read_across_shots(q)^raw).any(axis=0).sum()),
                  workspace=int(sim.read_across_shots(scratch).any(axis=0).sum()),
                  mask_restore=int((sim.read_across_shots(c)^masks).any(axis=0).sum()),
                  private_classical=int(sim.read_across_shots(private).any(axis=0).sum()))
    paid = int(sim.operation_statistics().num_toffoli_like)
    assert not any(errors.values()) and paid==0
    return dict(anchor=anchor,seed=seed,shots=len(rows),added_qubits=0,
                added_classical_bits=12,paid=paid,errors=errors,
                operations=[len(entrance.ops),len(exit_.ops)],
                kmb_sha256=[sha256(blob).hexdigest() for blob in data])


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    evidence=dict(scope="Raw mask-splitting boundary only",
                  native=[demonstrate(j,812892) for j in (0,89,4094)])
    args.out.write_text(json.dumps(evidence,indent=2)+"\n",encoding="utf-8")
