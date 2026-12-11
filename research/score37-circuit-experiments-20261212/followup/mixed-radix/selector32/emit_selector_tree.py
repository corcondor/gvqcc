"""Serialize the best two- or three-literal selector from the full-domain fit."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import kickmix as km

from inv_gates import load
from rotate_equal import with_angle


def circuits_for(controls, rotation):
    if len(controls) not in (1,2,3,4):
        raise ValueError("The physical template needs at most four controls")
    if {18,19}.intersection(q for q,_ in controls):
        raise ValueError("The selected controls overlap the clean phase workspace")
    negatives=[f"X q{q}" for q,v in controls if not v]
    q=[q for q,_ in controls]
    if len(q)==1:
        compute=[f"CX q{q[0]} q18"]
        toggle="CX q18 q31"
    elif len(q)==2:
        compute=[f"CCX q{q[0]} q{q[1]} q18"]
        toggle="CX q18 q31"
    elif len(q)==3:
        compute=[f"CCX q{q[0]} q{q[1]} q18",f"CCX q18 q{q[2]} q19"]
        toggle="CX q19 q31"
    else:
        compute=[f"CCX q{q[0]} q{q[1]} q18",f"CCX q{q[2]} q{q[3]} q19"]
        toggle="CCX q18 q19 q31"
    return [*negatives,*compute,*reversed(negatives),toggle,rotation,toggle,
            *negatives,*reversed(compute),*reversed(negatives)]


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    w=args.directory
    proof=json.loads((w/"selector-tree-search.json").read_text())
    if sha256(args.parent.read_bytes()).hexdigest()!=proof["parent_sha256"]:
        raise ValueError("The parent tape does not match the measured fit")
    rotations=json.loads((w/"selector-rotation-bits.json").read_text())
    domain=json.loads((w/"selector-domain.json").read_text())
    first,second=domain["rotation_pcs"]
    selected=min(proof["refits"],key=lambda r:(r["failures"],len(r["controls"]),-r["margin_1e12"]))
    changes=selected["coefficients_1e12_turns"]
    places=[r for r in rotations if r not in (first,second)]+[second]
    delta=dict(zip(places,map(lambda change:Fraction(str(change))*Fraction(2,10**12),changes),strict=True))
    _, registers, gates=load(args.parent)
    lines=[]
    for pc,gate in enumerate(gates):
        if pc==first:
            continue
        if pc in delta:
            phase=with_angle(gate,gate.angle+delta[pc])
            lines.extend(circuits_for(selected["controls"],phase) if pc==second else [phase])
        else:
            lines.append(gate.source)
    candidate=km.Circuit("\n".join((*registers,*lines))+"\n")
    candidate.to_file(str(args.output),format="kmb")
    stats=candidate.operation_statistics()
    artifact=dict(parent_sha256=proof["parent_sha256"],sha256=sha256(args.output.read_bytes()).hexdigest(),
                  width=candidate.num_qubits,operations=len(candidate),static_paid=stats.num_toffoli_like,
                  precise_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),selector=selected)
    args.output.with_suffix(".build.json").write_text(json.dumps(artifact,indent=2)+"\n")
    print(json.dumps({k:v for k,v in artifact.items() if k!="selector"}),flush=True)


if __name__=="__main__":
    main()
