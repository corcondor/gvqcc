"""Transfer the pinned #685 affine selector, unchanged, to the b0be5e29 parent."""

import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import re

import kickmix as km

from phase_fit import PARENT, REMOVED
from residual_tree import as_kmx


DONOR_SOURCE = "c5e04443c47d2fff17732912d874441c85cd3ee637b50741f42fbaacc408f515"
DONOR_PLAN = "9f5274b544ee76bffc3a3565f3d458af5dd2a1e2b925e0ed0cd25f0bb396e704"


def build(parent, donor, recipe, out):
    assert sha256(parent.read_bytes()).hexdigest() == PARENT
    assert sha256(donor.read_bytes()).hexdigest() == DONOR_SOURCE
    assert sha256(recipe.read_bytes()).hexdigest() == DONOR_PLAN
    spec = importlib.util.spec_from_file_location("donor_emit", donor)
    source = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(source)
    recipe = json.loads(recipe.read_text())
    blocks = recipe["blocks"]
    weights = iter(recipe["weights"][:-1])
    header, body = [], []
    original = km.Circuit.from_file(str(parent), format="kmb")
    for op in str(original).splitlines():
        if op.startswith(("REGISTER ", "APPEND_TO_REGISTER ")):
            header.append(op)
        elif op.strip():
            body.append(op)
    assert len(body) == len(original)
    source.coin = max(int(bit) for op in body for bit in re.findall(r"\bb(\d+)\b", op)) + 1

    def gadget(block, with_phase=False):
        return source.gadget([row[:] for row in block], phase=with_phase)

    patch = [op for block in blocks[:-1] for op in gadget(block)]
    patch.extend(gadget(blocks[-1], with_phase=True))
    patch.extend(op for block in blocks[-2::-1] for op in gadget(block))
    assert patch.count("PHASE") == 1
    output = []
    first, last = REMOVED
    assert body[last].startswith("Z_POW q31 ")
    for pc, op in enumerate(body):
        if pc == first:
            continue
        if op.startswith("Z_POW ") and " if " not in op:
            location, angle = op.rsplit(maxsplit=1)
            half_turn = Fraction(angle)
            if half_turn.denominator > 4:
                if pc == last:
                    new_angle = as_kmx(Fraction(str(recipe["weights"][-1])) * Fraction(2, 10**12))
                    output.extend(f"{location} {new_angle}" if gate == "PHASE" else gate for gate in patch)
                    continue
                half_turn += Fraction(str(next(weights))) * Fraction(2, 10**12)
                op = f"{location} {as_kmx(half_turn)}"
        output.append(op)
    assert next(weights, None) is None
    tape = km.Circuit("\n".join(header + output) + "\n")
    rotations = tape.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4)
    assert tape.num_qubits == 36 and rotations == 32
    tape.to_file(str(out), format="kmb")
    paid = tape.operation_statistics().num_toffoli_like - original.operation_statistics().num_toffoli_like
    receipt = dict(sha256=sha256(out.read_bytes()).hexdigest(), parent=PARENT, rotations=rotations,
                   qubits=tape.num_qubits, operations=len(tape), paid_extra=paid,
                   donor_plan_sha256=DONOR_PLAN, donor_source_sha256=DONOR_SOURCE)
    out.with_suffix(".build.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for param in ("parent", "donor", "recipe", "out"):
        parser.add_argument(param, type=Path)
    args = parser.parse_args()
    build(args.parent, args.donor, args.recipe, args.out)


if __name__ == "__main__":
    main()
