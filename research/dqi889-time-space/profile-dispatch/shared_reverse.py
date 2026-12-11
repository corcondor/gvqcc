"""Clear both flags where the ordinary inverse already restores the pivots."""

import json
from pathlib import Path

import deferred
import forney as field
import solve
from selector import GAP, LEAF, remainder, xor_conditions
from totalize import append, emit


class Checkpoints(deferred.Deferred):
    def _projective(self, x, y, rhs, profile):
        if len(x) == 17:
            self.before_projective = len(self.ops)
            self.half_a, self.half_b = y, x
            self.check_next_divide = True
        return super()._projective(x, y, rhs, profile)

    def divide_monic(self, row, lower, *args):
        super().divide_monic(row, lower, *args)
        if getattr(self, "check_next_divide", False):
            assert row == self.half_b and lower == self.half_a[:16]
            self.after_first_remainder = len(self.ops)
            self.check_next_divide = False


def build():
    solve.Fusion = Checkpoints
    tape, work = solve.construct(list(range(16, -1, -1)))
    cut_leaf, cut_gap = tape.before_projective, tape.after_first_remainder
    a, b = tape.half_a, tape.half_b
    circuit = field.Circuit()
    circuit.q, circuit.c = 889, 0

    append(circuit, emit(solve.reverse_ops(tape.ops[cut_gap:]), work)[0])
    # This seam already holds the first B remainder. Computing it again, or
    # extracting the half-locator again from restored P, would repeat work.
    second = solve.Fusion(work, True)
    remainder(second, a[:16], b, 2, work[0])
    append(circuit, emit(second.ops, work)[0])
    xor_conditions(circuit, b[3:16] + a[1:2], [a[16], b[2], a[0]], GAP)
    append(circuit, emit(solve.reverse_ops(second.ops), work)[0])

    append(circuit, emit(solve.reverse_ops(tape.ops[cut_leaf:cut_gap]), work)[0])
    xor_conditions(circuit, a[1:], a[:1], LEAF)
    append(circuit, emit(solve.reverse_ops(tape.ops[:cut_leaf]), work)[0])

    result = solve.serialize(circuit, "shared_reverse.kmb")
    result.update(leaf_checkpoint=cut_leaf, first_remainder_checkpoint=cut_gap,
                  ordinary_reverse_paid=121079, standalone_selector_paid=7988,
                  duplicate_paid_removed=121079 + 7988 - result["paid"])
    Path("shared_reverse.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    build()
