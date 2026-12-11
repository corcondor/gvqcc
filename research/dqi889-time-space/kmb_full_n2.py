"""A full raw-syndrome -> arbitrary public mask -> raw-syndrome oracle for n=2.

This is a reduced-capacity circuit over the contest field with all 4095 possible
locations. It uses the reversible Padé step and unfolds the three legal profiles.
It does not implement the n=35 contest decoder.
"""
from argparse import ArgumentParser
from hashlib import file_digest
import json
from pathlib import Path

import kickmix as km

from kmb_step import Tape, first, inversion, product, scale_word, ones
from packed import BITS, EXP, ORDER, mul, power


class ReversibleList(Tape):
    def __init__(self):
        self.ops = []

    def gate(self, op, *qubits, bit=None):
        assert bit is None and op in ("X", "CX", "CCX", "SWAP")
        self.ops.append((op, qubits))

    def emit(self, tape, reverse=False):
        for op, qubits in reversed(self.ops) if reverse else self.ops:
            tape.gate(op, *qubits)


DATA = 4 * BITS
T0, T1, T2, T3 = range(DATA, DATA + 4 * BITS, BITS)
PROFILE = DATA + 4 * BITS
BORROW = list(range(T3, T3 + BITS))


def guarded_zero(tape, words, flag, borrow, guard=None):
    controls = [word + i for word in words for i in range(BITS)]
    for q in controls:
        tape.x(q)
    if guard is not None:
        controls.append(guard)
    tape.mcx(controls, flag, borrow)
    if guard is not None:
        controls.pop()
    for q in controls:
        tape.x(q)


def profile_flag(tape, name):
    a, b, c = 0, BITS, 2 * BITS
    # Allow enough arbitrary temporary bits, disjoint from every tested word.
    borrow = list(range(T0, T2 + BITS))
    if name == "2":
        guarded_zero(tape, [a], PROFILE, borrow)
        guarded_zero(tape, [a, b], PROFILE, borrow)
    elif name == "1-1":
        tape.x(PROFILE)
        guarded_zero(tape, [a], PROFILE, borrow)
        guarded_zero(tape, [c], PROFILE, borrow)
        guarded_zero(tape, [a, c], PROFILE, borrow)
    else:
        guarded_zero(tape, [c], PROFILE, borrow)
        guarded_zero(tape, [a, c], PROFILE, borrow)


def scale_set(tape, pivot, words_and_directions):
    """Use pivot or pivot^-1; totalize pivot 0 as 1 on off-chart states."""
    zero = T2 + 1
    guarded_zero(tape, [pivot], zero, BORROW)
    tape.cx(zero, pivot)
    inversion(tape, pivot, T0, T1, T2, BORROW)
    for word, multiply in words_and_directions:
        gain, inverse = (pivot, T0) if multiply else (T0, pivot)
        scale_word(tape, word, gain, inverse, T1, T2, "unitary")
    inversion(tape, pivot, T0, T1, T2, BORROW)
    tape.cx(zero, pivot)
    guarded_zero(tape, [pivot], zero, BORROW)


def expansion(name):
    tape = ReversibleList()
    a, b, c, d = range(0, DATA, BITS)
    if name == "2":
        scale_set(tape, b, [(c, False), (d, False)])
        return tape, [d, c], [b, a]
    if name == "1-1":
        scale_set(tape, c, [(d, False)])
        scale_set(tape, a, [(b, False), (c, False)])
        product(tape, b, d, c, T2)
        for j in range(BITS):
            tape.cx(d + j, b + j)
        scale_set(tape, a, [(d, True)])
        return tape, [c, b], [d, a]
    scale_set(tape, a, [(b, False)])
    return tape, [b], [a]


def xor_constant(tape, src, dst, c):
    for j in range(BITS):
        for k in ones(mul(1 << j, c)):
            tape.cx(src + j, dst + k)


def prepare_amplitudes(tape, p, numerator):
    inversion(tape, p[1], T0, T1, T2, list(range(p[0], p[0] + BITS)))
    for i, word in enumerate(numerator):
        product(tape, word, T0, T2 + i * BITS, T1)
    inversion(tape, p[1], T0, T1, T2, list(range(p[0], p[0] + BITS)))


def root_phase(tape, p, numerator, indices):
    w = len(p)
    for xidx in indices:
        x = EXP[xidx]

        def eval_locator():
            for j in ones(power(x, w)):
                tape.x(T0 + j)
            for j, word in enumerate(p):
                xor_constant(tape, word, T0, power(x, j))

        eval_locator()
        dirty = list(range(p[0], p[0] + BITS))
        guarded_zero(tape, [T0], T1, dirty, PROFILE)
        inv_x = power(x, -1)
        a0 = T2 if w == 2 else numerator[0]
        for j in range(BITS):
            for k in ones(mul(1 << j, inv_x)):
                tape.gate("CZ", T1, a0 + j, bit=xidx * BITS + k)
            if w == 2:
                tape.gate("CZ", T1, T3 + j, bit=xidx * BITS + j)
        guarded_zero(tape, [T0], T1, dirty, PROFILE)
        eval_locator()


def build(path, points=ORDER):
    assert 1 <= points <= ORDER
    temp_path = path.with_suffix(".kmx")
    with temp_path.open("w", encoding="ascii", newline="\n") as stream:
        tape = Tape(stream)
        tape.register(0, "moments", "q", 0, DATA)
        tape.register(1, "scratch", "q", DATA, PROFILE + 1)
        tape.register(2, "public_mask", "b", 0, ORDER * BITS)
        front = first(tape, 2, "unitary")
        for name in ("1", "2", "1-1"):
            profile_flag(tape, name)
            chart, p, numerator = expansion(name)
            chart.emit(tape)
            if len(p) == 2:
                prepare_amplitudes(tape, p, numerator)
            root_phase(tape, p, numerator, range(points))
            if len(p) == 2:
                prepare_amplitudes(tape, p, numerator)
            chart.emit(tape, reverse=True)
            profile_flag(tape, name)
        first(tape, 2, "unitary")
        counts = dict(tape.counts)
    circuit = km.Circuit.from_file(temp_path, format="kmx")
    temp_path.unlink()
    circuit.to_file(path, format="kmb")
    assert circuit.num_qubits == PROFILE + 1
    assert circuit.num_bits == ORDER * BITS
    assert circuit.operation_statistics().num_toffoli_like == counts["CCX"]
    with path.open("rb") as f:
        digest = file_digest(f, "sha256").hexdigest()
    return {"n": 2, "b": BITS, "s": 49, "n_phase_points": points,
            "method": "three-profiles", "mode": "decoder", "qubits": circuit.num_qubits,
            "bits": circuit.num_bits, "paid": counts["CCX"], "instructions": sum(counts.values()),
            "bytes": path.stat().st_size, "sha256": digest, "operations": counts, "first": front}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--points", type=int, default=ORDER)
    args = cli.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    label = f"n2-decoder-{args.points}"
    result = build(args.directory / (label + ".kmb"), args.points)
    (args.directory / (label + ".json")).write_text(json.dumps(result, indent=2) + "\n")
    print({key: result[key] for key in ("qubits", "bits", "paid", "instructions", "bytes", "sha256")},
          flush=True)


if __name__ == "__main__":
    main()
