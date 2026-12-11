"""Coherently XOR the [0] and [16,2,0] predicates into q888 and q875."""

import json
from pathlib import Path

import forney as field
import packed_quotient as pq
import solve
from totalize import append, conjunction, emit, erase_conjunction


LEAF = 888
GAP = 875


def xor_zero_word(circuit, word, scratch, target):
    for wire in word:
        circuit.x(wire)
    chain = conjunction(circuit, word, scratch + (target,))
    erase_conjunction(circuit, chain[:-1])
    for wire in word:
        circuit.x(wire)


def xor_conditions(circuit, equal_zero, nonzero, target):
    """Toggle target on joint zero/nonzero conditions without retaining flags."""
    words = equal_zero + nonzero
    predicate = tuple(range(850, 850 + len(words)))
    scratch = tuple(range(840, 850))
    extra = tuple(range(850 + len(words), 875))
    assert len(words) >= 2
    assert set(scratch + predicate + extra + (target,)).isdisjoint(
        wire for word in words for wire in word
    )
    assert target not in scratch + predicate + extra
    for word, bit in zip(words, predicate):
        xor_zero_word(circuit, word, scratch, bit)
    for bit in predicate[len(equal_zero):]:
        circuit.x(bit)
    inner = (scratch + extra)[:len(words) - 2]
    chain = conjunction(circuit, predicate, inner + (target,))
    erase_conjunction(circuit, chain[:-1])
    for bit in predicate[len(equal_zero):]:
        circuit.x(bit)
    for word, bit in reversed(list(zip(words, predicate))):
        xor_zero_word(circuit, word, scratch, bit)


def half_locator():
    a, b, _, _, _, work = pq.layout(17)
    tape = solve.Fusion(work, True)
    for word in a + b:
        tape.frob(word, -1)
    solve.permutation(tape, a + b, list(range(0, 35, 2)) + list(range(1, 35, 2)))
    for dst, src in zip(a[:-1], b):
        tape.madd(src, a[-1], dst)
    return tape, work, a[:-1], b


def remainder(tape, monic, divisor, degree, inverse):
    # The leading word is retained so the scaling layer can be inverted.
    lower = divisor[:degree]
    lead = divisor[degree]
    tape.inverse_add(lead, inverse)
    for word in lower:
        tape.word_scale(word, inverse, lead)
    tape.inverse_add(lead, inverse)
    tape.divide_monic(monic, lower, True)


def build(output):
    tape, work, a, b = half_locator()
    prep = len(tape.ops)
    remainder(tape, b, a, 16, work[0])
    remainder(tape, a[:16], b, 2, work[0])
    circuit = field.Circuit()
    circuit.q, circuit.c = 889, 0
    append(circuit, emit(tape.ops[:prep], work)[0])
    xor_conditions(circuit, a[1:], a[:1], LEAF)
    append(circuit, emit(tape.ops[prep:], work)[0])
    # a[16] and b[2:16] survived both divides. b[16] is the first quotient
    # slot, not a coefficient of the remainder. a[:2] is the second remainder.
    xor_conditions(circuit, b[3:16] + a[1:2], [a[16], b[2], a[0]], GAP)
    append(circuit, emit(solve.reverse_ops(tape.ops), work)[0])
    result = solve.serialize(circuit, output)
    result.update(toggles={str(LEAF): [0], str(GAP): [16, 2, 0]},
                  scope="packed half-locator degree predicates with clean XOR outputs")
    Path(output).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", default="profile_selector.kmb")
    build(parser.parse_args().output)
