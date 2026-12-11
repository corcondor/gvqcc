"""Serialize a complete B-side pivot pass in an oriented projective chart."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

from lowspace import CONTROL, FLAG, WIDTH, WORK, g, inverse_body, projective_reciprocal, x, zero
from tape import Tape, decode

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fraction_free"))
import compile as prefix


RIGHT, INF = prefix.RIGHT, tuple(range(840, 875))
ETA, SLOPE = prefix.ETA, prefix.SLOPE
K, KINV = 840, 852
COUNT = tuple(range(WORK, WORK + 6))


def word_bits(word, size=12):
    return list(range(word, word + size))


def base_scale():
    tape = []
    # The A-pair determinant supplies the common nonzero coefficient k.
    # No B infinity bits are encoded yet, so both words may borrow that bank.
    prefix.square_scale(tape, SLOPE, K, 1)
    z = []
    zero(z, word_bits(SLOPE), [], FLAG)
    tape.extend(z)
    g.add_constant_product(tape, ETA, K, 1, FLAG)
    tape.extend(reversed(z))
    z = []
    zero(z, word_bits(SLOPE) + word_bits(ETA), [], FLAG)
    tape.extend(z)
    g.cx(tape, FLAG, K)
    tape.extend(reversed(z))
    g.add_constant_product(tape, K, KINV, 1)
    x(tape, CONTROL)
    inverse_body(tape, KINV)
    x(tape, CONTROL)
    return tape


def a_pair_to_b_projective(tape, inverses):
    """Convert v=H*u+M*k to the oriented coordinate v/u, including u=0."""
    turn, seed = [], base_scale()
    x(turn, CONTROL)
    tape.from_lines(turn)
    for mapper in inverses[2]:
        tape.extend(inverses[0], mapper)
    tape.from_lines(turn)
    tape.from_lines(seed)
    for y, word in zip(g.B, RIGHT):
        op = []
        g.product(op, [(word, 1)], [(K, 1)], [(WORK, 1)])
        for i in range(12):
            g.qswap(op, word + i, WORK + i)
        g.product(op, [(word, 1)], [(KINV, 1)], [(WORK, 1)])
        prefix.linear_word(op, word, g.mul(y ^ prefix.FIRST, y ^ prefix.SECOND))
        tape.from_lines(op)
    tape.from_lines(reversed(seed))

    for y, word, infinity in zip(g.B, RIGHT, INF):
        op = []
        zero(op, word_bits(word), [], infinity)
        x(op, infinity)
        g.add_constant_product(op, ETA, word, 1, infinity)
        g.add_constant_product(op, SLOPE, word, y ^ prefix.GAP, infinity)
        mod = g.mul(y ^ prefix.FIRST, y ^ prefix.SECOND)
        z = []
        zero(z, word_bits(SLOPE), [infinity], FLAG)
        op.extend(z)
        g.add_constant_product(op, ETA, word, 1, FLAG)
        for i in g.bit_ids(mod):
            g.cx(op, FLAG, word + i)
        op.extend(reversed(z))
        z = []
        zero(z, word_bits(SLOPE) + word_bits(ETA), [infinity], FLAG)
        op.extend(z)
        for i in g.bit_ids(mod):
            g.cx(op, FLAG, word + i)
        op.extend(reversed(z))
        x(op, infinity)
        tape.from_lines(op)


def toggle_equal(tape, wires, value, extra_zeros=()):
    negative, positive = [], []
    for i, bit in enumerate(wires):
        (positive if value >> i & 1 else negative).append(bit)
    zero(tape, negative + list(extra_zeros), positive, CONTROL)


def preference(index, count_wires=COUNT):
    """Toggle the preferred row in the original, unpermuted row order."""
    count = []
    for control in INF[:index]:
        for i in range(len(count_wires) - 1, 0, -1):
            zero(count, [], [control, *count_wires[:i]], count_wires[i])
        g.cx(count, control, count_wires[0])
    tape = count.copy()
    limit = index // 2
    toggle_equal(tape, count_wires, limit)
    for i in range(len(count_wires)):
        if limit >> i & 1:
            toggle_equal(tape, count_wires[i:], (limit >> i) - 1)
    only_slope = word_bits(SLOPE)
    both = only_slope + word_bits(ETA)
    # At slope zero the two exceptional initial shifts move the threshold
    # down one (constant data) or up one (both affine coefficients zero).
    toggle_equal(tape, count_wires, limit, only_slope)
    toggle_equal(tape, count_wires, limit, both)
    toggle_equal(tape, count_wires, limit + 1, both)
    tape.extend(reversed(count))
    return tape


def prior_orientation(index):
    tape = []
    if index:
        g.cx(tape, INF[index - 1], CONTROL)
    else:
        zero(tape, word_bits(ETA) + word_bits(SLOPE), [], CONTROL)
    return tape


def b_pass(tape, inverses, limit=g.N):
    """Consume every B point; each retired word is one shear and one row bit."""
    stages = []
    for i, (word, infinity) in enumerate(zip(RIGHT, INF)):
        if i == limit:
            break
        initial_paid = len(tape.groups[3][0])
        pref, prior = preference(i), prior_orientation(i)
        tape.from_lines(pref + prior)
        tape.extend(inverses[1], inverses[2][i])
        # In the preferred chart, infinity means the other row must pivot.
        choose = prior[::-1]
        g.cx(choose, CONTROL, infinity)
        choose.extend(pref[::-1])
        choose.extend(prior)
        g.cx(choose, infinity, CONTROL)
        tape.from_lines(choose)

        for j in range(i + 1, g.N):
            tape.extend(inverses[1], inverses[2][j])
            update = []
            x(update, INF[j])
            g.add_constant_product(update, word, RIGHT[j], 1, INF[j])
            x(update, INF[j])
            prefix.linear_word(update, RIGHT[j], g.power(g.B[i] ^ g.B[j], -1))
            tape.from_lines(update)
        clear = prior.copy()
        g.cx(clear, infinity, CONTROL)
        tape.from_lines(clear)
        stages.append(len(tape.groups[3][0]) - initial_paid)
    return stages


def swap_words6(tape, a, b):
    for i in range(6):
        g.qswap(tape, a + i, b + i, CONTROL)


def rotate_link(index, copy=False):
    """Pop a descending link and push it on the ascending scratch list."""
    code = index + 1
    tape = []
    toggle_equal(tape, COUNT, code)
    if copy:
        g.cx(tape, CONTROL, INF[index])
    swap_words6(tape, WORK, RIGHT[index])
    swap_words6(tape, RIGHT[index], WORK + 6)
    # In a skipped cell the ascending list starts with a strictly larger
    # index (or zero). Therefore the new head is code iff the cell moved.
    toggle_equal(tape, tuple(range(WORK + 6, WORK + 12)), code)
    return tape


def compress_history(tape):
    """Return 35 pivot bits to zero, keeping a six-bit exception-list head."""
    count = tuple(range(WORK + 6, WORK + 12))
    for i, word in enumerate(RIGHT):
        pref = preference(i, count)
        lines = pref.copy()
        g.cx(lines, INF[i], CONTROL)
        swap_words6(lines, WORK, word)
        for bit in g.bit_ids(i + 1):
            g.cx(lines, CONTROL, WORK + bit)
        g.cx(lines, INF[i], CONTROL)
        lines.extend(reversed(pref))
        tape.from_lines(lines)

    for i in reversed(range(g.N)):
        pref = preference(i, count)
        lines = pref.copy()
        g.cx(lines, CONTROL, INF[i])
        lines.extend(reversed(pref))
        # Earlier absolute pivots are intact. The current bit now denotes
        # an exception, so erase it using membership in the recorded list.
        walk = [gate for j in reversed(range(i + 1, g.N)) for gate in rotate_link(j)]
        lines.extend(walk)
        lines.extend(rotate_link(i, copy=True))
        lines.extend(reversed(rotate_link(i)))
        lines.extend(reversed(walk))
        tape.from_lines(lines)


def resume_on_a(tape, index=2):
    """Apply all 35 stored leaves to a two-component residual, without division."""
    y, first, second = g.A[index], prefix.LEFT[index], WORK
    ops = []
    g.add_constant_product(ops, ETA, first, 1)
    g.add_constant_product(ops, SLOPE, first, y)
    tape.from_lines(ops)
    tape.from_lines(prefix.one_word_query_at(y, first, second, prefix.LEFT[16], FLAG))
    ops, orient = [], []
    zero(orient, word_bits(ETA) + word_bits(SLOPE), [], FLAG)
    ops.extend(orient)
    for j in range(12):
        g.qswap(ops, first + j, second + j, FLAG)
    ops.extend(reversed(orient))
    for node, shear, pivot in zip(g.B, RIGHT, INF):
        swap = []
        for j in range(12):
            g.qswap(swap, first + j, second + j, pivot)
        ops.extend(swap)
        g.product(ops, [(shear, 1)], [(first, 1)], [(second, 1)])
        prefix.linear_word(ops, first, node ^ y)
        ops.extend(reversed(swap))
    tape.from_lines(ops)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--atom-only", action="store_true")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    reciprocal, projective = [], []
    inverse_body(reciprocal, RIGHT[0])
    projective_reciprocal(projective, RIGHT[0], INF[0])
    maps = []
    for word, flag in zip(RIGHT, INF):
        mapping = list(range(WIDTH))
        mapping[RIGHT[0]:RIGHT[0] + 12] = range(word, word + 12)
        mapping[INF[0]] = flag
        maps.append(mapping)
    inverses = decode(reciprocal), decode(projective), maps
    atom = Tape(WIDTH)
    atom.extend(inverses[1])
    records = {"tower_reciprocal": atom.write(args.out / "tower_reciprocal.kmb")}
    cost = {"tower_reciprocal": records["tower_reciprocal"]["paid"]}
    if not args.atom_only:
        tape = Tape(WIDTH)
        tape.from_lines(prefix.packed_prefix())
        a_pair_to_b_projective(tape, inverses)
        records["a_pair_to_b_projective"] = tape.write(args.out / "a_pair_to_b_projective.kmb")
        cost["projective_boundary"] = records["a_pair_to_b_projective"]["paid"]
        cost["b_stages"] = b_pass(tape, inverses)
        records["raw_to_all_b_history"] = tape.write(args.out / "raw_to_all_b_history.kmb")
        records["all_b_history_to_raw"] = tape.write(args.out / "all_b_history_to_raw.kmb", reverse=True)
        assert cost["projective_boundary"] + sum(cost["b_stages"]) == records["raw_to_all_b_history"]["paid"]
        history = tape.mark()
        resume_on_a(tape)
        records["raw_through_b35_to_a02"] = tape.write(args.out / "raw_through_b35_to_a02.kmb")
        records["a02_through_b35_to_raw"] = tape.write(args.out / "a02_through_b35_to_raw.kmb", reverse=True)
        cost["all_b_transport_into_a02"] = records["raw_through_b35_to_a02"]["paid"] - records["raw_to_all_b_history"]["paid"]
        tape.truncate(history)
        compress_history(tape)
        records["raw_to_packed_b_history"] = tape.write(args.out / "raw_to_packed_b_history.kmb")
        records["packed_b_history_to_raw"] = tape.write(args.out / "packed_b_history_to_raw.kmb", reverse=True)
        cost["history_compaction"] = records["raw_to_packed_b_history"]["paid"] - records["raw_to_all_b_history"]["paid"]
    (args.out / "build.json").write_text(json.dumps({"tapes": records, "breakdown": cost}, indent=2) + "\n",
                                       encoding="ascii")
    for name, row in records.items():
        print(name, row["paid"], row["instructions"], row["sha256"], flush=True)


if __name__ == "__main__":
    main()
