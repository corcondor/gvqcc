"""Physical B-side cache, pair handoff, and a downstream bilinear consumer."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compile as prefix


g = prefix.g
RIGHT = prefix.RIGHT
V0, V1, W01, PIVOT = (840, 852, 864, 876)
FLAG = 888
SWAP_FIRST, SECOND_OTHER, SLOPE_ZERO, ETA_NONZERO, CONSTANT = range(PIVOT, PIVOT + 5)
# These are arbitrary-content A slots. No fixed value is required in them.
READ, READ_WORK, FACTOR, TRANSIENT, CONTROL_WORK = prefix.LEFT[8:13]
CHILD_U, CHILD_V, CHILD_TARGET = prefix.LEFT[20:23]
LATER_U, LATER_V = prefix.LEFT[23:25]
THIRD_TARGET, LAST_CROSS, LAST_PIVOT = prefix.LEFT[25:28]
U0, U1 = RIGHT[:2]


def product(tape, a, b, target, scale=1, projection=None):
    if projection is None:
        g.product(tape, [(a, 1)], [(b, 1)], [(target, scale)])
        return
    offset, count = projection
    for form, image in g.TENSOR:
        mask = (g.mul(scale, image) >> offset) & ((1 << count) - 1)
        if mask:
            first, *rest = g.bit_ids(form)
            for bit in rest:
                g.cx(tape, a + bit, a + first)
                g.cx(tape, b + bit, b + first)
            g.spread_product(tape, a + first, b + first, mask << target)
            for bit in reversed(rest):
                g.cx(tape, b + bit, b + first)
                g.cx(tape, a + bit, a + first)


def add_scaled(tape, source, target, scale, flag=None, projection=None):
    if projection is None:
        g.add_constant_product(tape, source, target, scale, flag)
        return
    offset, count = projection
    for bit in range(g.BITS):
        mask = (g.mul(1 << bit, scale) >> offset) & ((1 << count) - 1)
        if flag is None:
            for out in g.bit_ids(mask):
                g.cx(tape, source + bit, target + out)
        elif mask:
            g.spread_product(tape, flag, source + bit, mask << target)


def controlled_product(tape, a, b, target, scale, flag=FLAG, projection=None):
    # Adding the controlled operand into a dirty word and differencing the
    # two products applies the product only on the specified quantum flag.
    mix = []
    g.add_constant_product(mix, a, CONTROL_WORK, 1, flag)
    product(tape, CONTROL_WORK, b, target, scale, projection)
    tape.extend(mix)
    product(tape, CONTROL_WORK, b, target, scale, projection)
    tape.extend(reversed(mix))


def controlled_swap_word(tape, a, b, flag=FLAG):
    for bit in range(g.BITS):
        g.qswap(tape, a + bit, b + bit, flag)


def zero_sum(constant, terms, flag):
    tape = []
    if constant:
        prefix.x(tape, flag)
    for terms_in_product in terms:
        prefix.exact_zero(tape, terms_in_product, flag)
    return tape


def determinant_at_first_pair(target):
    tape = []
    product(tape, U0, V1, target)
    product(tape, V0, U1, target)
    return tape


def seed_cache():
    """Append v0, v1 and their wedge to the compact A/B coordinates."""
    return (prefix.one_word_query(0, V0, PIVOT, FLAG)
            + prefix.one_word_query(1, V1, PIVOT, FLAG)
            + determinant_at_first_pair(W01))


def prefer_first_v(flag=FLAG):
    s = prefix.SLOPE
    # In the oriented chart: s=0 means a *nonzero* slope. The Boolean XOR
    # below uses s as the zero test and excludes a doubly-zero residual.
    return zero_sum(True, [(s,), (V0,), (s, U0), (s, V0)], flag)


def prefer_second_other(flag=FLAG):
    s = prefix.SLOPE
    return zero_sum(True, [(W01,), (s,), (s, U0), (s, W01), (s, U1)], flag)


def select_second_row():
    s = prefix.SLOPE
    # j says the second pivot is the first step's nonpivot row. v says
    # it instead comes from the original v row. The other case is u.
    j = prefer_second_other()
    v = zero_sum(False, [(W01,), (W01, V0), (W01, s), (W01, s, U0), (W01, s, V0)], FLAG)
    return j, v


def pivot_terms(tape, index, from_read, branch):
    """XOR the u_j-only or the virtual v_j portion of the second pivot row."""
    delta = g.B[0] ^ g.B[index]
    epsilon = g.B[1] ^ g.B[index]
    coeff = g.mul(delta, epsilon)
    r, target = RIGHT[index], PIVOT
    choose_w, choose_v = branch
    if not from_read:
        g.add_constant_product(tape, r, target, coeff)
        tape.extend(choose_w)
        g.add_constant_product(tape, r, target, coeff, FLAG)
        controlled_product(tape, V0, r, target, epsilon)
        tape.extend(reversed(choose_w))
        tape.extend(choose_v)
        g.add_constant_product(tape, r, target, coeff, FLAG)
        tape.extend(reversed(choose_v))
    else:
        tape.extend(choose_w)
        controlled_product(tape, U0, READ, target, epsilon)
        tape.extend(reversed(choose_w))
        tape.extend(choose_v)
        g.add_constant_product(tape, READ, target, coeff, FLAG)
        tape.extend(reversed(choose_v))


def nonpivot_coefficient(index, column):
    """XOR the coefficient of u_j or v_j into a dirty borrowed word."""
    delta_one = g.B[0] ^ g.B[1]
    delta = g.B[0] ^ g.B[index]
    select_v = prefer_first_v()
    pair = determinant_at_first_pair(TRANSIENT)
    tape = select_v.copy()
    controlled_swap_word(tape, U1, V1)
    product(tape, U0 if column == 1 else V0, U1, FACTOR, delta_one)
    controlled_swap_word(tape, U1, V1)
    if column == 0:
        prefix.x(tape, FLAG)
    g.add_constant_product(tape, TRANSIENT, FACTOR, delta, FLAG)
    tape.extend(pair)
    g.add_constant_product(tape, TRANSIENT, FACTOR, delta, FLAG)
    tape.extend(reversed(pair))
    if column == 0:
        prefix.x(tape, FLAG)
    tape.extend(reversed(select_v))
    return tape


def resume_pair(index):
    """Replace (w01, dirty target) by (nonpivot, dirty target XOR pivot).

    Both v0 and v1 remain live, and the circuit inverse restores w01.
    The input r_j stays in its original wire even when a residual row has
    zero slope as a function of r_j.
    """
    if not 2 <= index < g.N:
        raise ValueError("the output node must follow the first two B nodes")
    read = prefix.one_word_query(index, READ, READ_WORK, FLAG)
    branch = select_second_row()
    tape = []
    pivot_terms(tape, index, False, branch)
    pivot_terms(tape, index, True, branch)
    tape.extend(read)
    pivot_terms(tape, index, True, branch)

    # All zero controls involving w01 have finished. Release this word
    # before writing the nonpivot row and use it as the second output.
    tape.extend(reversed(determinant_at_first_pair(W01)))
    u_coeff = nonpivot_coefficient(index, 0)
    product(tape, FACTOR, RIGHT[index], W01)
    tape.extend(u_coeff)
    product(tape, FACTOR, RIGHT[index], W01)
    tape.extend(reversed(u_coeff))

    # Visit the four affine corners for the dirty coefficient and dirty v_j.
    # The evaluation of v_j was already left in READ by the pivot row.
    v_coeff = nonpivot_coefficient(index, 1)
    product(tape, FACTOR, READ, W01)
    tape.extend(v_coeff)
    product(tape, FACTOR, READ, W01)
    tape.extend(reversed(read))
    product(tape, FACTOR, READ, W01)
    tape.extend(reversed(v_coeff))
    product(tape, FACTOR, READ, W01)
    return tape


def export_pair(query, target_u, target_v):
    tape = query.copy()
    g.add_constant_product(tape, PIVOT, target_u, 1)
    g.add_constant_product(tape, W01, target_v, 1)
    tape.extend(reversed(query))
    return tape


def consume_next_right(parent, next_point):
    """Add the next block's cross product to a dirty word in the A bank."""
    add_parent = export_pair(parent, CHILD_U, CHILD_V)
    then = next_point.copy()
    product(then, CHILD_U, W01, CHILD_TARGET)
    product(then, CHILD_V, PIVOT, CHILD_TARGET)
    then.extend(reversed(next_point))
    return then + add_parent + then + add_parent[::-1]


def chart_flags():
    tape = []
    # A true zero test uses a negative control on all twelve source bits.
    # Compute two cheap flag bits from the clean W01 scratch at the seed.
    g.nonzero(tape, prefix.SLOPE, W01, SLOPE_ZERO)
    prefix.x(tape, SLOPE_ZERO)
    g.nonzero(tape, prefix.ETA, W01, ETA_NONZERO)
    g.ccx(tape, SLOPE_ZERO, ETA_NONZERO, CONSTANT)
    g.nonzero(tape, prefix.ETA, W01, ETA_NONZERO)
    return tape


def flagged_affine_read(index, target, workspace, *, scratch_is_clean=False):
    y, r = g.B[index], RIGHT[index]
    mod = g.mul(y ^ prefix.FIRST, y ^ prefix.SECOND)
    setup = []
    g.add_constant_product(setup, prefix.ETA, workspace, 1)
    g.add_constant_product(setup, prefix.SLOPE, workspace, y ^ prefix.GAP)
    g.add_constant_product(setup, prefix.ETA, workspace, 1, SLOPE_ZERO)
    for bit in g.bit_ids(mod):
        g.cx(setup, CONSTANT, workspace + bit)
    tape = []
    if not scratch_is_clean:
        product(tape, workspace, r, target)
    tape.extend(setup)
    product(tape, workspace, r, target)
    tape.extend(reversed(setup))
    prefix.square_scale(tape, prefix.SLOPE, target, mod)
    g.add_constant_product(tape, prefix.ETA, target, mod, SLOPE_ZERO)
    for bit in g.bit_ids(mod):
        g.cx(tape, SLOPE_ZERO, target + bit)
        g.cx(tape, CONSTANT, target + bit)
    return tape


def fast_cache():
    flags = chart_flags()
    return (flags + flagged_affine_read(0, V0, W01, scratch_is_clean=True)
            + flagged_affine_read(1, V1, W01, scratch_is_clean=True) + flags[::-1]
            + determinant_at_first_pair(W01))


def triple_wedge(tape, a, b, c, d, factor, target, scale, projection):
    """XOR scale * factor * (ad+bc), using an arbitrary-content accumulator."""
    form = []
    product(form, a, d, FACTOR)
    product(form, b, c, FACTOR)
    product(tape, factor, FACTOR, target, scale, projection)
    tape.extend(form)
    product(tape, factor, FACTOR, target, scale, projection)
    tape.extend(reversed(form))


def fused_export(index, out_u, out_v, projection=None):
    """Evaluate both rows for a child with the branch decisions already live."""
    uj, vj = RIGHT[index], W01
    read = flagged_affine_read(index, vj, READ_WORK)
    rotate = []
    for a, b in [(U0, V0), (U1, V1), (uj, vj)]:
        controlled_swap_word(rotate, a, b, SWAP_FIRST)
    tape = read + rotate
    d1, dj, ej = g.B[0] ^ g.B[1], g.B[0] ^ g.B[index], g.B[1] ^ g.B[index]
    if out_v is not None:
        triple_wedge(tape, U0, V0, uj, vj, U1, out_v, d1, projection)
        triple_wedge(tape, U0, V0, U1, V1, uj, out_v, dj, projection)
    if out_u is not None:
        scale = g.mul(dj, ej)
        add_scaled(tape, uj, out_u, scale, projection=projection)
        add_scaled(tape, uj, out_u, scale, SECOND_OTHER, projection)
        controlled_product(tape, U0, vj, out_u, ej, SECOND_OTHER, projection)
        controlled_product(tape, V0, uj, out_u, ej, SECOND_OTHER, projection)
    return tape + rotate[::-1] + read[::-1]


def prepare_fused_consumer():
    choices = prefer_first_v(SWAP_FIRST) + prefer_second_other(SECOND_OTHER)
    release = determinant_at_first_pair(W01)
    # chart_flags uses W01 as a clean scratch, so it runs after the release.
    return choices + release + chart_flags()


def fused_cross():
    """Share both pivot choices while applying the next block's cross product."""
    first = fused_export(2, CHILD_U, CHILD_V)
    second = fused_export(3, LATER_U, LATER_V)
    use = []
    product(use, CHILD_U, LATER_V, CHILD_TARGET)
    product(use, CHILD_V, LATER_U, CHILD_TARGET)
    corners = use + first + use + second + use + first[::-1] + use + second[::-1]
    return corners


def positive_and(tape, controls, target):
    if len(controls) == 1:
        g.cx(tape, controls[0], target)
    elif len(controls) == 2:
        g.ccx(tape, *controls, target)
    else:
        for bit in controls:
            prefix.x(tape, bit)
        g.toggle_if_zero(tape, controls, list(range(24, 24 + len(controls) - 2)), 1 << target)
        for bit in controls:
            prefix.x(tape, bit)


def third_preference():
    """Toggle the preference for the nonpivot row of the preceding step."""
    tape = []
    k, j, s, flat, target = SWAP_FIRST, SECOND_OTHER, SLOPE_ZERO, CONSTANT, ETA_NONZERO
    g.cx(tape, k, target)
    g.cx(tape, j, target)
    prefix.x(tape, s)
    for group in ([s], [s, k], [s, k, j]):
        positive_and(tape, group, target)
    prefix.x(tape, s)
    for group in ([flat], [flat, k], [flat, j], [flat, k, j]):
        positive_and(tape, group, target)
    return tape


def masked_zero(tape, zeros, ones):
    """Toggle the selection bit on a conjunction of zero and one controls."""
    for bit in ones:
        prefix.x(tape, bit)
    controls = zeros + ones
    g.toggle_if_zero(tape, controls, list(range(24, 24 + len(controls) - 2)), 1 << FLAG)
    for bit in ones:
        prefix.x(tape, bit)


def sliced_zero(make_slice, ones):
    """Keep one zero flag while reading the other six bits of a field word."""
    start, low_zero = PIVOT + 5, FLAG - 1
    wires = list(range(start, start + 6))
    low, high = make_slice(start, (0, 6)), make_slice(start, (6, 6))
    cache = low.copy()
    g.toggle_if_zero(cache, wires, [24, 25, 26, 27], 1 << low_zero)
    cache.extend(reversed(low))
    tape = cache + high
    masked_zero(tape, wires, [low_zero] + ones)
    return tape + high[::-1] + cache[::-1]


def first_wedge_slice(target, projection):
    read = flagged_affine_read(2, W01, READ_WORK)
    tape = read.copy()
    product(tape, U0, W01, target, projection=projection)
    product(tape, V0, RIGHT[2], target, projection=projection)
    return tape + read[::-1]


def third_pivot_row_zero():
    # Public multipliers at a distinct node are nonzero. The pivot row of
    # the second step vanishes iff w02 (J=1), v2 (J=0,K=1), or u2 vanishes.
    tape = sliced_zero(first_wedge_slice, [ETA_NONZERO, SECOND_OTHER])
    prefix.x(tape, SECOND_OTHER)
    read = flagged_affine_read(2, W01, READ_WORK)
    tape.extend(read)
    masked_zero(tape, list(range(W01, W01 + 12)), [ETA_NONZERO, SECOND_OTHER, SWAP_FIRST])
    tape.extend(reversed(read))
    prefix.x(tape, SWAP_FIRST)
    masked_zero(tape, list(range(RIGHT[2], RIGHT[2] + 12)), [ETA_NONZERO, SECOND_OTHER, SWAP_FIRST])
    prefix.x(tape, SWAP_FIRST)
    prefix.x(tape, SECOND_OTHER)
    return tape


def third_choice():
    prefer = third_preference()
    tape = prefer.copy()
    # If the preferred row is the other one, choose it unless it is zero.
    # Otherwise choose the other row exactly when the pivot row is zero.
    g.cx(tape, ETA_NONZERO, FLAG)
    tape.extend(sliced_zero(lambda target, part: fused_export(2, None, target, part), [ETA_NONZERO]))
    prefix.x(tape, ETA_NONZERO)
    tape.extend(third_pivot_row_zero())
    prefix.x(tape, ETA_NONZERO)
    tape.extend(reversed(prefer))
    return tape


def third_outputs(destinations):
    """Forward both rows with a common B[2] residual and a live pivot flag."""
    first_pass, second_pass = [], []
    for index, out_cross, out_pivot in destinations:
        query = fused_export(index, LATER_U, LATER_V)
        cross, pivot = [], []
        product(cross, CHILD_U, LATER_V, out_cross)
        product(cross, CHILD_V, LATER_U, out_cross)
        delta = g.B[2] ^ g.B[index]
        g.add_constant_product(pivot, LATER_U, out_pivot, delta)
        g.add_constant_product(pivot, LATER_U, out_pivot, delta, FLAG)
        g.add_constant_product(pivot, LATER_V, out_pivot, delta, FLAG)
        # The pivot row is linear in just the destination. Add it in the
        # first pass over the destination, while also removing its dirt
        # from the cross product. The second pass extracts the cross term.
        first_pass.extend(cross + pivot + query + cross + pivot + query[::-1])
        second_pass.extend(cross + query + cross + query[::-1])
    parent = fused_export(2, CHILD_U, CHILD_V)
    return first_pass + parent + second_pass + parent[::-1]


def measure(root):
    root.mkdir(parents=True, exist_ok=True)
    chart, cache = prefix.packed_prefix(), seed_cache()
    initial = chart + cache
    early, later, last = (resume_pair(index) for index in (2, 3, g.N - 1))
    cases = {
        "seed_cache": (initial, 0),
        "resume_b02": (early, 0),
        "resume_b34": (last, 0),
        "raw_to_b02": (initial + early, 0),
        "raw_to_b02_undo": (initial + early + early[::-1] + initial[::-1], 0),
    }
    probes = []
    for row, read in enumerate((early, last)):
        phase = g.phase(W01, 24, row * 24)
        probes.extend(read + phase + read[::-1])
    cases["pair_mask_reuse"] = (initial + probes + initial[::-1], 48)
    next_right = consume_next_right(early, later)
    raw_child = initial + next_right + cache[::-1]
    cases["consume_b02_then_b03"] = (raw_child, 0)
    cases["consume_b02_then_b03_undo"] = (raw_child + raw_child[::-1], 0)
    shared = fast_cache()
    header = prepare_fused_consumer()
    child_shared = chart + shared + header + fused_cross() + header[::-1] + shared[::-1]
    choose = third_choice()
    first_destination = (3, CHILD_TARGET, THIRD_TARGET)
    last_destination = (34, LAST_CROSS, LAST_PIVOT)
    third = (chart + shared + header + choose + third_outputs([first_destination])
             + choose[::-1] + header[::-1] + shared[::-1])
    live = chart + shared + header + choose + third_outputs([first_destination, last_destination])
    cases["seed_cache_shared_flags"] = (chart + shared, 0)
    cases["consume_b02_then_b03_shared_flags"] = (child_shared, 0)
    cases["consume_b02_then_b03_shared_flags_undo"] = (child_shared + child_shared[::-1], 0)
    cases["third_pivot_at_b03"] = (third, 0)
    cases["third_pivot_at_b03_undo"] = (third + third[::-1], 0)
    cases["third_pivot_live_b03_b34"] = (live, 0)
    cases["third_pivot_live_b03_b34_undo"] = (live + live[::-1], 0)

    measurements = {"tapes": {}}
    for name, (gates, public) in cases.items():
        result = g.emit(root / f"{name}.kmb", gates, 889, public)
        measurements["tapes"][name] = result
        print(name, result["paid"], result["instructions"], result["sha256"], flush=True)
    (root / "build.json").write_text(json.dumps(measurements, indent=2) + "\n", encoding="ascii")


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    measure(cli.parse_args().out)


if __name__ == "__main__":
    main()
