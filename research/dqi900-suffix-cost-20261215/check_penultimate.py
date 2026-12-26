"""One two-erasure example and its obstruction, with no external input."""
from check_last import (TEMPLATE, ONES, charts, inputs, output, rank,
                        linear, products, basis, phase, reduce_mod)

controls = [
    (1, 2), (4, 8), (208, 27), (224, 39),
    (255, 60), (50, 28), (2220, 60), (2213, 27),
    (2246, 12335), (2123, 39), (2269, 41230), (323, 15405),
    (2246, 1318), (2269, 830), (540752, 128352), (307750, 588305),
]


def main():
    chart = (1, 60, 21, 18, 52, 12)
    assert chart in charts()
    order = [linear(chart, x) for x in range(64)]
    values = [sum(((v >> x) & 1) << i for i, x in enumerate(order))
              for v in inputs + TEMPLATE]
    pairs = []
    for j, (u, v) in enumerate(controls):
        assert (u | v) >> (6 + j) == 0
        offset = ONES if j == 11 else 0
        a = linear(values, u) ^ offset
        b = linear(values, v) ^ offset
        assert a & b == values[6 + j]
        pairs.append((a, b))
    assert rank(values + [ONES] + output) == 23
    last, previous = (linear(values, u) for u in (2, 16933))
    assert last == inputs[3] and previous == 0xc45c85102b4abb6a
    live = [ONES] + output
    assert rank(live + [last, previous]) == 11
    assert rank([2, 156]) == 2
    for w, t in ((last, 2), (previous, 156)):
        assert reduce_mod(w ^ linear(phase, t), basis(products(live))) == 0
        live.append(w)
    # After the last product, the two controls are still available.
    # The first of these two to be erased in reverse order would have
    # to project into Q(live) + im Z. None of their combinations does.
    candidates = [j for j in range(16)
                  if not any((u | v) & (1 << (6+j)) for u, v in controls)]
    assert candidates == [11, 14, 15]
    allowed = products(live) + phase
    assert rank(allowed) == 53
    for j in candidates:
        assert rank(allowed + list(pairs[j])) == 55
    print("Last columns 2 and 156 work. Products 11, 14 and 15 each leave two independent residues.")


if __name__ == "__main__":
    main()
