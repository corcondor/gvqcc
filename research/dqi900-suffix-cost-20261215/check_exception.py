"""The unique rank-one case in the two-extra-direction scan."""
from check_last import (TEMPLATE, ONES, charts, inputs, output, rank,
                        linear, products, basis, phase, reduce_mod)
from check_penultimate import controls


def main():
    chart = (15, 40, 61, 27, 43, 54)
    assert chart in charts()
    order = [linear(chart, x) for x in range(64)]
    values = [sum(((v >> x) & 1) << i for i, x in enumerate(order))
              for v in inputs + TEMPLATE]
    last, previous = (linear(values, u) for u in (17, 16941))
    a, b = (linear(values, u) ^ ONES for u in controls[11])
    assert a & b == values[6 + 11]
    live = [ONES] + output
    assert rank(live + [last, previous, a, b]) == 13
    columns = [2, 148, 260]
    assert rank(columns) == 3
    for w, t in zip([last, previous, a], columns):
        assert reduce_mod(w ^ linear(phase, t), basis(products(live))) == 0
        live.append(w)
    # Before a becomes available, only a among a, b, a+b can be corrected.
    early = products(live[:-1]) + phase
    assert rank(early) == rank(early + [a]) == 53
    assert rank(early + [b]) == rank(early + [a ^ b]) == 54
    allowed = products(live) + phase
    assert rank(allowed) == 62 and rank(allowed + [b]) == 63
    # A linear witness on the 64 points annihilates the allowed space.
    from check_suffix import solve
    rows = basis([sum(((v >> i) & 1) << j for j, v in enumerate(allowed + [b]))
                  for i in range(64)])
    witness = solve(rows, 1 << len(allowed))
    assert witness is not None and all((witness & v).bit_count() % 2 == 0 for v in allowed)
    assert (witness & b).bit_count() % 2 == 1
    print("Columns 2, 148, 260 work. Fourth residual witness", hex(witness))


if __name__ == "__main__":
    main()
