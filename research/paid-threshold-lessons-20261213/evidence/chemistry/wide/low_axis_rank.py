"""Exhaustively rank the dual low-axis slices of the complete address grid."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def binary_rank(rows):
    pivots = {}
    for value in rows:
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    return len(pivots)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    parser.add_argument('receipt', type=Path)
    args = parser.parse_args()
    with np.load(args.table, allow_pickle=False) as archive:
        words = archive['angle_words'].reshape(1219, 15, 5)
    delta = words[:, 1] ^ words[:, 2]
    assert all(0 <= int(word) < 128 for entry in delta for word in entry)
    packed = [sum(int(value) << (7 * j) for j, value in enumerate(entry)) for entry in delta]

    low_count = 16
    high_count = len(packed) // low_count
    slices = [
        [packed[h * low_count + low] ^ packed[h * low_count] ^ packed[low] ^ packed[0]
         for h in range(1, high_count)]
        for low in range(1, low_count)
    ]
    histogram = Counter()
    combination = [0] * (high_count - 1)
    previous_mask = 0
    for index in range(1, 1 << len(slices)):
        mask = index ^ (index >> 1)
        toggled = (previous_mask ^ mask).bit_length() - 1
        combination = [a ^ b for a, b in zip(combination, slices[toggled], strict=True)]
        histogram[binary_rank(combination)] += 1
        previous_mask = mask

    output_rank = binary_rank([row for column in slices for row in column])
    assert output_rank == 24
    assert dict(histogram) == {24: 32767}
    receipt = dict(
        bank=2,
        table_sha256=sha256(args.table.read_bytes()).hexdigest(),
        inputs_used=f'0..{high_count * low_count - 1}',
        inputs_excluded=f'{high_count * low_count}..{len(packed) - 1}',
        address_grid=dict(high_count=high_count, low_count=low_count, encoding='x = 16h + l'),
        delta='Y(x) = angle_words_bank_1(x) XOR angle_words_bank_2(x)',
        mixed_difference='T[h,l] = Y(16h+l) XOR Y(16h) XOR Y(l) XOR Y(0)',
        contraction='For every nonzero c in GF(2)^15, rows of M(c) are XOR_{l=1..15} c[l]*T[h,l], h=1..75.',
        contraction_rows=high_count - 1,
        contraction_columns=35,
        output_span_rank=output_rank,
        nonzero_low_combinations=sum(histogram.values()),
        rank_histogram=dict(sorted(histogram.items())),
        separate_basis_slices_minimum_rank_one_terms=(low_count - 1) * output_rank,
        independent_output_rank=low_count - 1,
        independent_output_polar_ccx_lower_bound=(low_count // 2) * output_rank,
        proof=(
            'The global output span and the row space of every M(c), c nonzero, have the same rank 24. '
            'For any nonzero linear functional b on this output span, its scalar high-by-low matrix '
            'must have trivial right kernel. A nonzero c in that kernel would annihilate every row '
            'of M(c) under b, contrary to those rows spanning the entire output space.'
        ),
        scope=(
            'A decomposition treating the 15 low basis slices separately needs 360 rank-one terms. '
            'With the same address split, a decomposition treating the 24 output basis elements '
            'separately needs at least 192 terminal CCX if each CCX contributes at most two '
            'of the 15 required rank-one terms for one output basis element. Neither bound '
            'applies to general coupled reversible circuits.'
        ),
    )
    args.receipt.write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == '__main__':
    main()
