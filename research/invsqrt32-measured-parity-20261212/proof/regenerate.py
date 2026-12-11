"""Rebuild the 33 integer relations from the parent KMB and support inputs only."""
import json
from fractions import Fraction
from math import lcm
from pathlib import Path
import sys

from check_relations import replay, check


def null_vector(samples, words, omit):
    # Solve 1^T w = B_without_omit^T w = 0 over the rationals.
    matrix = [[Fraction(1) for _ in samples]]
    for i in range(33):
        if i != omit:
            matrix.append([Fraction(words[x] >> i & 1) for x in samples])
    pivots = []
    for j in range(len(samples)):
        k = len(pivots)
        i = next((i for i in range(k, len(matrix)) if matrix[i][j]), None)
        if i is None:
            continue
        matrix[k], matrix[i] = matrix[i], matrix[k]
        matrix[k] = [v / matrix[k][j] for v in matrix[k]]
        for i in range(len(matrix)):
            if i != k and matrix[i][j]:
                scale = matrix[i][j]
                matrix[i] = [u - scale * v for u, v in zip(matrix[i], matrix[k])]
        pivots.append(j)
    free, = sorted(set(range(len(samples))) - set(pivots))
    w = [Fraction(1)] * len(samples)
    for i, pivot in enumerate(pivots):
        w[pivot] = -matrix[i][free]
    common = lcm(*(v.denominator for v in w))
    # Match the inverse-matrix sign convention except at LP-derived supports,
    # where the free component was normalized to be positive.
    if omit not in (0, 10, 16, 27):
        dot = sum(v * ((words[x] >> omit) & 1) for x, v in zip(samples, w))
        if dot < 0:
            common = -common
    return {str(x): int(common * v) for x, v in zip(samples, w)}


def regenerate(path):
    prior = json.loads(Path(__file__).with_name('relations.json').read_text())
    sets = [list(map(int, row.keys())) for row in prior['integer_weights_by_deletion']]
    digest = prior['parent_sha256']
    samples = sorted(set().union(*sets))
    words, _ = replay(path, samples, digest)
    coeffs = [null_vector(inputs, words, k) for k, inputs in enumerate(sets)]
    result = dict(parent_sha256=digest,
                  mask_words={str(k):v for k,v in words.items()},
                  integer_weights_by_deletion=coeffs)
    check(result)
    assert result == prior
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    print(json.dumps(regenerate(Path(sys.argv[1])), indent=2), end='')
