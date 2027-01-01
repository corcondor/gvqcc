"""Small, exhaustive cross-checks for the batched rectangle contractions."""
from itertools import combinations
from unittest import TestCase, main

import numpy as np

from graph import rectangles


def brute_force(matrix):
    positive = negative = 0.
    for block in matrix:
        for i, j in combinations(range(block.shape[0]), 2):
            for c, d in combinations(range(block.shape[1]), 2):
                product = block[i,c] * block[i,d] * block[j,c] * block[j,d]
                if product < 0:
                    negative -= product
                else:
                    positive += product
    return positive, negative


class RectangleTest(TestCase):
    def test_weight_sign_and_orientation(self):
        a = np.array([[[1., 2.], [3., -4.]]])
        self.assertEqual(rectangles(a)['negative_C4'], 24.)
        self.assertEqual(rectangles(a)['positive_C4'], 0.)
        b = a.copy()
        b[0,1] *= -1
        self.assertEqual(rectangles(b), rectangles(a))
        b[0,0,0] = 0
        self.assertEqual(rectangles(b)['negative_C4'], 0.)

    def test_batched_and_transposed(self):
        rng = np.random.default_rng(3)
        for shape in [(1,1,4), (3,5,2), (3,4,4), (2,3,7)]:
            a = rng.integers(-2, 3, size=shape) / 4
            for M in (a, a.swapaxes(-1,-2), np.sign(a).astype(np.int64)):
                pos, neg = brute_force(M)
                res = rectangles(M)
                self.assertEqual((res['positive_C4'], res['negative_C4']), (pos, neg))

    def test_nonedge_derivative(self):
        a = np.array([[1., -2., 3.], [0., 4., 1.]])
        b = a.copy()
        b[1,0] = 1
        coeff = rectangles(b)['signed_C4'] - rectangles(a)['signed_C4']
        self.assertEqual(coeff, (a @ a.T @ a)[1,0])


if __name__ == '__main__':
    main()
